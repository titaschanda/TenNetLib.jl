# How-to guides for CAMPS

Short recipes for Clifford-augmented MPS $|\Psi\rangle = C^\dagger |\phi\rangle$, one task per
section. They build on the tutorials [ground states with CA-DMRG](tutorial_dmrg.md) and
[time evolution](tutorial_tdvp.md), and do not repeat what those explain.

!!! info "Assumes"
    The chain of the tutorial [ground states with CA-DMRG](tutorial_dmrg.md): `N`, the number
    of sites; `sites`, the site indices (`"S=1/2"`, without QNs); `os`, the Heisenberg chain
    as `OpStrings`; `psi0`, an initial MPS; `params`, a `DMRGParams`; `energy`, `phi` and
    `circuit`, the energy, the MPS part and the circuit of the ground state found by
    `clifford_dmrg`. For time evolution, also `dt`, the time step, and `engine`, a
    `CliffordTDVPEngine`, of the tutorial [time evolution](tutorial_tdvp.md).

## Finding excited states

CA-DMRG looks for the ground state only. For an excited state, stay in the frame of the
ground state's circuit and use ordinary DMRG. Give it the rotated Hamiltonian, and the MPS
part of the ground state as the penalty state. `clifford_rotate` gives the rotated
Hamiltonian as an `MPO` (see
[rotating an operator into the frame of a circuit](#Rotating-an-operator-into-the-frame-of-a-circuit)).
The penalty and its `weight` work as for an MPS (see
[finding excited states](../mps/howto.md#Finding-excited-states)):

```julia
HC = clifford_rotate(circuit, os, sites)

energy1, phi1 = dmrg2(psi0, HC, [phi], params; weight = 10.0)

sz1 = measure(Float64, circuit, phi1, "Sz")  # with the same circuit
```

## Converging further at a fixed circuit

Once `clifford_dmrg` finds no more gates (its search has paused), the circuit no longer
changes. The MPS part can then be refined at this fixed circuit with single-site DMRG of the
rotated Hamiltonian, which is cheaper than more two-site sweeps:

```julia
HC = clifford_rotate(circuit, os, sites)

params1 = DMRGParams(; maxdim = [128], nsweeps = [4], cutoff = 1e-12)
energy, phi = dmrg1(phi, HC, params1)
```

## Continuing a CA-DMRG calculation

`clifford_dmrg` can also start from a CAMPS, given its MPS part and its circuit. It first
rotates the Hamiltonian through the circuit, and appends the new gates to a copy of the
circuit. Neither `phi` nor `circuit` is changed. To continue with a larger bond dimension, for
example:

```julia
params2 = DMRGParams(; maxdim = [256], nsweeps = [6], cutoff = 1e-12)
energy, phi2, circuit2 = clifford_dmrg(phi, circuit, os, params2)
```

## Comparing with plain DMRG

CA-DMRG should reach a lower energy than plain DMRG at the same bond dimension, or the same
energy at a smaller one. To see whether it does for your model, run plain two-site DMRG with
the same parameters:

```julia
H = MPO(os, sites)

energy_plain, psi = dmrg2(psi0, H, params)
```

Then compare the energies at the end of each stage of `params`. A sweep of CA-DMRG costs more
than a sweep of plain DMRG at the same bond dimension, because the `MPO` of $H_C$ is larger
than that of $H$. The comparison that matters is therefore the accuracy reached for a given
computing time.

## Evolving a state from CA-DMRG

A `CliffordTDVPEngine` can start from a CAMPS, given its MPS part and its circuit. For a
global quench, give it the Hamiltonian after the quench, here the `OpStrings` `os2`, written
in the original frame:

```julia
engine = CliffordTDVPEngine(phi, circuit, os2)
```

The engine first rotates `os2` through `circuit`, and appends its new gates to a copy of
`circuit`. The time steps and the disentangling are those of the
[tutorial on time evolution](tutorial_tdvp.md).

## Computing a dynamical correlation function

The correlation function
```math
G(t) = \langle \Psi_0 | S^x_j(t) \, S^x_j | \Psi_0 \rangle
     = e^{i E_0 t} \, \langle \Psi_0 | S^x_j \, e^{-i H t} \, S^x_j | \Psi_0 \rangle
```
of the ground state $|\Psi_0\rangle = C^\dagger |\phi\rangle$, with energy $E_0$ (`energy`),
is computed in three steps. Apply $S^x_j$ to the ground state, evolve the result, and take
its overlap with $S^x_j |\Psi_0\rangle$ at each time:

```julia
j = N ÷ 2
osx = OpStrings()
osx += 1.0, "Sx" => j

phix = apply(osx, circuit, phi)
nx = norm(phix)

engine = CliffordTDVPEngine(phix, circuit, os)

G = ComplexF64[]
for step = 1 : 100
    tdvpsweep!(engine, -im * dt; nsite = 2, maxdim = 128, cutoff = 1e-12,
               outputlevel = 0)
    step % 10 == 0 && clifford_disentangle!(engine; outputlevel = 0)

    t = abstime(engine)
    phit = getpsi(engine)
    Ct = getcircuit(engine)
    ovl = inner(phix, circuit, phit, Ct)
    phase = exp(im * energy * t)
    push!(G, phase * nx * ovl)
end
```

**Applying the operator.** `phix` is the MPS part of $S^x_j |\Psi_0\rangle$, with the same
circuit (see [applying an operator or a gate](#Applying-an-operator-or-a-gate)). It is not
normalized, and we keep its norm `nx`.

**Starting the engine.** The engine starts from `phix` and its circuit, as in
[evolving a state from CA-DMRG](#Evolving-a-state-from-CA-DMRG). `tdvpsweep!` normalizes the
state at every local update (by default, `normalize = true`). After the first step, the
engine therefore holds $e^{-iHt} S^x_j |\Psi_0\rangle / n_x$, which is why `nx` appears in
`G`.

**The overlap.** The two states of the overlap are written with different circuits: `phix`
with `circuit`, and the evolved state with `circuit` followed by the gates that
`clifford_disentangle!` has added since. `inner` handles this by applying only the extra
gates (see [computing the overlap of two states](#Computing-the-overlap-of-two-states)).

## Evolving with a time-dependent Hamiltonian

For a Hamiltonian $H(t)$ that changes in time, replace it before every step by its value at
the middle of the step, as for an MPS (see
[evolving with a time-dependent Hamiltonian](../mps/howto.md#Evolving-with-a-time-dependent-Hamiltonian)).
`updateH!` takes the new Hamiltonian as `OpStrings`, in the original frame:

```julia
# hamiltonian(t): a function that returns the OpStrings of H(t)
for step = 1 : 100
    t = (step - 0.5) * dt
    os_t = hamiltonian(t)
    updateH!(engine, os_t)
    tdvpsweep!(engine, -im * dt; nsite = 2, maxdim = 128, cutoff = 1e-12)
end
```

`updateH!` rotates the new Hamiltonian through the current circuit and recomputes the
environments.

## Keeping the bond dimension in single-site TDVP

The truncation in `clifford_disentangle!(engine)` can lower the bond dimension of the MPS
part. Single-site TDVP has no way of raising it again. There are two remedies: use
`nsite = 2` or `nsite = "dynamic"`, or extend the basis with `krylov_extend!` after the gates
are kept. As for an MPS (see
[evolving with single-site TDVP](../mps/howto.md#Evolving-with-single-site-TDVP)), the sweep
right after the expansion uses `cutoff = 0.0`, so that it keeps the new basis states.

`clifford_disentangle!` returns a named tuple. Its field `accepted` tells whether the gates
were kept (see [its reference](@ref clifford_disentangle!(engine::CliffordTDVPEngine)) for
the other fields):

```julia
res = clifford_disentangle!(engine; outputlevel = 0)
if res.accepted
    krylov_extend!(engine; extension_maxdim = 16)
    tdvpsweep!(engine, -im * dt; nsite = 1, maxdim = 128, cutoff = 0.0)
else
    tdvpsweep!(engine, -im * dt; nsite = 1, maxdim = 128, cutoff = 1e-12)
end
```

## Measuring expectation values

`measure` works as for an MPS, with the circuit as an extra argument before the MPS part:

```julia
# one operator: on every site, or on site 3
sz = measure(Float64, circuit, phi, "Sz")
sz3 = measure(Float64, circuit, phi, "Sz", 3)

# a product of operators, and a sum of them (here the energy)
czz = measure(Float64, circuit, phi, ["Sz" => 2, "Sz" => 7])
e = measure(Float64, circuit, phi, os)
```

`phi` does not have to be normalized, and its orthogonality center is left where it was. A
full correlation matrix is a loop over the pairs of sites:

```julia
czz_matrix = [measure(Float64, circuit, phi, ["Sz" => i, "Sz" => j])
              for i = 1 : N, j = 1 : N]
```

## Applying an operator or a gate

When an operator acts on $|\Psi\rangle$, the circuit can stay as it is. Only the MPS part
changes, because $O |\Psi\rangle = C^\dagger \left( C O C^\dagger \right) |\phi\rangle$.
`apply` takes the operator as `OpStrings`, as a gate, or as a list of gates:

```julia
# S^x_5 |Ψ>, with the same circuit
osx = OpStrings()
osx += 1.0, "Sx" => 5
phix = apply(osx, circuit, phi)

# the same, written as a gate
gate = op("Sx", sites[5])
phig = apply(gate, circuit, phi)

# a list of gates, applied in order: first S^z_2, then S^x_5
gate2 = op("Sz", sites[2])
gates = [gate2, gate]
phis = apply(gates, circuit, phi)
```

An operator that is a single Pauli string, such as $S^x_j$ or $S^z_j$, remains a single
Pauli string after the rotation. Such an operator is applied exactly, and the bond dimensions
do not change. Anything else is applied as an `MPO`, truncated with the named arguments
`cutoff` and `maxdim`. The result is not normalized.

## Computing the overlap of two states

`inner` gives the overlap $\langle \Psi_a | \Psi_b \rangle$ of two states
$|\Psi_a\rangle = C_a^\dagger |\phi_a\rangle$ and
$|\Psi_b\rangle = C_b^\dagger |\phi_b\rangle$:

```julia
ovl = inner(phi_a, circuit_a, phi_b, circuit_b)
```

One circuit must be the start of the other: the longer circuit begins with the gates of the
shorter one, in the same order. This is always the case for two states from the same
calculation, because `clifford_dmrg(phi, circuit, ...)`, `clifford_disentangle(phi, circuit)`
and the `CliffordTDVPEngine` only ever append gates to the circuit they are given (see
[continuing a CA-DMRG calculation](#Continuing-a-CA-DMRG-calculation) and
[turning an MPS into a CAMPS](#Turning-an-MPS-into-a-CAMPS)). `inner` then applies only the
extra gates of the longer circuit, with the named arguments `cutoff` and `maxdim`.

## Rotating an operator into the frame of a circuit

`clifford_rotate` gives the rotated operator $O_C = C O C^\dagger$ as an `MPO`, and
`clifford_rotate_opstrings` gives it as `OpStrings` of Pauli strings:

```julia
HC = clifford_rotate(circuit, os, sites)                # the MPO of C H C^†
paulis = clifford_rotate_opstrings(circuit, os, sites)  # the same, as OpStrings
```

The rotation is exact (see [how it works](advanced.md#Rotating-operators)). `HC` is an
ordinary `MPO`, so you can use it anywhere the library takes one, for instance in `dmrg1`,
`dmrg2`, `StateEnvs` or `TDVPEngine`. The high-level functions, `clifford_dmrg`,
`CliffordTDVPEngine` and `measure(circuit, phi, ...)`, do this rotation themselves. You need
it only for calculations of your own in the frame of a circuit.

## Choosing the options

The defaults are a good start. These are the options worth knowing:

 - **`clifford_startdim`** (default `0`, `clifford_dmrg` only): Gates are searched only once
   the bond dimension of the MPS part has reached this value. A moderate value, such as 32,
   is usually better than the default (see
   [when to start adding gates](tutorial_dmrg.md#When-to-start-adding-gates)).
 - **`entanglement_rtol`** (default `0.005`) and **`entanglement_tol`** (default `1e-10`): A
   gate is applied only if it lowers the entropy $S$ at its bond by more than
   `max(entanglement_tol, entanglement_rtol * S)`. Do not set `entanglement_rtol` to zero:
   gates with no real gain would keep being added, and the rotated Hamiltonian would keep
   growing.
 - **`criterion`** (default `"screened_entropy"`) and **`nscreen`** (default `4`): How the
   gates are compared. By default, all gates are ranked by their Rényi-2 entropy, which is
   cheap, and the `nscreen` best are compared by their von Neumann entropy. `"entropy"`
   compares all gates by the von Neumann entropy and is slower. `"renyi2"` uses only the
   Rényi-2 entropy and is the fastest, but it may add gates that hardly lower the von
   Neumann entropy.
 - **`mpo_cutoff`** and **`mpo_maxdim`**: The compression of the `MPO` of the rotated
   Hamiltonian. Keep `mpo_maxdim` unlimited unless you accept an approximate Hamiltonian, and
   so an approximate energy.
 - **`mpo_growth_abs`** (default `8`) and **`mpo_growth_rel`** (default `0.2`), both
   `clifford_dmrg` only: The `MPO` of $H_C$ is rotated in place, and grows with the gates.
   Let `D` be the bond dimension of the `MPO` of $H$. The `MPO` of $H_C$ is rebuilt from the
   rotated terms when its bond dimension exceeds `D` by more than
   `max(mpo_growth_abs, ⌈mpo_growth_rel * D⌉)`.

## Using quantum numbers

The sites may conserve $S^z$, with `conserve_sz` (`conserve_number` for `"Qubit"`), or only
its parity, with `conserve_szparity` (`conserve_parity` for `"Qubit"`). Only the gates that
conserve the QNs are then used. A few other things change as well:

 - a circuit that you pass to a function must conserve the QNs, otherwise you get an error;
 - the rotated operators are written with `"S+"`, `"S-"` and `"Z"` when $S^z$ is conserved,
   and with `"X"`, `"iY"` and `"Z"` when only its parity is, so that every term has a definite
   flux;
 - `measure` skips the terms that would change the QNs, so `"Sx"` gives 0 when $S^z$ is
   conserved;
 - `apply` needs an operator with a definite flux: `"S+"` works with $S^z$ conserved, `"Sx"`
   does not.

With QNs, the gain of CAMPS is smaller, and can vanish: see the warning in the
[overview](overview.md#Things-to-know-before-you-start).

## Turning an MPS into a CAMPS

If you already have an MPS `psi`, for instance from plain DMRG, `clifford_disentangle` moves as
much of its entanglement as it can into a circuit:

```julia
phi, circuit = clifford_disentangle(psi; cutoff = 1e-12)
```

The result describes the same state, $|\psi\rangle = C^\dagger |\phi\rangle$, up to the
truncation of the SVDs. `clifford_disentangle` sweeps back and forth over the bonds, and
adds a gate wherever one lowers the entanglement. It stops after a full sweep in which no
gate was added. The bond dimension of `phi` never exceeds that of `psi`, unless you raise
`maxdim`. `psi` itself is not changed.

If the state is already a CAMPS, pass its circuit too, and the new gates are appended to a
copy of it:

```julia
phi2, circuit2 = clifford_disentangle(phi, circuit; cutoff = 1e-12)
```

You rarely need to do this by hand: `clifford_dmrg` and `clifford_disentangle!` of the
`CliffordTDVPEngine` add gates as they go.

## Building a circuit by hand

A circuit can be built gate by gate with `push!`. `apply` applies it to an MPS `psi`, and
`ops` returns its gates as ITensors:

```julia
circuit = CliffordCircuit()
push!(circuit, 3 => "CX12 * H1")  # on sites 3 and 4: H on site 3, then a CNOT
push!(circuit, 1 => "SWAP")       # on sites 1 and 2

phi = apply(circuit, psi; cutoff = 1e-12)  # φ = C ψ: psi in the frame of the circuit
gates = ops(circuit, sites)                # the gates as ITensors
```

A gate is named by a product of standard gates: `"Id"`, `"H1"`, `"H2"`, `"S1"`, `"S2"`,
`"CX12"`, `"CX21"`, `"CZ"`, `"SWAP"` and `"iSWAP"`. In these names, `1` is the left site of
the bond and `2` the right one: `"H1"` is a Hadamard gate on the left site, and `"CX12"` a
CNOT with its control on the left site. The product is read like an operator product: in
`"CX12 * H1"`, the gate $H_1$ acts first. The gates of a circuit act in the order in which
they were added.
