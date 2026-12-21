# How-to guides for CAMPS

Short recipes for working with Clifford-augmented MPS $|\Psi\rangle = C^\dagger |\phi\rangle$.
Each section answers one question, from turning an existing MPS into a CAMPS to what to do
when a calculation goes wrong.

!!! info "Assumes"
    The chain of the [tutorial on CA-DMRG](tutorial_dmrg.md): `N`, the number of sites;
    `sites`, the site indices (`"S=1/2"`, without QNs); `os`, the Heisenberg chain as
    `OpStrings`; `params`, a `DMRGParams`; and `phi` and `circuit`, the MPS part and the
    circuit of a ground state found by `clifford_dmrg`.

## Turning an MPS into a CAMPS

If you already have an MPS `psi`, for instance from plain DMRG, `clifford_disentangle` moves as
much of its entanglement as it can into a circuit:

```julia
phi, circuit = clifford_disentangle(psi; cutoff = 1e-12)
```

The result describes the same state, $|\psi\rangle = C^\dagger |\phi\rangle$, up to the
truncation of the SVDs. `clifford_disentangle` sweeps back and forth over the bonds, adding
a gate wherever one lowers the entanglement, and stops after a full sweep in which no gate
was added. The bond dimension of `phi` never exceeds that of `psi`, unless you raise
`maxdim`. `psi` itself is not changed.

If the state is already a CAMPS, pass its circuit too, and the new gates are appended to a
copy of it:

```julia
phi2, circuit2 = clifford_disentangle(phi, circuit; cutoff = 1e-12)
```

You rarely need to do this by hand: `clifford_dmrg` and `clifford_disentangle!` of the
`CliffordTDVPEngine` add gates as they go.

## Measuring expectation values and correlation functions

`measure` works as for an MPS, with the circuit as an extra first argument:

```julia
sz = measure(Float64, circuit, phi, "Sz")                    # on every site
sz3 = measure(Float64, circuit, phi, "Sz", 3)                 # on site 3
czz = measure(Float64, circuit, phi, ["Sz" => 2, "Sz" => 7])  # a product of operators
e = measure(Float64, circuit, phi, os)                        # a sum, e.g. the energy
```

Behind the scenes, the operator is rotated into Pauli strings, which are then measured in
`phi`. `phi` does not have to be normalized, and its orthogonality center is left where it
was. A full correlation matrix is simply a loop over the pairs of sites:

```julia
czz = [measure(Float64, circuit, phi, ["Sz" => i, "Sz" => j]) for i = 1 : N, j = 1 : N]
```

Always pass the circuit: `measure(phi, ...)` without it measures the MPS part, not the
state.

## Applying an operator or a gate

When an operator acts on $|\Psi\rangle$, the circuit can stay as it is. Only the MPS part
changes, because $O |\Psi\rangle = C^\dagger \left( C O C^\dagger \right) |\phi\rangle$.
`apply` takes the operator as `OpStrings`, as a gate, or as a list of gates:

```julia
osx = OpStrings()
osx += 1.0, "Sx" => 5
phix = apply(osx, circuit, phi)                     # S^x_5 |Ψ>, with the same circuit
phig = apply(op("Sx", sites[5]), circuit, phi)      # the same, written as a gate
phis = apply([op("Sz", sites[2]), op("Sx", sites[5])], circuit, phi)   # first S^z_2
```

A spin or Pauli operator on a single site remains a single Pauli string after the rotation.
Such an operator is applied exactly, and the bond dimensions do not change. Anything else is
applied as an `MPO`, truncated with the named arguments `cutoff` and `maxdim`. The result is
not normalized.

## Computing the overlap of two states

```julia
ovl = inner(phi_a, circuit_a, phi_b, circuit_b)
```

returns $\langle \Psi_a | \Psi_b \rangle$. One circuit must be the start of the other. The
function then applies only the gates that the longer circuit has in addition, with `cutoff`
and `maxdim`. This is always the case for two states from the same calculation, because
`clifford_dmrg(phi, circuit, ...)`, `clifford_disentangle(phi, circuit)` and the
`CliffordTDVPEngine` only ever append gates to the circuit they are given.

## Rotating an operator into the frame of a circuit

```julia
HC = clifford_rotate(circuit, os, sites)                 # the MPO of C H C^†
paulis = clifford_rotate_opstrings(circuit, os, sites)   # the same, as OpStrings
```

The rotation is exact: each Pauli string of `os` is carried through the gates and comes out
as one Pauli string. `HC` is an ordinary `MPO`, so you can use it anywhere the library takes
one, for instance in `dmrg1`, `dmrg2`, `StateEnvs` or `TDVPEngine`. The high-level functions
(`clifford_dmrg`, `CliffordTDVPEngine` and `measure(circuit, phi, ...)`) do this rotation
themselves; you need it only for calculations of your own in the frame of a circuit.

## Finding excited states

CA-DMRG looks for the ground state only. For an excited state, stay in the frame of the
ground state's circuit and use ordinary DMRG, with the rotated Hamiltonian and the MPS part of
the ground state as the penalty state:

```julia
HC = clifford_rotate(circuit, os, sites)
energy1, phi1 = dmrg2(random_mps(sites; linkdims = 4), HC, [phi], params; weight = 10.0)
measure(Float64, circuit, phi1, "Sz")                    # with the same circuit
```

## Converging further at a fixed circuit

When the search of `clifford_dmrg` has paused, the circuit stays fixed, and one-site DMRG of
the rotated Hamiltonian refines the MPS part more cheaply than more two-site sweeps:

```julia
HC = clifford_rotate(circuit, os, sites)
energy, phi = dmrg1(phi, HC, DMRGParams(; maxdim = [128], nsweeps = [4], cutoff = 1e-12))
```

## Continuing a CA-DMRG calculation

```julia
params2 = DMRGParams(; maxdim = [256], nsweeps = [6], cutoff = 1e-12)
energy, phi2, circuit2 = clifford_dmrg(phi, circuit, os, params2)
```

## Evolving a state from CA-DMRG

```julia
engine = CliffordTDVPEngine(phi, circuit, os2)
```

starts a time evolution from $C^\dagger |\phi\rangle$ with the Hamiltonian `os2`, for example
after a global quench, or after a local one made with `apply` (see the
[tutorial on time evolution](tutorial_tdvp.md)). The engine rotates `os2` through `circuit`
first. For a Hamiltonian that changes in time, set it before each step with `updateH!`,
always written in the original frame:

```julia
# H(t): a function that returns the `OpStrings` of the Hamiltonian at time t
for step = 1 : 100
    updateH!(engine, H((step - 0.5) * dt))
    tdvpsweep!(engine, -im * dt; nsite = 2, maxdim = 128, cutoff = 1e-12)
end
```

`updateH!` rotates the new Hamiltonian through the current circuit and recomputes the
environments.

## Keeping the bond dimension in one-site TDVP

The truncation in `clifford_disentangle!(engine)` can lower the bond dimension of the MPS
part, and one-site TDVP has no way of raising it again. Either extend the basis after
disentangling,

```julia
res = clifford_disentangle!(engine; outputlevel = 0)
res.accepted && krylov_extend!(engine; extension_maxdim = 16)
tdvpsweep!(engine, -im * dt; nsite = 1, maxdim = 128, cutoff = 1e-12)
```

or use `nsite = 2` or `nsite = "dynamic"`.

## Choosing the options

The defaults are a good start. These are the options worth knowing:

 - **`clifford_startdim`** (`clifford_dmrg` only, default `0`). Gates are searched only once
   the bond dimension of the MPS part has reached this value. Gates found early fit a poor
   approximation of the ground state, and stay in the circuit. A moderate value, such as 32,
   is usually better than the default.
 - **`entanglement_rtol`** (default `0.005`) and **`entanglement_tol`** (default tiny). A
   gate is applied only if it lowers the entropy $S$ at its bond by more than
   `max(entanglement_tol, entanglement_rtol * S)`. Do not set `entanglement_rtol` to zero:
   gates with no real gain would keep being added, and the rotated Hamiltonian would keep
   growing.
 - **`criterion`** (default `"screened_entropy"`) and **`nscreen`** (default `4`). How the
   gates are compared. By default, all gates are ranked by their Rényi-2 entropy, which is
   cheap, and the `nscreen` best are compared by their von Neumann entropy. `"entropy"`
   compares all gates by the von Neumann entropy and is slower; `"renyi2"` uses only the
   Rényi-2 entropy and is the fastest, but it may add gates that hardly lower the von
   Neumann entropy.
 - **`mpo_cutoff`** and **`mpo_maxdim`**. The compression of the `MPO` of the rotated
   Hamiltonian. Keep `mpo_maxdim` unlimited unless you accept an approximate Hamiltonian, and
   so an approximate energy.
 - **`mpo_growth_abs`** (default `8`) and **`mpo_growth_rel`** (default `0.2`)
   (`clifford_dmrg` only). When the `MPO` of $H_C$, rotated in place, has grown beyond that
   of $H$ by more than `max(mpo_growth_abs, ⌈mpo_growth_rel D⌉)`, with `D` the bond
   dimension of the `MPO` of $H$, it is rebuilt from the rotated terms.

## Using quantum numbers

The sites may conserve $S^z$ (`conserve_sz`, or `conserve_number` for `"Qubit"`) or only its
parity (`conserve_szparity`, or `conserve_parity`). Only the gates that conserve the QNs are
then used. A few other things change as well:

 - a circuit that you pass to a function must conserve the QNs, otherwise you get an error;
 - the rotated operators are written with `"S+"`, `"S-"` and `"Z"` when $S^z$ is conserved,
   and with `"X"`, `"iY"` and `"Z"` when only its parity is, so that every term has a definite
   flux;
 - `measure` skips the terms that would change the QNs, so `"Sx"` gives 0 when $S^z$ is
   conserved;
 - `apply` needs an operator with a definite flux: `"S+"` works with $S^z$ conserved, `"Sx"`
   does not.

With $S^z$ conserved, only 4 gates are available, and they may not help at all. Compare with
a run without QNs, and with plain DMRG with QNs, before relying on the result.

## Building a circuit by hand

```julia
circuit = CliffordCircuit()
push!(circuit, 3 => "CX12 * H1")        # on sites 3 and 4: H on site 3, then a CNOT
push!(circuit, 1 => "SWAP")             # on sites 1 and 2
phi = apply(circuit, psi; cutoff = 1e-12)            # φ = C ψ: psi in the frame of the circuit
gates = ops(circuit, sites)                          # the gates as ITensors
```

A gate is written as a product of the standard gates `"Id"`, `"H1"`, `"H2"`, `"S1"`, `"S2"`,
`"CX12"`, `"CX21"`, `"CZ"`, `"SWAP"` and `"iSWAP"`, where `1` is the left site of the bond
and `2` the right one. The product is read like an operator product: in `"CX12 * H1"`, the
gate $H_1$ acts first. The gates of a circuit act in the order in which they were added.

## When something goes wrong

The errors of CAMPS and their solutions are collected in
[Troubleshooting](../troubleshooting.md#Clifford-augmented-MPS).
