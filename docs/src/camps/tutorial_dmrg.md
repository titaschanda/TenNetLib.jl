# Tutorial: ground states with CA-DMRG

Clifford-augmented DMRG (CA-DMRG) finds a ground state in the form
$|\Psi\rangle = C^\dagger |\phi\rangle$ introduced in the [overview](overview.md). It is
two-site DMRG of the MPS part $|\phi\rangle$ with the rotated Hamiltonian
$H_C = C H C^\dagger$, plus one extra step in every local update. Before the truncation,
CA-DMRG applies the two-site Clifford gate that lowers the entanglement at the bond the most,
and adds it to the circuit. [How it works](advanced.md#The-sweeps-of-CA-DMRG) gives the
details.

In this tutorial, we compute the ground state of the Heisenberg chain of $N$ spins $1/2$,
```math
H = \sum_{j=1}^{N-1} \vec{S}_j \cdot \vec{S}_{j+1}
  = \sum_{j=1}^{N-1} \left[ S^z_j S^z_{j+1} + \tfrac{1}{2} \left( S^+_j S^-_{j+1} + S^-_j S^+_{j+1} \right) \right] ,
```
and measure its magnetization and a correlation function. If you have not used DMRG in
TenNetLib.jl before, the tutorial [ground states with DMRG](../mps/tutorial_dmrg.md) does the
same with plain DMRG, and explains the parameters in more detail.

## The code

```julia
using ITensors, ITensorMPS, TenNetLib

let
    N = 64
    sites = siteinds("S=1/2", N)

    os = OpStrings()
    for j = 1 : N - 1
        os += 1.0, "Sz" => j, "Sz" => j + 1
        os += 0.5, "S+" => j, "S-" => j + 1
        os += 0.5, "S-" => j, "S+" => j + 1
    end

    psi0 = random_mps(sites; linkdims = 4)

    params = DMRGParams(; maxdim = [16, 32, 64, 128],
                        nsweeps = [4, 4, 6, 6],
                        cutoff = 1e-12,
                        noise = 1e-4,
                        noisedecay = 2,
                        disable_noise_after = 3)

    energy, phi, circuit = clifford_dmrg(psi0, os, params; clifford_startdim = 32)

    sz = measure(Float64, circuit, phi, "Sz")
    czz = measure(Float64, circuit, phi, ["Sz" => N ÷ 2, "Sz" => N ÷ 2 + 1])

    println(energy, "  ", length(circuit), "  ", maxlinkdim(phi))
end
```

The same script is in
[`examples/camps_dmrg.jl`](https://github.com/titaschanda/TenNetLib.jl/blob/main/examples/camps_dmrg.jl)
of the repository.

## Step by step

The snippets below use the variables of the code above (`N`, `sites`, `os`, `psi0`,
`params`, `energy`, `phi`, `circuit`) as if they were defined at the top level.

### Sites without quantum numbers

Unlike in most DMRG calculations, the sites here do not conserve $S^z$, so that CA-DMRG can
use all 20 gates. With $S^z$ conserved, it could use only 4 of them, and the gain can vanish
(see the warning in the [overview](overview.md#Things-to-know-before-you-start)):

```julia
sites = siteinds("S=1/2", N)
```

### The Hamiltonian as `OpStrings`

The Hamiltonian is written as an `OpStrings`, as in the
[DMRG tutorial](../mps/tutorial_dmrg.md#The-Hamiltonian), but it is passed to
`clifford_dmrg` in this form, not as an `MPO`:

```julia
os = OpStrings()
for j = 1 : N - 1
    os += 1.0, "Sz" => j, "Sz" => j + 1
    os += 0.5, "S+" => j, "S-" => j + 1
    os += 0.5, "S-" => j, "S+" => j + 1
end
```

CA-DMRG builds the `MPO` itself. From time to time it rebuilds it from the rotated terms, as
explained in [reading the output](#Reading-the-output).

### The initial state

The initial state is a random MPS with bonds of dimension 4. Without QNs, there is no
symmetry sector to fix, so `random_mps` needs no product state, unlike in the
[DMRG tutorial](../mps/tutorial_dmrg.md#The-initial-state):

```julia
psi0 = random_mps(sites; linkdims = 4)
```

### The parameters

The parameters mean the same as for `dmrg2` (see
[the DMRG tutorial](../mps/tutorial_dmrg.md#The-parameters)): four stages of increasing bond
dimension, each with its number of sweeps, and noise during the first sweeps of each stage:

```julia
params = DMRGParams(; maxdim = [16, 32, 64, 128],
                    nsweeps = [4, 4, 6, 6],
                    cutoff = 1e-12,
                    noise = 1e-4,
                    noisedecay = 2,
                    disable_noise_after = 3)
```

### Running CA-DMRG

[`clifford_dmrg`](@ref clifford_dmrg(psi0::MPS, os::OpStrings, params::DMRGParams)) runs
CA-DMRG, and returns the energy, the MPS part `phi` and the circuit `circuit`:

```julia
energy, phi, circuit = clifford_dmrg(psi0, os, params; clifford_startdim = 32)
```

The initial state `psi0` is not changed.

### When to start adding gates

The named argument `clifford_startdim = 32` makes CA-DMRG start the search for gates only
once the bond dimension of the MPS part has reached 32. With the default,
`clifford_startdim = 0`, the search starts right away.

Each gate is chosen for the state as it is when the gate is added. In the first sweeps, that
state is still a poor approximation of the ground state: here, the calculation starts from a
random MPS. Gates chosen for it fit the wrong state and make the Pauli strings of $H_C$
longer. They also stay in the circuit, since later sweeps can only add more gates on top of
them. A few cheap sweeps without gates give a better start.

Once the search has started, a gate is added only if it lowers the entanglement at its bond
by more than a threshold, set by the named arguments `entanglement_rtol` and
`entanglement_tol` (see [choosing the options](howto.md#Choosing-the-options)).

### Reading the output

After every sweep, CA-DMRG prints the usual output of `dmrg2`, followed by a line about the
gates. This line first gives the state of the search:
 - `Clifford=off`: `clifford_startdim` has not been reached yet;
 - `Clifford=on`: gates are searched at every bond;
 - `Clifford=paused`: the last full sweep found no gate worth adding. The search waits for
   the next stage of `params`, whose larger bond dimension usually leaves room for new
   gates.

It then gives the number of gates found in the sweep and in total, and `MPOMaxLinkDim`, the
largest bond dimension of the `MPO` of $H_C$, with its limit. The gates make some Pauli
strings longer. The `MPO` is rotated in place, and grows with them. When it exceeds the limit
after a sweep, CA-DMRG builds a new `MPO` from the rotated terms and recomputes the
environments. The new `MPO` is usually more compact. The options `mpo_growth_abs` and
`mpo_growth_rel` set the limit (see [choosing the options](howto.md#Choosing-the-options)).

Keep in mind that the entropies printed by the sweeps are those of the MPS part, not of the
state $|\Psi\rangle$.

## Measuring the ground state

To measure the state, `measure` needs the circuit as well as the MPS part. It rotates the
operator through the circuit into Pauli strings, and measures those in `phi`:

```julia
sz = measure(Float64, circuit, phi, "Sz")
czz = measure(Float64, circuit, phi, ["Sz" => N ÷ 2, "Sz" => N ÷ 2 + 1])
```

Leaving the circuit out, as in `measure(phi, "Sz")`, would measure the MPS part instead,
which is not what we want. As a check, the energy can be measured with the Hamiltonian
itself:

```julia
e = measure(Float64, circuit, phi, os)  # the same as `energy`
```

## Where to go next

The [how-to guides for CAMPS](howto.md) continue from this ground state, one task per section:

 - [finding excited states](howto.md#Finding-excited-states), in the frame of the ground
   state's circuit,
 - [converging further at a fixed circuit](howto.md#Converging-further-at-a-fixed-circuit),
   with the cheaper single-site DMRG,
 - [continuing a CA-DMRG calculation](howto.md#Continuing-a-CA-DMRG-calculation), for example
   with a larger bond dimension,
 - [comparing with plain DMRG](howto.md#Comparing-with-plain-DMRG), to see whether CA-DMRG
   pays off,
 - [choosing the options](howto.md#Choosing-the-options) of `clifford_dmrg`.

**Next:** [Tutorial: time evolution](tutorial_tdvp.md).
