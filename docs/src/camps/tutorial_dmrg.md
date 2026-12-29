# Tutorial: ground states with CA-DMRG

Clifford-augmented DMRG (CA-DMRG) finds a ground state in the form
$|\Psi\rangle = C^\dagger |\phi\rangle$ described in the [overview](overview.md). It runs
two-site DMRG on the MPS part $|\phi\rangle$, with the rotated Hamiltonian
$H_C = C H C^\dagger$, and adds one step to every local update. Once the eigensolver has
found the two-site tensor $\theta$, CA-DMRG looks for the two-site Clifford gate $U$ that
removes the most entanglement from $\theta$, and applies it:
```math
\theta \to U \theta , \qquad H_C \to U H_C U^\dagger , \qquad C \to U C .
```
Only then is $\theta$ split by the SVD, so the truncation sees the disentangled tensor. The
gate changes only the two tensors of the `MPO` at the bond, which is why the environments
stored by DMRG remain valid and the sweep simply goes on.

In this tutorial we compute the ground state of the Heisenberg chain of $N$ spins $1/2$,
```math
H = \sum_{j=1}^{N-1} \vec{S}_j \cdot \vec{S}_{j+1}
  = \sum_{j=1}^{N-1} \left[ S^z_j S^z_{j+1} + \tfrac{1}{2} \left( S^+_j S^-_{j+1} + S^-_j S^+_{j+1} \right) \right] ,
```
measure the magnetization and a correlation function, and find the first excited state. If
you have not used DMRG in TenNetLib.jl before, the tutorial
[ground states with DMRG](../mps/tutorial_dmrg.md) does the same with plain DMRG and explains the
parameters in more detail.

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
    params = DMRGParams(; maxdim = [16, 32, 64, 128], nsweeps = [4, 4, 6, 6],
                        cutoff = 1e-12, noise = 1e-4, noisedecay = 2,
                        disable_noise_after = 3)

    energy, phi, circuit = clifford_dmrg(psi0, os, params; clifford_startdim = 32)

    sz = measure(Float64, circuit, phi, "Sz")
    czz = measure(Float64, circuit, phi, ["Sz" => N ÷ 2, "Sz" => N ÷ 2 + 1])
    println(energy, "  ", length(circuit), "  ", maxlinkdim(phi))
end
```

The same script is in [`examples/camps_dmrg.jl`](https://github.com/titaschanda/TenNetLib.jl/blob/main/examples/camps_dmrg.jl) of the repository.

## Step by step

The snippets below use the variables of the code above: `N`, `sites`, `os`, `psi0`,
`params`, `energy`, `phi` and `circuit`.

### Sites without quantum numbers

```julia
sites = siteinds("S=1/2", N)
```

Unlike in most DMRG calculations, the sites here do not conserve $S^z$. This is deliberate.
With $S^z$ conserved, CA-DMRG may only use the 4 Clifford gates that conserve it, and for the
Heisenberg chain none of them helps. Without QNs, all 20 gates are available, and this is
where CA-DMRG gains.

### The Hamiltonian as `OpStrings`

The Hamiltonian is passed as the `OpStrings` `os`, not as an `MPO`. CA-DMRG builds the `MPO`
itself, and from time to time it rebuilds it from the rotated terms, as explained below.

### The parameters

```julia
params = DMRGParams(; maxdim = [16, 32, 64, 128], nsweeps = [4, 4, 6, 6],
                    cutoff = 1e-12, noise = 1e-4, noisedecay = 2,
                    disable_noise_after = 3)
```

The sweeps are those of `dmrg2`, and `params` means the same as there: four levels of
increasing bond dimension, each with its number of sweeps, and noise during the first sweeps
of each level.

### When to start adding gates

```julia
energy, phi, circuit = clifford_dmrg(psi0, os, params; clifford_startdim = 32)
```

The named argument `clifford_startdim = 32` tells CA-DMRG to wait for gates until the bond
dimension of the MPS part has reached 32. The reason is that gates are chosen to disentangle
the state as it is at that moment. In the first sweeps, that state is still a poor
approximation of the ground state, here a random MPS. Gates chosen for it fit the wrong
state, make the Pauli strings of $H_C$ longer, and stay in the circuit; later sweeps can only
add more gates on top of them. A few cheap sweeps without gates give a better starting point.
With the default, `clifford_startdim = 0`, the search starts right away.

A second named argument decides whether a gate is worth adding. By default
(`entanglement_rtol = 0.005`), a gate is applied only if it lowers the entanglement entropy
$S$ at its bond by more than $0.005\, S$. A gate that gains almost nothing still makes the
Pauli strings of $H_C$ longer, and so the `MPO` larger and every later sweep slower.

### Reading the output

After every sweep, CA-DMRG prints the usual line of `dmrg2`, followed by a line about the
gates. `Clifford=off` means that `clifford_startdim` has not been reached yet, and
`Clifford=on` that gates are searched at every bond. `Clifford=paused` means that the last
full sweep did not find any gate worth adding; the search then waits for the next level of
`params`, whose larger bond dimension usually leaves room for new gates. The line also gives
the number of gates found in the sweep and in total.

The last number, `MPOMaxLinkDim`, is the largest bond dimension of the `MPO` of $H_C$. Every
gate makes some Pauli strings longer, and the `MPO`, which is rotated in place, grows with
them. When it has grown by more than 8 or by 20 %, whichever is larger, CA-DMRG builds a new
`MPO` from the rotated terms, which is usually more compact, and recomputes the
environments. The options `mpo_growth_abs` and `mpo_growth_rel` set these limits.

Keep in mind that the entropies printed by the sweeps are those of the MPS part, not of the
state $|\Psi\rangle$.

### The result

`clifford_dmrg` returns the energy, the MPS part `phi` and the circuit `circuit`. The initial
state `psi0` is not changed.

### Measuring the state

```julia
sz = measure(Float64, circuit, phi, "Sz")
czz = measure(Float64, circuit, phi, ["Sz" => N ÷ 2, "Sz" => N ÷ 2 + 1])
```

To measure the state, `measure` needs the circuit as well as the MPS part. It rotates the
operator through the circuit into Pauli strings and measures those in `phi`. Leaving the
circuit out, as in `measure(phi, "Sz")`, would measure the MPS part instead, which is not
what we want. As a check, the energy can be measured with the Hamiltonian itself:

```julia
measure(Float64, circuit, phi, os)          # the same as `energy`
```

## Does it pay off?

CA-DMRG should reach a lower energy than plain DMRG at the same bond dimension, or the same
energy at a smaller one. To see this for your model, run plain two-site DMRG with the same
parameters,

```julia
energy_plain, psi = dmrg2(psi0, MPO(os, sites), params)
```

and compare the energies at the end of each level of `params`. A sweep of CA-DMRG costs more
than a sweep of plain DMRG at the same bond dimension, because the `MPO` of $H_C$ is larger
than that of $H$. The comparison that matters is therefore the accuracy reached for a given
computing time.

## Where to go next

The [how-to guides for CAMPS](howto.md) continue from this ground state, one task per section:

 - [converging further at a fixed circuit](howto.md#Converging-further-at-a-fixed-circuit),
   with the cheaper one-site DMRG,
 - [finding excited states](howto.md#Finding-excited-states), in the frame of the ground
   state's circuit,
 - [continuing a CA-DMRG calculation](howto.md#Continuing-a-CA-DMRG-calculation), for example
   with a larger bond dimension,
 - [choosing the options](howto.md#Choosing-the-options) of `clifford_dmrg`.

**Next:** [Tutorial: time evolution](tutorial_tdvp.md).
