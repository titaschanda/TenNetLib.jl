# Tutorial: ground states with DMRG

The density matrix renormalization group (DMRG) finds the ground state of a Hamiltonian in the
form of a matrix product state (MPS). It sweeps back and forth through the chain, and at each
step replaces the tensors of two neighboring sites (two-site DMRG) or of one site (single-site
DMRG) by the lowest eigenvector of an effective Hamiltonian.

In this tutorial, we find the ground state of the Heisenberg chain of $N$ spins $1/2$ with open
boundaries,
```math
H = \sum_{j=1}^{N-1} \vec{S}_j \cdot \vec{S}_{j+1}
  = \sum_{j=1}^{N-1} \left[ S^z_j S^z_{j+1} + \tfrac{1}{2} \left( S^+_j S^-_{j+1} + S^-_j S^+_{j+1} \right) \right] ,
```
in the sector of total magnetization $S^z = 0$.

## The code

```julia
using ITensors, ITensorMPS, TenNetLib

let
    N = 64
    sites = siteinds("S=1/2", N; conserve_qns = true)

    os = OpStrings()
    for j = 1 : N - 1
        os += 1.0, "Sz" => j, "Sz" => j + 1
        os += 0.5, "S+" => j, "S-" => j + 1
        os += 0.5, "S-" => j, "S+" => j + 1
    end
    H = MPO(os, sites)

    neel = [isodd(n) ? "Up" : "Dn" for n = 1 : N]
    psi0 = random_mps(sites, neel; linkdims = 4)

    params = DMRGParams(; maxdim = [32, 64, 128],
                        nsweeps = [4, 4, 4],
                        cutoff = 1e-12,
                        noise = [1e-4, 1e-6, 0.0],
                        noisedecay = 2.0,
                        disable_noise_after = [3, 3, -1])

    energy, psi = dmrg2(psi0, H, params)
end
```

The same script is in [`examples/dmrg.jl`](https://github.com/titaschanda/TenNetLib.jl/blob/main/examples/dmrg.jl) of the repository.

## Step by step

The snippets in the rest of this tutorial use the variables of the code above (`N`, `sites`,
`os`, `H`, `psi0`, `params`, `psi`) as if they were defined at the top level.

### Site indices

The site indices are made with `siteinds` of ITensors. With `conserve_qns = true`, they carry
the quantum number $S^z$; every tensor of the MPS then conserves it, and DMRG stays in the
symmetry sector of the initial state.

```julia
sites = siteinds("S=1/2", N; conserve_qns = true)
```

### The Hamiltonian

The Hamiltonian is written as an [`OpStrings`](../base/opstrings.md). Each `os += ...` adds one
term: a coefficient, followed by pairs of an operator name and a site. The operator names are
those that ITensors defines for the site type. The `OpStrings` is then converted to an `MPO`:

```julia
H = MPO(os, sites)
```

### The initial state

`random_mps` of ITensorMPS builds a random MPS around a product state, here the Néel state.
The random MPS lies in the same symmetry sector as the product state, $S^z = 0$.

```julia
neel = [isodd(n) ? "Up" : "Dn" for n = 1 : N]
psi0 = random_mps(sites, neel; linkdims = 4)
```

### The sweeps

[`DMRGParams`](@ref) sets the parameters of the sweeps. The sweeps are grouped in stages: stage
$i$ runs `nsweeps[i]` sweeps with at most `maxdim[i]` states on each bond. The other parameters
are either one number for all stages, or a vector with one value per stage:
 - `cutoff`: the largest total weight discarded in a truncation, i.e., the sum of the
   discarded squared singular values relative to the sum of all squared singular values,
 - `noise`: the strength of the noise at the start of the stage,
 - `noisedecay`: the noise is divided by this number after each sweep,
 - `disable_noise_after`: the number of sweeps after which the noise is switched off. With the
   default, `-1`, it is never switched off.

The noise is a small perturbation of the reduced density matrix used in each truncation. It
helps DMRG leave a local minimum, and lets the bonds of single-site DMRG (`dmrg1`, see
below) grow.

In our example, the first stage runs 4 sweeps with at most 32 states per bond. Its noise
starts at $10^{-4}$, is halved after every sweep, and is switched off after the third sweep,
so that the last sweep of the stage runs without noise. The second stage does the same with
at most 64 states, and the third stage runs 4 sweeps with at most 128 states and no noise.

### Running DMRG

[`dmrg2`](@ref dmrg2(::MPS, ::MPO, ::DMRGParams)) runs two-site DMRG and returns the energy and
the final state. [`dmrg1`](dmrg.md) runs single-site DMRG with the same arguments. It is
cheaper per sweep, but its bonds grow only through the noise: for `dmrg1`, every stage that
raises `maxdim` needs noise. In the `params` above, the last stage has no noise, so with
`dmrg1` the bonds would stay at 64 in that stage. Single-site DMRG therefore gets its own
parameters, with noise in every stage:

```julia
energy, psi = dmrg2(psi0, H, params)

params1 = DMRGParams(; maxdim = [32, 64, 128],
                     nsweeps = [4, 4, 4],
                     cutoff = 1e-12,
                     noise = [1e-4, 1e-6, 1e-8],
                     noisedecay = 2.0,
                     disable_noise_after = [3, 3, 3])
energy, psi = dmrg1(psi0, H, params1)
```

After each sweep, a summary is printed: the energy, the entanglement entropy of the middle
bond, the largest bond dimension, the largest truncation error and the time of the sweep. The
named argument `outputlevel = 0` turns this off, and `outputlevel = 2` prints every local
update as well. With the named arguments `energy_err_goal` and `entropy_err_goal`, a stage ends
early once the energy, or the entanglement entropy of the middle bond, changes by less than the
given value between two consecutive sweeps without noise in that stage. If both are given,
both conditions must hold.

## Measuring the ground state

[`measure`](measure.md) computes the expectation value of one operator on every site, or
of a product of operators on any sites. [`entanglement_entropy`](@ref entanglement_entropy(::MPS, ::Int)) gives
the entanglement entropy of a bond, and [`bond_spectrum`](@ref bond_spectrum(::MPS, ::Int))
its entanglement spectrum.

```julia
sz = measure(Float64, psi, "Sz")                      # <Sz_j> for every j
czz = measure(Float64, psi, ["Sz" => 1, "Sz" => 10])  # <Sz_1 Sz_10>
cpm = measure(psi, ["S+" => 3, "S-" => 8])            # <S+_3 S-_8>

S = entanglement_entropy(psi, N ÷ 2)
spectrum = bond_spectrum(psi, N ÷ 2; by_charge = true)
```

DMRG keeps the MPS in canonical form: every tensor except one is an isometry, left-orthogonal
to the left of the exceptional tensor and right-orthogonal to its right. This exceptional
tensor is the orthogonality center. Norms and local expectation values then need only the
tensors around the center, and the functions above move the center of the MPS they are given
to where they need it.

## Where to go next

This tutorial covered one complete calculation. The [how-to guides for MPS](howto.md) build on
it, one task per section:

 - [finding excited states](howto.md#Finding-excited-states),
 - [continuing a calculation with other parameters](howto.md#Continuing-a-calculation-with-other-parameters),
 - [leaving a local minimum with the Global Subspace Expansion](howto.md#Leaving-a-local-minimum-with-the-Global-Subspace-Expansion),
 - [following the ground state while the Hamiltonian changes](howto.md#Following-the-ground-state-while-the-Hamiltonian-changes).

[Writing Hamiltonians](../start/hamiltonians.md) shows the other forms the Hamiltonian can take,
and [Choosing the parameters](../start/parameters.md) how to set `DMRGParams`. To control
each sweep or each local update yourself, see
[How it works](advanced.md#Writing-sweeps-and-local-updates-by-hand).

**Next:** [Tutorial: time evolution with TDVP](tutorial_tdvp.md).
