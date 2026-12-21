# DMRG with MPS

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
the final state. [`dmrg1`](../mps/dmrg.md) runs single-site DMRG with the same arguments. It is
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
update as well. With the named arguments `energyErrGoal` and `entropyErrGoal`, a stage ends
early once the energy, or the entanglement entropy of the middle bond, changes by less than the
given value between two sweeps without noise. If both are given, both conditions must hold.

## Excited states

To find excited states, DMRG minimizes the energy of
```math
H' = H + w \sum_k |\psi_k\rangle\langle\psi_k| ,
```
where $|\psi_k\rangle$ are the states found before. If the weight $w$ is larger than the
energy difference between the state we look for and the ground state, the lowest state of
$H'$ is the next excited state of $H$. The states
$|\psi_k\rangle$ are given as a vector before the parameters:

```julia
energy0, psi_gs = dmrg2(psi0, H, params)
energy1, psi1 = dmrg2(psi0, H, [psi_gs], params; weight = 10.0)
energy2, psi2 = dmrg2(psi0, H, [psi_gs, psi1], params; weight = 10.0)
```

## Measurements

[`measure`](../mps/measure.md) computes the expectation values of one operator on every site,
or of a product of operators on any sites. [`entropy`](@ref TenNetLib.entropy(::MPS, ::Int))
gives the entanglement entropy of a bond, and [`bond_spectrum`](@ref bond_spectrum(::MPS, ::Int))
its entanglement spectrum.

```julia
sz = measure(Float64, psi, "Sz")                      # <Sz_j> for every j
czz = measure(Float64, psi, ["Sz" => 1, "Sz" => 10])  # <Sz_1 Sz_10>
cpm = measure(psi, ["S+" => 3, "S-" => 8])            # <S+_3 S-_8>

S = entropy(psi, N ÷ 2)
spectrum = bond_spectrum(psi, N ÷ 2; by_charge = true)
```

DMRG keeps the MPS in canonical form: every tensor except one is an isometry (it is
left-orthogonal if it lies to the left of the exceptional tensor, and right-orthogonal if it
lies to the right). The exceptional tensor is the orthogonality center. The norm of the state
and local expectation values can then be computed from the tensors around the center alone.
The functions above move the orthogonality center of the MPS they are given to the sites they
need.

## Other forms of the Hamiltonian

The Hamiltonian can also be given as a vector of MPOs, whose sum is the Hamiltonian, or as a
[`CouplingModel`](@ref), which keeps the terms apart and applies them one at a time. Here the
Heisenberg chain is split into its $S^z S^z$ terms and its spin-flip terms:

```julia
os_zz = OpStrings()
os_flip = OpStrings()
for j = 1 : N - 1
    os_zz += 1.0, "Sz" => j, "Sz" => j + 1
    os_flip += 0.5, "S+" => j, "S-" => j + 1
    os_flip += 0.5, "S-" => j, "S+" => j + 1
end
H_zz = MPO(os_zz, sites)
H_flip = MPO(os_flip, sites)

energy, psi = dmrg2(psi0, [H_zz, H_flip], params)
energy, psi = dmrg2(psi0, CouplingModel(os, sites), params)
```

The how-to guide [Writing Hamiltonians](../howto/operators.md#Which-form-to-use) discusses
when each form is the best choice.

## Continuing a calculation: `StateEnvs` and `dmrg!`

`dmrg2` and `dmrg1` first build a [`StateEnvs`](@ref), which holds the state together with its
environments (see [Environments](../advanced/environments.md)), and then call
[`dmrg!`](@ref dmrg!(::StateEnvs{<:ProjEnv}, ::DMRGParams, ::Int)) on it. Used directly,
`dmrg!` can be called several times on the same `StateEnvs`, each time with other parameters.
Its last argument is the number of sites of each update, `2` or `1`.

A common pattern is two-site DMRG followed by a few single-site sweeps without noise, which
are cheap and often improve the convergence:

```julia
sysenv = StateEnvs(psi0, H)

params2 = DMRGParams(; maxdim = [32, 64, 128],
                     nsweeps = [4, 4, 4],
                     cutoff = 1e-12,
                     noise = [1e-4, 1e-6, 0.0],
                     noisedecay = 2.0,
                     disable_noise_after = [3, 3, -1])
swdata = dmrg!(sysenv, params2, 2)

params1 = DMRGParams(; maxdim = [128], nsweeps = [4], cutoff = 1e-12)
swdata = dmrg!(sysenv, params1, 1)

energy = swdata.energy[end]
psi = getpsi(sysenv)
```

`dmrg!` returns a [`SweepData`](@ref), the history of the sweeps. Its fields `energy`,
`maxchi`, `entropy` and `maxtruncerr` hold, for each sweep, the energy, the largest bond
dimension, the entanglement entropy of the middle bond and the largest truncation error.

[`getpsi`](@ref getpsi(::StateEnvs)) returns a copy of the state. Use it, and not `sysenv.psi`,
for measurements: measuring `sysenv.psi` would move its orthogonality center and leave the
environments of `sysenv` out of date. The copy is shallow: it shares the tensors with
`sysenv.psi`, so do not modify them in place. `measure` and `orthogonalize!` replace tensors
and are safe; `normalize!` of an `MPS` rescales the tensor at the orthogonality center in
place, so call it on a `deepcopy`.

For excited states, the states to project out are given to the `StateEnvs`:

```julia
sysenv1 = StateEnvs(psi0, H, [psi_gs]; weight = 10.0)
dmrg!(sysenv1, params2, 2)
```

## Global Subspace Expansion

DMRG can get stuck in a local minimum: a state that no local update improves, although it is
not the ground state. The Global Subspace Expansion (GSE) of M. Yang and S. R. White,
[Phys. Rev. B **102**, 094315 (2020)](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.102.094315)
can move it out of such a minimum. [`krylov_extend!`](@ref krylov_extend!(::StateEnvs{<:ProjEnv})) adds new basis
states to every bond of the MPS, taken from the Krylov vectors $H|\psi\rangle$,
$H^2|\psi\rangle$ and so on, without changing the state. These vectors involve the whole
Hamiltonian at once, so they contain directions that local updates cannot reach.

Run DMRG up to a small bond dimension, expand once, and continue DMRG with the bond dimension
you want:

```julia
sysenv = StateEnvs(psi0, H)

# DMRG up to a small bond dimension
dmrg!(sysenv, DMRGParams(; maxdim = [16, 32], nsweeps = [4, 4], cutoff = 1e-12), 2)

# Global Subspace Expansion: about 32 new states on each bond
krylov_extend!(sysenv; extension_applyH_maxdim = 64, extension_maxdim = 32)

# DMRG with the final bond dimension
dmrg!(sysenv, DMRGParams(; maxdim = [64, 128], nsweeps = [4, 4], cutoff = 1e-12), 2)
```

`extension_applyH_maxdim` is the largest bond dimension of the Krylov vectors (their number,
`extension_krylovdim`, is 3 by default), and `extension_maxdim` the largest number of states
added to each bond: those that carry the largest weight of the Krylov vectors outside the
present basis. `extension_cutoff` (default `1e-7`) is the largest weight that may be left out
at a bond; see [`krylov_extend!`](@ref krylov_extend!(::StateEnvs{<:ProjEnv})).

!!! warning "Set extension_maxdim"
    Without it, a bond can grow by up to about `extension_krylovdim * extension_applyH_maxdim`
    states, and the next sweeps can become far slower (see
    [Choosing the parameters](../howto/parameters.md#Global-Subspace-Expansion)).

## Changing the Hamiltonian

[`updateH!`](@ref updateH!(::StateEnvs{<:ProjEnv}, ::Any)) replaces the Hamiltonian of a
`StateEnvs` and recomputes its environments. The new Hamiltonian must have the same form as
the old one, e.g., an `MPO` for an `MPO`. To follow the ground state while a parameter of
the Hamiltonian changes, start each DMRG run from the ground state of the previous value;
this usually needs only a few sweeps:

```julia
# Hs: a vector of MPOs, one for each value of the parameter
params_follow = DMRGParams(; maxdim = [128], nsweeps = [4], cutoff = 1e-12)

sysenv = StateEnvs(psi0, Hs[1])
dmrg!(sysenv, params, 2)                # full DMRG for the first value
for H in Hs[2 : end]
    updateH!(sysenv, H)
    dmrg!(sysenv, params_follow, 2)     # a few sweeps from the previous ground state
    psi = getpsi(sysenv)
    # measure psi here
end
```

## Sweeps and local updates

`dmrg2`, `dmrg1` and `dmrg!` make all the sweeps and local updates by themselves. The
functions of this section are needed only to change what happens inside a sweep, for example
to vary the parameters in a way that `DMRGParams` cannot express.

`dmrg!` is a loop over
[`fullsweep!`](@ref fullsweep!(::StateEnvs{<:ProjEnv}, ::Any, ::Int, ::SweepData)), which runs
one sweep, from left to right and back. It takes the solver of the local problems, here
[`eig_solver`](@ref), which finds the lowest eigenvector. With `fullsweep!`, the parameters can
be changed from sweep to sweep in any way. Here the noise decreases as the inverse of the
sweep number and is switched off after five sweeps:

```julia
sysenv = StateEnvs(psi0, H)
swdata = SweepData()
for sweep = 1 : 10
    if sweep <= 5
        noiselevel = 1e-4 / sweep
    else
        noiselevel = 0.0
    end
    fullsweep!(sysenv, eig_solver, 2, swdata; maxdim = 128, cutoff = 1e-12,
               noise = noiselevel)
end
```

A sweep is in turn a loop over
[`update_position!`](@ref update_position!(::StateEnvs{<:ProjEnv}, ::Any, ::Int, ::Int, ::String)),
which updates the bond between sites `j` and `j + 1` (`nsite = 2`) or the site `j`
(`nsite = 1`). The last argument tells where the orthogonality center goes after the update.
With `"left"`, the updated tensor on the left is made left-orthogonal and the center moves to
the right, as in a sweep from left to right; with `"right"`, it moves to the left. Written
by hand, the sweep that `fullsweep!` runs is:

```julia
# from left to right
for j = 1 : N - 1
    update_position!(sysenv, eig_solver, j, 2, "left"; maxdim = 128, cutoff = 1e-12)
end

# from right to left
for j = N - 1 : -1 : 1
    update_position!(sysenv, eig_solver, j, 2, "right"; maxdim = 128, cutoff = 1e-12)
end
```

Most options of the eigensolver start with `solver_`, for example `solver_krylovdim`,
`solver_maxiter` and `solver_tol` (see [Solvers](../advanced/solvers.md)). They can be given
at every level, from `dmrg2` down to `update_position!`, and are passed to `eigsolve` of
[KrylovKit.jl](https://jutho.github.io/KrylovKit.jl/stable/).

**Next:** [Time evolution with TDVP](tdvp.md).
