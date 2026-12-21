# Layers of abstraction

TenNetLib.jl is organized in layers. Each layer is public and is built from the layers below
it. A calculation can therefore be run with a single function call, or written step by
step, with any of the steps replaced by your own code. Options are named arguments, and are
passed down from the highest layer to the lowest; see the
[conventions](../getting_started.md#Conventions).

![Layers of abstraction](../assets/figures/layers.svg)
*The layers of TenNetLib.jl; each layer is built from the layers below.*

## One calculation at several levels

The ground state of the [Getting started](../getting_started.md) example, with `sites`, `os`,
`psi0` and `params` as defined there, at the highest level:

```julia
H = MPO(os, sites)
energy, psi = dmrg2(psi0, H, params)
```

One level down, a [`StateEnvs`](@ref) holds the state together with its environments, and
[`dmrg!`](@ref dmrg!(::StateEnvs{<:ProjEnv}, ::DMRGParams, ::Int)) sweeps over it in place. The
calculation can then be continued with other parameters, here with single-site sweeps at the
final bond dimension:

```julia
sysenv = StateEnvs(psi0, H)
dmrg!(sysenv, params, 2)        # two-site sweeps

params1 = DMRGParams(; maxdim = [128], nsweeps = [4], cutoff = 1e-12)
dmrg!(sysenv, params1, 1)       # then single-site sweeps
psi = getpsi(sysenv)
```

Below `dmrg!`, single sweeps
([`fullsweep!`](@ref fullsweep!(::StateEnvs{<:ProjEnv}, ::Any, ::Int, ::SweepData))) and single
local updates
([`update_position!`](@ref update_position!(::StateEnvs{<:ProjEnv}, ::Any, ::Int, ::Int, ::String)))
can be called directly, as shown [below](#Writing-sweeps-and-local-updates-by-hand). The
high-level functions do all of this by themselves; the lower levels are needed only to change
what happens inside a calculation.

## The layers

From the top down, the layers are the following.

### High-level functions

[`dmrg2`](@ref dmrg2(::MPS, ::MPO, ::DMRGParams)) and `dmrg1` take an initial state, a
Hamiltonian and a [`DMRGParams`](@ref), and return the energy and the final state. For time
evolution, a [`TDVPEngine`](@ref) holds the state, its environments, the time evolved and the
sweep data.

### Drivers

[`dmrg!`](@ref dmrg!(::StateEnvs{<:ProjEnv}, ::DMRGParams, ::Int)) runs the stages of a
`DMRGParams` on a `StateEnvs`: for each stage the number of sweeps, the bond dimension, the
cutoff and the noise, and the criteria for ending a stage early. [`tdvpsweep!`](@ref tdvpsweep!(::TDVPEngine{<:ProjEnv}, ::Union{Float64, ComplexF64})) advances
a `TDVPEngine` by one time step, with one TDVP sweep.

### Sweeps

[`fullsweep!`](@ref fullsweep!(::StateEnvs{<:ProjEnv}, ::Any, ::Int, ::SweepData)) calls
`update_position!` on every bond, site or node, first in one direction and then back. It
records the data of each sweep in a [`SweepData`](@ref): for an MPS, the energy, the largest
bond dimension, the entanglement entropy of the middle bond and the largest truncation error;
for a loop-free network, the same without the entropy. [`dynamic_fullsweep!`](@ref) chooses
between single-site and two-site updates at each bond.
[`krylov_extend!`](@ref krylov_extend!(::StateEnvs{<:ProjEnv})), the Global Subspace
Expansion, also acts on the whole state, and belongs to this level.

### Local updates

[`update_position!`](@ref update_position!(::StateEnvs{<:ProjEnv}, ::Any, ::Int, ::Int, ::String))
updates the state at one place with a solver: [`eig_solver`](@ref) for DMRG and
[`exp_solver`](@ref) for TDVP. Any function with the same signature can be used as a solver;
see [Solvers](solvers.md). For a loop-free network, [`subspace_expand!`](@ref) enlarges one
link at this level.

### State and environments

A [`StateEnvs`](@ref) holds the state together with its environments, the contracted parts of
$\langle\psi|H|\psi\rangle$ around the place of the update (see
[Environments](environments.md)). It is built from the state and the Hamiltonian: an `MPO`, a
vector of MPOs, a `CouplingModel`, a `BTTNO`, an `LFTNO`, or a user-defined environment. The
states to project out for excited states are added at this level.

## Writing sweeps and local updates by hand

The examples of this section use the chain of the [DMRG tutorial](../tutorials/dmrg.md): `N`,
`H` and `psi0`, and a time step `dt`.

### One sweep at a time

`dmrg!` is a loop over
[`fullsweep!`](@ref fullsweep!(::StateEnvs{<:ProjEnv}, ::Any, ::Int, ::SweepData)), which runs
one sweep, from left to right and back. It takes the solver of the local problems:
[`eig_solver`](@ref), which finds the lowest eigenvector, for DMRG. With `fullsweep!`, the
parameters can change from sweep to sweep in any way that `DMRGParams` cannot express. Here the
noise decreases as the inverse of the sweep number and is switched off after five sweeps:

```julia
sysenv = StateEnvs(psi0, H)
swdata = SweepData()
for sweep = 1 : 10
    noiselevel = sweep <= 5 ? 1e-4 / sweep : 0.0
    fullsweep!(sysenv, eig_solver, 2, swdata; maxdim = 128, cutoff = 1e-12,
               noise = noiselevel)
end
```

### One local update at a time

A sweep is in turn a loop over
[`update_position!`](@ref update_position!(::StateEnvs{<:ProjEnv}, ::Any, ::Int, ::Int, ::String)),
which updates the bond between sites `j` and `j + 1` (`nsite = 2`) or the site `j`
(`nsite = 1`). The last argument says where the orthogonality center goes after the update:
with `"left"`, the updated tensor on the left becomes left-orthogonal and the center moves to
the right, as in a sweep from left to right; with `"right"`, it moves to the left. Here the
sweeps are written out, with a bond dimension that grows from sweep to sweep:

```julia
sysenv = StateEnvs(psi0, H)
for sweep = 1 : 10
    chi = min(16 * sweep, 128)

    # from left to right
    for j = 1 : N - 1
        update_position!(sysenv, eig_solver, j, 2, "left"; maxdim = chi, cutoff = 1e-12)
    end

    # from right to left
    for j = N - 1 : -1 : 1
        update_position!(sysenv, eig_solver, j, 2, "right"; maxdim = chi, cutoff = 1e-12)
    end
end
```

The positions can be updated in any order: if the orthogonality center is somewhere else,
`update_position!` moves it there first.

### Time evolution by hand

`tdvpsweep!` calls `fullsweep!`, or [`dynamic_fullsweep!`](@ref), with the solver
[`exp_solver`](@ref) and half of the time step in each direction. When a `time_step` is given,
these sweeps also perform the backward steps of TDVP (`reverse_step = true` by default): after
each forward update, the tensor that is passed on to the next site is evolved backward in time
by the same step, as the projector-splitting integrator of TDVP requires. Noise cannot be used
together with these backward steps. Written by hand, the evolution of the
[TDVP tutorial](../tutorials/tdvp.md) reads:

```julia
sysenv = StateEnvs(psi0, H)
swdata = SweepData()
for step = 1 : 100
    # each half sweep evolves by time_step: half of the full step
    fullsweep!(sysenv, exp_solver, 2, swdata; time_step = -0.5im * dt, maxdim = 128,
               cutoff = 1e-12)
end
psi = getpsi(sysenv)
```

A `TDVPEngine` can also be made from an existing `StateEnvs`, for example one with a
user-defined environment (see [Environments](environments.md)), to continue the calculation:

```julia
engine = TDVPEngine(sysenv)
```

### Options of the solvers

Most options of the solvers start with `solver_`, for example `solver_krylovdim`,
`solver_maxiter` and `solver_tol`. They can be given at every level, from `dmrg2` and
`tdvpsweep!` down to `update_position!`, and are passed to `eigsolve` and `exponentiate` of
[KrylovKit.jl](https://jutho.github.io/KrylovKit.jl/stable/); see [Solvers](solvers.md).
