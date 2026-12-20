# Layers of abstraction

TenNetLib.jl is organized in layers. Each layer is public and is built from the layers below
it. A calculation can therefore be run with a single function call, or written step by
step, with any of the steps replaced by your own code.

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
can be called directly, as shown at the end of the [DMRG tutorial](../tutorials/dmrg.md). The
high-level functions do all of this by themselves; the lower levels are needed only to change
what happens inside a calculation.

From the top down, the layers are the following.

## High-level functions

[`dmrg2`](@ref dmrg2(::MPS, ::MPO, ::DMRGParams)) and `dmrg1` take an initial state, a
Hamiltonian and a [`DMRGParams`](@ref), and return the energy and the final state. For time
evolution, a [`TDVPEngine`](@ref) holds the state, its environments, the time evolved and the
sweep data.

## Drivers

[`dmrg!`](@ref dmrg!(::StateEnvs{<:ProjEnv}, ::DMRGParams, ::Int)) runs the stages of a
`DMRGParams` on a `StateEnvs`: for each stage the number of sweeps, the bond dimension, the
cutoff and the noise, and the criteria for ending a stage early. [`tdvpsweep!`](@ref tdvpsweep!(::TDVPEngine{<:ProjEnv}, ::Union{Float64, ComplexF64})) advances
a `TDVPEngine` by one time step, with one TDVP sweep.

## Sweeps

[`fullsweep!`](@ref fullsweep!(::StateEnvs{<:ProjEnv}, ::Any, ::Int, ::SweepData)) calls
`update_position!` on every bond, site or node, first in one direction and then back. It
records the data of each sweep in a [`SweepData`](@ref): for an MPS the energy, the largest
bond dimension, the entanglement entropy of the middle bond and the largest truncation error,
for a loop-free network the energy, the largest bond dimension and the largest truncation
error. [`dynamic_fullsweep!`](@ref) chooses between single-site and two-site updates at each
bond. [`krylov_extend!`](@ref krylov_extend!(::StateEnvs{<:ProjEnv})), the Global Subspace
Expansion, also acts on the whole state, and belongs to this level.

## Local updates

[`update_position!`](@ref update_position!(::StateEnvs{<:ProjEnv}, ::Any, ::Int, ::Int, ::String))
updates the state at one place with a solver: [`eig_solver`](@ref) for DMRG and
[`exp_solver`](@ref) for TDVP. Any function with the same signature can be used as a solver;
see [Solvers](solvers.md). For a loop-free network, [`subspace_expand!`](@ref) enlarges one
link at this level.

## State and environments

A [`StateEnvs`](@ref) holds the state together with its environments, the contracted parts of
$\langle\psi|H|\psi\rangle$ around the place of the update (see
[Environments](environments.md)). It is built from the state and the Hamiltonian: an `MPO`, a
vector of MPOs, a `CouplingModel`, a `BTTNO`, an `LFTNO`, or a user-defined environment. The
states to project out for excited states are added at this level.

## Options

Options are keyword arguments, and are passed down from the highest layer to the lowest; see
the [conventions](../getting_started.md#Conventions).
