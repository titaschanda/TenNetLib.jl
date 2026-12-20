# Sweeps of loop-free networks

A sweep updates the nodes along a path, and then along the reversed path. The data of each
sweep is recorded in a [`SweepData`](@ref), as for an MPS. With `exp_solver` and a
`time_step`, a sweep is a one-site TDVP sweep (see
[TDVP for loop-free networks](tdvp.md)).

**On this page:** [`default_sweeppath`](@ref default_sweeppath), [`fullsweep!`](@ref fullsweep!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, solver, swdata::SweepData; kwargs...)), [`krylov_extend!`](@ref krylov_extend!(psi::AbstractLFTN, H; kwargs...)), [`applyH`](@ref applyH(H::CouplingModel, phi::AbstractLFTN; kwargs...)).

## Sweeps

```@docs
default_sweeppath
```

```@docs
fullsweep!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, solver, swdata::SweepData; kwargs...)
```

## Global Subspace Expansion

The Global Subspace Expansion of
[Phys. Rev. B **102**, 094315 (2020)](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.102.094315),
as for an MPS: the basis of every link is enlarged with the directions of the Krylov vectors
$H|\psi\rangle$, $H^2|\psi\rangle$ and so on, found by `applyH`. For a `CouplingModel`,
`applyH` first joins the terms into an operator network with the structure of the state, and
the environment keeps it for the next expansions. A user-defined environment can use the
expansion if it defines `applyH`.

There is no dynamic sweep for loop-free networks: call `krylov_extend!` yourself, between DMRG
stages or between TDVP sweeps.

```@docs
krylov_extend!(psi::AbstractLFTN, H; kwargs...)
krylov_extend!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}; kwargs...)
applyH(H::CouplingModel, phi::AbstractLFTN; kwargs...)
applyH(P::ProjLFTNO, phi::AbstractLFTN; kwargs...)
```
