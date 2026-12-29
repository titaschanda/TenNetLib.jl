# Sweeps of loop-free networks

A full sweep updates the nodes along a path, and then along the reversed path. `dmrg!` and
`tdvpsweep!` are built on the sweep below, which can also be called directly, for a schedule
of your own. The data of each sweep is recorded in a [`SweepData`](@ref), as for an MPS.
With `exp_solver` and a `time_step`, a sweep is a single-site TDVP sweep: see
[TDVP for loop-free networks](tdvp.md).

**On this page:** [`default_sweeppath`](@ref default_sweeppath), [`fullsweep!`](@ref fullsweep!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, solver, swdata::SweepData; kwargs...)), [`krylov_extend!`](@ref krylov_extend!(psi::AbstractLFTN, H; kwargs...)), [`applyH`](@ref applyH(H::CouplingModel, phi::AbstractLFTN; kwargs...)).

## Sweeps

```@docs
default_sweeppath
```

```@docs
fullsweep!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, solver, swdata::SweepData; kwargs...)
```

## Global Subspace Expansion

As for an MPS, the Global Subspace Expansion of M. Yang and S. R. White,
[Phys. Rev. B **102**, 094315 (2020)](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.102.094315)
enlarges the basis of every link with the directions of the Krylov vectors $H|\psi\rangle$,
$H^2|\psi\rangle$ and so on, which `applyH` computes. A user-defined environment can use the
expansion if it defines `applyH`. No sweep calls `krylov_extend!` by itself: call it between
DMRG stages or between TDVP steps.

```@docs
krylov_extend!(psi::AbstractLFTN, H; kwargs...)
krylov_extend!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}; kwargs...)
applyH(H::CouplingModel, phi::AbstractLFTN; kwargs...)
applyH(P::ProjLFTNO, phi::AbstractLFTN; kwargs...)
```
