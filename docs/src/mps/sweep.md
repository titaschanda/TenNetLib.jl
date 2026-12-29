# Sweeps of MPS

A full sweep goes through the MPS from left to right and back, updating each site or bond.
`dmrg!` and `tdvpsweep!` are built on the sweeps below, which can also be called directly,
for a schedule of your own. The data of each sweep is recorded in a `SweepData`.

**On this page:** [`SweepData`](@ref SweepData), [`fullsweep!`](@ref fullsweep!(sysenv::StateEnvs{<:ProjEnv}, solver, nsite::Int, swdata::SweepData; kwargs...)), [`dynamic_fullsweep!`](@ref dynamic_fullsweep!(sysenv::StateEnvs{<:ProjEnv}, solver, swdata::SweepData; kwargs...)), [`krylov_extend!`](@ref krylov_extend!(psi::MPS, H; kwargs...)), [`applyH`](@ref applyH(H::CouplingModel, phi::MPS; kwargs...)).

## Sweep data

```@docs
SweepData
Base.copy(swdata::SweepData)
```

## Sweeps

```@docs
fullsweep!(sysenv::StateEnvs{<:ProjEnv}, solver, nsite::Int, swdata::SweepData; kwargs...)
```

```@docs
dynamic_fullsweep!(sysenv::StateEnvs{<:ProjEnv}, solver, swdata::SweepData; kwargs...)
```

## Global Subspace Expansion

The Global Subspace Expansion of M. Yang and S. R. White,
[Phys. Rev. B **102**, 094315 (2020)](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.102.094315)
enlarges the bonds with the directions of the Krylov vectors $H|\psi\rangle$,
$H^2|\psi\rangle$ and so on, found by `applyH`. For a `CouplingModel` and a vector of MPOs,
`applyH` works directly with the terms, with `extension_applyH_oversample` extra random
states per symmetry sector. A user-defined environment can use the expansion if it defines
`applyH`.

```@docs
krylov_extend!(psi::MPS, H; kwargs...)
krylov_extend!(sysenv::StateEnvs{<:ProjEnv}; kwargs...)
applyH(H::CouplingModel, phi::MPS; kwargs...)
applyH(P::ProjMPO, phi::MPS; kwargs...)
```
