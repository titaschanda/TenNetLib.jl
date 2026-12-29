# iDMRG

Infinite DMRG on a unit cell, with the layers and the options of the finite DMRG: the local
update, the sweep, the driver `idmrg!` with a [`DMRGParams`](@ref), and `idmrg1`, `idmrg2` in
one call. See the [iDMRG tutorial](tutorial_idmrg.md) and
[how it works](advanced.md#The-sweeps-of-iDMRG).

**On this page:** [`update_position!`](@ref update_position!(sysenv::UnitCellEnvs, solver, pos::Int, nsite::Int, ortho::String)), [`fullsweep!`](@ref fullsweep!(sysenv::UnitCellEnvs, solver, nsite::Int, swdata::SweepData)), [`idmrg!`](@ref idmrg!(sysenv::UnitCellEnvs, params::DMRGParams, nsite::Int)), [`idmrg1`](@ref idmrg1(psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::DMRGParams) where I <: Index), [`idmrg2`](@ref idmrg2(psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::DMRGParams) where I <: Index).

## Updates and sweeps

```@docs
update_position!(sysenv::UnitCellEnvs, solver, pos::Int, nsite::Int, ortho::String; kwargs...)
fullsweep!(sysenv::UnitCellEnvs, solver, nsite::Int, swdata::SweepData; kwargs...)
```

## The driver and the high-level functions

```@docs
idmrg!(sysenv::UnitCellEnvs, params::DMRGParams, nsite::Int; kwargs...)
idmrg1(psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::DMRGParams; kwargs...) where I <: Index
idmrg2(psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::DMRGParams; kwargs...) where I <: Index
```
