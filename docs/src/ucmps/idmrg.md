# iDMRG

Ground states of infinite MPS by infinite DMRG (iDMRG), with the layers and the options of
the finite DMRG. `idmrg2` and `idmrg1` find a ground state in one call. `idmrg!` runs the
stages of a [`DMRGParams`](@ref) on a `UnitCellEnvs`. Below it are the sweep, `fullsweep!`,
and the local update, `update_position!`. See the [iDMRG tutorial](tutorial_idmrg.md) and
[how it works](advanced.md#The-sweeps-of-iDMRG).

**On this page:** [`idmrg2`](@ref idmrg2(psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::DMRGParams) where I <: Index), [`idmrg1`](@ref idmrg1(psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::DMRGParams) where I <: Index), [`idmrg!`](@ref idmrg!(sysenv::UnitCellEnvs, params::DMRGParams, nsite::Int)), [`fullsweep!`](@ref fullsweep!(sysenv::UnitCellEnvs, solver, nsite::Int, swdata::SweepData)), [`update_position!`](@ref update_position!(sysenv::UnitCellEnvs, solver, pos::Int, nsite::Int, ortho::String)).

## Two-site and single-site iDMRG

```@docs
idmrg2(psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::DMRGParams; kwargs...) where I <: Index
idmrg1(psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::DMRGParams; kwargs...) where I <: Index
```

## iDMRG on a `UnitCellEnvs`

```@docs
idmrg!(sysenv::UnitCellEnvs, params::DMRGParams, nsite::Int; kwargs...)
```

## Sweeps and updates

```@docs
fullsweep!(sysenv::UnitCellEnvs, solver, nsite::Int, swdata::SweepData; kwargs...)
update_position!(sysenv::UnitCellEnvs, solver, pos::Int, nsite::Int, ortho::String; kwargs...)
```
