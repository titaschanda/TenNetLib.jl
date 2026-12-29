# VUMPS

Ground states of infinite MPS by VUMPS (the variational uniform MPS algorithm), with the same
layers as the finite DMRG. `vumps` finds a ground state in one call, with the stages of a
`VUMPSParams`. `vumps!` runs these stages on a `UnitCellEnvs` and records the run in a
`VUMPSData`. Below it are one iteration over the cell, `vumps_iteration!`, the update of one
site, `vumps_update_site`, and the measure of convergence, `galerkin_error`. See the
[VUMPS tutorial](tutorial_vumps.md) and [how it works](advanced.md#One-iteration-of-VUMPS).

**On this page:** [`vumps`](@ref vumps(psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::VUMPSParams) where I <: Index), [`VUMPSParams`](@ref VUMPSParams), [`vumps!`](@ref vumps!(sysenv::UnitCellEnvs, params::VUMPSParams)), [`VUMPSData`](@ref VUMPSData), [`vumps_iteration!`](@ref vumps_iteration!(sysenv::UnitCellEnvs)), [`vumps_update_site`](@ref vumps_update_site(sysenv::UnitCellEnvs, pos::Int)), [`galerkin_error`](@ref galerkin_error(sysenv::UnitCellEnvs)).

## VUMPS in one call

```@docs
vumps(psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::VUMPSParams; kwargs...) where I <: Index
```

## The schedule

A figure of one stage is in [how it works](advanced.md#The-schedule-of-vumps!).

```@docs
VUMPSParams
```

## VUMPS on a `UnitCellEnvs`

```@docs
vumps!(sysenv::UnitCellEnvs, params::VUMPSParams; kwargs...)
VUMPSData
```

## Iterations

```@docs
vumps_iteration!(sysenv::UnitCellEnvs; kwargs...)
vumps_update_site(sysenv::UnitCellEnvs, pos::Int; kwargs...)
galerkin_error(sysenv::UnitCellEnvs)
```
