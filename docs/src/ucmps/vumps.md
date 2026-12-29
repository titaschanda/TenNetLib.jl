# VUMPS

The variational uniform MPS algorithm, in layers as the finite code: the update of one site,
one iteration over the cell, the driver `vumps!` with its schedule `VUMPSParams`, and `vumps`
in one call. See the [VUMPS tutorial](tutorial_vumps.md) and
[how it works](advanced.md#One-iteration-of-VUMPS).

**On this page:** [`vumps_update_site`](@ref vumps_update_site(sysenv::UnitCellEnvs, pos::Int)), [`galerkin_error`](@ref galerkin_error(sysenv::UnitCellEnvs)), [`vumps_iteration!`](@ref vumps_iteration!(sysenv::UnitCellEnvs)), [`VUMPSParams`](@ref VUMPSParams), [`VUMPSData`](@ref VUMPSData), [`vumps!`](@ref vumps!(sysenv::UnitCellEnvs, params::VUMPSParams)), [`vumps`](@ref vumps(psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::VUMPSParams) where I <: Index).

## Iterations

```@docs
vumps_update_site(sysenv::UnitCellEnvs, pos::Int; kwargs...)
galerkin_error(sysenv::UnitCellEnvs)
vumps_iteration!(sysenv::UnitCellEnvs; kwargs...)
```

## The schedule and the driver

![One stage of vumps!](../assets/figures/ucmps_schedule.svg)
*One stage of `vumps!`. The run ends after the last stage, or earlier when the truncation
removed states, the round after it converged, and every bond is cut.*

```@docs
VUMPSParams
VUMPSData
vumps!(sysenv::UnitCellEnvs, params::VUMPSParams; kwargs...)
vumps(psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::VUMPSParams; kwargs...) where I <: Index
```
