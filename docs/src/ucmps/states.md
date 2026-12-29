# States of infinite MPS

The site indices of one cell, the infinite MPS `UnitCellMPS` in the mixed canonical form, its
gauge fixing and its truncation. See the [overview](overview.md) and
[how it works](advanced.md#The-state).

**On this page:** [`unitcell_siteinds`](@ref unitcell_siteinds(sites::Vector{I}, charge::QN = QN()) where I <: Index), [`CellVector`](@ref CellVector), [`UnitCellMPS`](@ref UnitCellMPS), [`random_unitcell_mps`](@ref random_unitcell_mps(::Type{ElT}, sites::Vector{I}, states::Vector) where {ElT <: Number, I <: Index}), [`gauge_residual`](@ref gauge_residual(psi::UnitCellMPS)), [`mixed_gauge!`](@ref mixed_gauge!(psi::UnitCellMPS)), [`truncate!`](@ref ITensorMPS.truncate!(psi::UnitCellMPS)), [`linkdims`](@ref ITensorMPS.linkdims(psi::UnitCellMPS)), [`maxlinkdim`](@ref ITensorMPS.maxlinkdim(psi::UnitCellMPS)), [`siteinds`](@ref ITensorMPS.siteinds(psi::UnitCellMPS)).

## Site indices of one cell

```@docs
unitcell_siteinds(sites::Vector{I}, charge::QN = QN()) where I <: Index
unitcell_siteinds(sites::Vector{I}, states::Vector) where I <: Index
```

## The state

```@docs
CellVector
UnitCellMPS
UnitCellMPS(sites::Vector{I}, states::Vector) where I <: Index
UnitCellMPS(A::Vector{ITensor}, sites::Vector{I}; kwargs...) where I <: Index
random_unitcell_mps(::Type{ElT}, sites::Vector{I}, states::Vector; linkdims::Int = 1) where {ElT <: Number, I <: Index}
ITensorMPS.linkdims(psi::UnitCellMPS)
ITensorMPS.maxlinkdim(psi::UnitCellMPS)
ITensorMPS.siteinds(psi::UnitCellMPS)
```

## Gauge and truncation

```@docs
gauge_residual(psi::UnitCellMPS)
mixed_gauge!(psi::UnitCellMPS; kwargs...)
ITensorMPS.truncate!(psi::UnitCellMPS; kwargs...)
```
