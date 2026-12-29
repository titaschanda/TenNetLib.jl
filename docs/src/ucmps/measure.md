# Measurements of infinite MPS

A finite window of an infinite MPS, measured with the functions of the finite code, and what is
read directly from the state: one-site expectation values, the entanglement, the transfer
matrix and the correlation lengths, overlaps per cell, the values of an infinite MPO, and
larger cells. See [measuring through a window](howto.md#Measuring-through-a-window).

**On this page:** [`make_finite_mps`](@ref make_finite_mps(psi::UnitCellMPS, N::Int)), [`measure`](@ref measure(psi::UnitCellMPS, opstr::String, pos::Int)), [`entanglement_entropy`](@ref entanglement_entropy(psi::UnitCellMPS, bond::Int)), [`bond_spectrum`](@ref bond_spectrum(psi::UnitCellMPS, bond::Int)), [`transfer_matrix`](@ref transfer_matrix(psi::UnitCellMPS, phi::UnitCellMPS)), [`correlation_length`](@ref correlation_length(psi::UnitCellMPS)), [`correlation_lengths`](@ref correlation_lengths(psi::UnitCellMPS)), [`inner`](@ref ITensors.inner(psi::UnitCellMPS, phi::UnitCellMPS)), [`enlarge_cell`](@ref enlarge_cell(psi::UnitCellMPS, k::Int)).

## Finite windows

![The window of make_finite_mps](../assets/figures/ucmps_window.svg)
*The window of `make_finite_mps(psi, 4; ortho_center = 3)`: an MPS of six sites whose end
sites carry the links to the rest of the chain. Site $j$ of the chain is site $j + 1$ of the
window.*

```@docs
make_finite_mps(psi::UnitCellMPS, N::Int; ortho_center::Int = N)
```

## Values read from the state

```@docs
measure(psi::UnitCellMPS, opstr::String, pos::Int)
entanglement_entropy(psi::UnitCellMPS, bond::Int)
entanglement_entropy(psi::UnitCellMPS; bonds::Union{Nothing, Vector{Int}} = nothing)
bond_spectrum(psi::UnitCellMPS, bond::Int; by_charge::Bool = false)
bond_spectrum(psi::UnitCellMPS; bonds::Union{Nothing, Vector{Int}} = nothing, by_charge::Bool = false)
```

## Transfer matrix and correlation lengths

```@docs
transfer_matrix(psi::UnitCellMPS, phi::UnitCellMPS; sector::QN = QN())
correlation_length(psi::UnitCellMPS; sector::QN = QN())
correlation_lengths(psi::UnitCellMPS; sector::QN = QN(), n::Int)
```

## Overlaps and values of an MPO

```@docs
ITensors.inner(psi::UnitCellMPS, phi::UnitCellMPS)
ITensors.inner(psi::UnitCellMPS, H::UnitCellMPO, phi::UnitCellMPS)
```

## Larger cells

```@docs
enlarge_cell(psi::UnitCellMPS, k::Int)
```
