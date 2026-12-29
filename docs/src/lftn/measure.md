# Measurements of loop-free networks

Expectation values and entanglement of a loop-free network. These functions move the
orthogonality center of the network they are given. During a calculation, measure the copy
of the network returned by `getpsi(sysenv)` or `getpsi(engine)`, not the network inside.

**On this page:** [`entanglement_entropy`](@ref entanglement_entropy(psi::AbstractLFTN, link::LFTNLink)), [`bond_spectrum`](@ref bond_spectrum(psi::AbstractLFTN, link::LFTNLink; by_charge::Bool = false)), [`measure`](@ref measure(::Type{T}, psi::AbstractLFTN, opstr::String; kwargs...) where T <: Union{ComplexF64, Float64}).

## Entanglement

Cutting a link splits the sites into two parts. A link is given by its two nodes,
`LFTNLink(node1, node2)`, which must be neighbors. The forms for several links return a `Dict`
keyed by the link, as the links of a tree have no natural order.

```@docs
entanglement_entropy(psi::AbstractLFTN, link::LFTNLink)
entanglement_entropy(psi::AbstractLFTN; links::Union{Nothing, Vector{LFTNLink}} = nothing)
bond_spectrum(psi::AbstractLFTN, link::LFTNLink; by_charge::Bool = false)
bond_spectrum(psi::AbstractLFTN; links::Union{Nothing, Vector{LFTNLink}} = nothing, by_charge::Bool = false)
```

## Expectation values

```@docs
measure(::Type{T}, psi::AbstractLFTN, opten::ITensor) where T <: Union{ComplexF64, Float64}
measure(::Type{T}, psi::AbstractLFTN, opstr::String, pos::Int) where T <: Union{ComplexF64, Float64}
measure(::Type{T}, psi::AbstractLFTN, opstr::String; kwargs...) where T <: Union{ComplexF64, Float64}
measure(::Type{T}, psi::AbstractLFTN, optens::Vector{ITensor}) where T <: Union{ComplexF64, Float64}
measure(::Type{T}, psi::AbstractLFTN, oppairs::Vector{Pair{String, Int}}; isfermions::Bool = true) where T <: Union{ComplexF64, Float64}
```
