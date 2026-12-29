# Measurements of MPS

Expectation values and entanglement of an MPS. These functions move the orthogonality center
of the state they are given. During a calculation, measure the copy of the state returned by
`getpsi(sysenv)` or `getpsi(engine)`, not the state inside.

**On this page:** [`entanglement_entropy`](@ref entanglement_entropy(::MPS, ::Int)), [`bond_spectrum`](@ref bond_spectrum(::MPS, ::Int)), [`measure`](@ref measure(::Type{T}, psi::MPS, opstr::String; kwargs...) where T <: Union{ComplexF64, Float64}).

## Entanglement

```@docs
entanglement_entropy(psi::MPS, bond::Int)
entanglement_entropy(psi::MPS; kwargs...)
bond_spectrum(psi::MPS, bond::Int; by_charge = false)
bond_spectrum(psi::MPS; bonds::Union{Nothing, Vector{Int}} = nothing, by_charge = false)
```

## Expectation values

```@docs
measure(::Type{T}, psi::MPS, opten::ITensor) where T <: Union{ComplexF64, Float64}
measure(::Type{T}, psi::MPS, opstr::String, pos::Int) where T <: Union{ComplexF64, Float64}
measure(::Type{T}, psi::MPS, opstr::String; kwargs...) where T <: Union{ComplexF64, Float64}
measure(::Type{T}, psi::MPS, optens::Vector{ITensor}) where T <: Union{ComplexF64, Float64}
measure(::Type{T}, psi::MPS, oppairs::Vector{Pair{String, Int}}; isfermions::Bool = true) where T <: Union{ComplexF64, Float64}
```
