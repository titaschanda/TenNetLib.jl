# Measurements of loop-free networks

Expectation values of a loop-free tensor network. These functions move the orthogonality
center of the network they are given.

```@docs
measure(::Type{T}, psi::AbstractLFTN, opten::ITensor) where T <: Union{ComplexF64, Float64}
measure(::Type{T}, psi::AbstractLFTN, opstr::String, pos::Int) where T <: Union{ComplexF64, Float64}
measure(::Type{T}, psi::AbstractLFTN, opstr::String; kwargs...) where T <: Union{ComplexF64, Float64}
measure(::Type{T}, psi::AbstractLFTN, optens::Vector{ITensor}) where T <: Union{ComplexF64, Float64}
measure(::Type{T}, psi::AbstractLFTN, oppairs::Vector{Pair{String, Int}}; isfermions::Bool = true) where T <: Union{ComplexF64, Float64}
```
