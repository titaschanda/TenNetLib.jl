# MPO from OpStrings

`MPO(os, sites)` builds an `MPO` of ITensorMPS from an `OpStrings`, in the same way as
`MPO(::OpSum, sites)` of ITensorMPS. The same construction on a loop-free graph builds an
[`LFTNO`](@ref) or a [`BTTNO`](@ref), and on an infinite chain a [`UnitCellMPO`](@ref); see
[Operators and their application](advanced.md#Operators-and-their-application).

**On this page:** [`MPO`](@ref ITensorMPS.MPO(os::OpStrings{T1}, sites::Vector{Index{T2}}) where {T1 <: Number, T2}).

```@docs
ITensorMPS.MPO(os::OpStrings{T1}, sites::Vector{Index{T2}}; cutoff::Float64 = Float64_threshold(), maxdim::Int = typemax(Int)) where {T1 <: Number, T2}
```
