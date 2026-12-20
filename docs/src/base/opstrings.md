# OpStrings

An `OpStrings` is a sum of terms. Each term is an [`OpString`](@ref), a coefficient times a
product of operators on sites. `OpStrings` plays the role of `OpSum` of ITensorMPS, and is
converted to an `MPO`, a `CouplingModel`, an `LFTNO` or a `BTTNO`. Terms are added with
`os += ...`; see [Writing Hamiltonians](../howto/operators.md).

Some functions below, such as `coefficient`, extend functions of ITensors; their headers show
the module in which the function is defined.

**On this page:** [`OpStrings`](@ref OpStrings{T}), [`add!`](@ref ITensorMPS.add!(os::OpStrings{T}, coeff::Number, ops::Vector{Pair{String, Int}}) where T <: Number), [`removeIdsZeros`](@ref removeIdsZeros(os::OpStrings{T}) where {T <: Number}), [`bosonize`](@ref bosonize(os::OpStrings{T1}, sites::Vector{Index{T2}}) where {T1 <: Number, T2}), [`mergeterms`](@ref mergeterms(os::OpStrings{T}) where T <: Number), [`OpString`](@ref OpString), [`coefficient`](@ref TenNetLib.coefficient(opstr::OpString)), [`operators`](@ref operators(opstr::OpString)), [`minsite`](@ref minsite(opstr::OpString)), [`maxsite`](@ref maxsite(opstr::OpString)), [`removeIds`](@ref removeIds(opstr::OpString{T}) where {T <: Number}).

## `OpStrings`

```@docs
OpStrings{T}
ITensorMPS.add!(os::OpStrings{T}, coeff::Number, ops::Vector{Pair{String, Int}}) where T <: Number
removeIdsZeros(os::OpStrings{T}) where {T <: Number}
bosonize(os::OpStrings{T1}, sites::Vector{Index{T2}}) where {T1 <: Number, T2}
mergeterms(os::OpStrings{T}) where T <: Number
```

## `OpString`

```@docs
OpString
TenNetLib.coefficient(opstr::OpString)
operators(opstr::OpString)
minsite(opstr::OpString)
maxsite(opstr::OpString)
removeIds(opstr::OpString{T}) where {T <: Number}
Base.isless(opstr1::OpString{T1}, opstr2::OpString{T2}) where {T1 <: Number, T2 <: Number}
bosonize(opstr::OpString{T1}, sites::Vector{Index{T2}}) where {T1 <: Number, T2}
```
