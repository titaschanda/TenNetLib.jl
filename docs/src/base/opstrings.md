# OpStrings

An `OpStrings` is a sum of terms. Each term is an [`OpString`](@ref), a coefficient times a
product of operators on sites. `OpStrings` plays the role of `OpSum` of ITensorMPS, and is
converted to an `MPO`, a `CouplingModel`, an `LFTNO` or a `BTTNO`. Terms are added with
`os += ...` (see [Writing Hamiltonians](../start/hamiltonians.md)).

Some functions below, such as `coefficient` and `add!`, extend functions of ITensors or
ITensorMPS. Their headers show the module in which the function is defined.

**On this page:** [`OpStrings`](@ref OpStrings{T}), [`add!`](@ref ITensorMPS.add!(os::OpStrings{T}, coeff::Number, ops::Vector{Pair{String, Int}}) where T <: Number), [`removeIdsZeros`](@ref removeIdsZeros(os::OpStrings{T}) where {T <: Number}), [`mergeterms`](@ref mergeterms(os::OpStrings{T}) where T <: Number), [`OpString`](@ref OpString), [`coefficient`](@ref TenNetLib.coefficient(opstr::OpString)), [`operators`](@ref operators(opstr::OpString)), [`minsite`](@ref minsite(opstr::OpString)), [`maxsite`](@ref maxsite(opstr::OpString)), [`removeIds`](@ref removeIds(opstr::OpString{T}) where {T <: Number}), [`bosonize` of operator pairs](@ref bosonize(oppair::Vector{Pair{String, Int}},sites::Vector{Index{T}}) where T), [`bosonize` of an `OpStrings`](@ref bosonize(os::OpStrings{T1}, sites::Vector{Index{T2}}) where {T1 <: Number, T2}), [`bosonize` of an `OpString`](@ref bosonize(opstr::OpString{T1}, sites::Vector{Index{T2}}) where {T1 <: Number, T2}).

## `OpStrings`

```@docs
OpStrings{T}
ITensorMPS.add!(os::OpStrings{T}, coeff::Number, ops::Vector{Pair{String, Int}}) where T <: Number
removeIdsZeros(os::OpStrings{T}) where {T <: Number}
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
```

## Fermions

The conversion of an `OpStrings` (to an `MPO`, a `CouplingModel`, an `LFTNO` or a `BTTNO`) and
`measure` with operator pairs add the Jordan-Wigner strings of fermionic operators
automatically, with the functions below. See
[fermionic operators](../mps/advanced.md#Fermionic-operators) and the
[tutorial on the Hubbard chain](../mps/tutorial_fermions.md).

```@docs
bosonize(oppair::Vector{Pair{String, Int}},sites::Vector{Index{T}}) where T
bosonize(os::OpStrings{T1}, sites::Vector{Index{T2}}) where {T1 <: Number, T2}
bosonize(opstr::OpString{T1}, sites::Vector{Index{T2}}) where {T1 <: Number, T2}
```
