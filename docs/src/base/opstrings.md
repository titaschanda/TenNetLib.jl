# `OpStrings`

`OpStrings` is TenNetLib.jl's alternative to `OpSum` of ITensors.jl to write Hamiltonians and
other operators. They are turned into an `MPO`, a `CouplingModel`, or an `LFTNO`/`BTTNO`. See
[Hamiltonians and operators](../tutorials/hamiltonians.md) for examples.

## `OpString`

`OpStrings` is basically a vector of `OpString` objects (notice the difference in 's' at the end)

```@docs
OpString
TenNetLib.coefficient(opstr::OpString)
operators(opstr::OpString)
minsite(opstr::OpString)
maxsite(opstr::OpString)
removeIds(opstr::OpString{T}) where {T <: Number}
bosonize(opstr::OpString{T1}, sites::Vector{Index{T2}}) where {T1 <: Number, T2}
```

## `OpStrings`

```@docs
OpStrings{T}
ITensorMPS.add!(os::OpStrings{T}, coeff::Number, ops::Vector{Pair{String, Int}}) where T <: Number
removeIdsZeros(os::OpStrings{T}) where {T <: Number}
bosonize(os::OpStrings{T1}, sites::Vector{Index{T2}}) where {T1 <: Number, T2}
mergeterms(os::OpStrings{T}) where T <: Number
```

## `MPO` from `OpStrings`

See [`MPO` from `OpStrings`](../mps/mpo.md) and [How operators are built](../concepts/operators.md).
