# Dealing with Fermions

In `OpStrings` and in `measure`, fermionic operators get their Jordan-Wigner strings
automatically, by the function below. See [Fermions](../tutorials/fermions.md) for examples.

```@docs
bosonize(oppair::Vector{Pair{String, Int}},sites::Vector{Index{T}}) where T
```
