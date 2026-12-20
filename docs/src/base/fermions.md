# Jordan-Wigner strings

`OpStrings` and `measure` add the Jordan-Wigner strings of fermionic operators automatically,
with the function below. See the [tutorial](../tutorials/fermions.md).

```@docs
bosonize(oppair::Vector{Pair{String, Int}},sites::Vector{Index{T}}) where T
```
