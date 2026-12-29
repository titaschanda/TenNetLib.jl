# CouplingModel

A `CouplingModel` keeps the terms of a Hamiltonian apart, and the algorithms apply them one at
a time. Terms that act on the same sites are merged first (unless `merge = false`). A
`CouplingModel` can replace an `MPO` in the MPS algorithms, and an `LFTNO` or a `BTTNO` in the
algorithms for loop-free tensor networks. Its terms can be applied in parallel over threads (see
[`using_threaded_loop`](@ref)). See [Writing Hamiltonians](../start/hamiltonians.md).

**On this page:** [`CouplingModel`](@ref CouplingModel), [`siteinds`](@ref ITensorMPS.siteinds(model::CouplingModel)).

## Construction

```@docs
CouplingModel
CouplingModel(os::OpStrings{T1}, sites::Vector{Index{T2}}; merge::Bool = true,maxdim::Int = typemax(Int), mindim::Int = 1, cutoff::Float64 = Float64_threshold(),svd_alg::String = "divide_and_conquer", chunksize::Int = 12) where {T1 <: Number, T2}
CouplingModel(os::OpStrings{T1}, mpo::MPO; merge::Bool = true,maxdim::Int = typemax(Int), mindim::Int = 1, cutoff::Float64 = Float64_threshold(),svd_alg::String = "divide_and_conquer", chunksize::Int = 12) where {T1 <: Number}
CouplingModel(mpos::MPO...)
```

## Functions

```@docs
Base.length(model::CouplingModel)
Base.copy(model::CouplingModel)
Base.getindex(model::CouplingModel, n)
ITensorMPS.siteinds(model::CouplingModel)
```
