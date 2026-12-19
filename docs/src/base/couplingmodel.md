# `CouplingModel`

A `CouplingModel` stores the terms of a Hamiltonian separately; the algorithms apply them one
by one. The terms that act on the same sites are merged and compressed together. It can be used
instead of an `MPO` in the MPS algorithms, and instead of an `LFTNO`/`BTTNO` in the tree
algorithms. The terms can be applied in parallel with `using_threaded_loop(true)`. See
[Hamiltonians and operators](../tutorials/hamiltonians.md) for when to use it.

```@docs
CouplingModel
CouplingModel(os::OpStrings{T1}, sites::Vector{Index{T2}}; merge::Bool = true,maxdim::Int = typemax(Int), mindim::Int = 1, cutoff::Float64 = Float64_threshold(),svd_alg::String = "divide_and_conquer", chunksize::Int = 12) where {T1 <: Number, T2}
CouplingModel(os::OpStrings{T1}, mpo::MPO; merge::Bool = true,maxdim::Int = typemax(Int), mindim::Int = 1, cutoff::Float64 = Float64_threshold(),svd_alg::String = "divide_and_conquer", chunksize::Int = 12) where {T1 <: Number}
CouplingModel(mpos::MPO...)
Base.length(model::CouplingModel)
Base.copy(model::CouplingModel)
Base.getindex(model::CouplingModel, n)
ITensorMPS.siteinds(model::CouplingModel)
```
