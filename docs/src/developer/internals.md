# Developer notes

This page lists types and functions that are used inside the library. They are public, so
that new environments, operators and networks can be built from them, but they are not needed
to run the algorithms.

**On this page:** [`ProjMPOSum2`](@ref ProjMPOSum2), [`ProjMPS2`](@ref ProjMPS2), [`Vector2`](@ref Vector2), [`IDType`](@ref IDType), [`IDTensors`](@ref IDTensors), [`gen_rand_id`](@ref gen_rand_id), [`combineinds`](@ref combineinds(inds::Vector{Index{Int}}; maxdim::Union{Nothing, Int} = nothing, kwargs...)), [`indexintersection`](@ref indexintersection(inds1::Vector{Index{Int}}, inds2::Vector{Index{Int}}; maxdim::Union{Nothing, Int} = nothing, kwargs...)).

## Environments used by `StateEnvs`

`StateEnvs` builds these environments by itself: a `ProjMPOSum2` for a vector of MPOs, and one
`ProjMPS2` for each penalty state inside a [`ProjPenalty`](@ref). See
[Environments](../advanced/environments.md).

```@docs
ProjMPOSum2
ProjMPOSum2(Hs::Vector{MPO})
ProjMPS2
ProjMPS2(M::MPS)
```

### Methods of the built-in MPS environments

The methods through which `StateEnvs` uses these environments, and `ProjCouplingModel` and
`ProjPenalty`. They implement the interface of [`AbstractProjEnv`](@ref).

```@docs
TenNetLib.product(P::ProjMPOSum2, v::ITensor)
TenNetLib.product(P::ProjMPS2, v::ITensor)
TenNetLib.product(P::ProjCouplingModel, v::ITensor)
TenNetLib.product(P::ProjPenalty, v::ITensor)
position!(P::ProjMPOSum2, psi::MPS, k::Int)
position!(P::ProjMPS2, psi::MPS, k::Int)
position!(P::ProjCouplingModel, psi::MPS, pos::Int)
position!(P::ProjPenalty, psi::MPS, pos::Int)
nsite(P::ProjMPOSum2)
nsite(P::ProjCouplingModel)
set_nsite!(P::ProjMPOSum2, nsite::Int)
set_nsite!(P::ProjCouplingModel, nsite::Int)
set_nsite!(P::ProjMPS2, nsite::Int)
TenNetLib.contract(P::ProjMPS2, v::ITensor)
```

## Building blocks of the operators and networks

```@docs
Vector2
IDType
IDTensors
gen_rand_id
combineinds(inds::Vector{Index{Int}}; maxdim::Union{Nothing, Int} = nothing, kwargs...)
indexintersection(inds1::Vector{Index{Int}}, inds2::Vector{Index{Int}}; maxdim::Union{Nothing, Int} = nothing, kwargs...)
```
