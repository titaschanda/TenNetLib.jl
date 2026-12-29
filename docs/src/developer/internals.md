# Developer notes

This page lists types and functions that are used inside the library. They are public, so
that new environments, operators and networks can be built from them. They are not needed to
run the algorithms.

**On this page:** [`ProjMPOSum2`](@ref ProjMPOSum2), [`ProjMPS2`](@ref ProjMPS2), [methods of the built-in environments of MPS](#Matrix-product-states) and [of loop-free networks](#Loop-free-tensor-networks), [`Vector2`](@ref TenNetLib.Vector2), [`IDType`](@ref TenNetLib.IDType), [`IDTensors`](@ref TenNetLib.IDTensors), [`gen_rand_id`](@ref TenNetLib.gen_rand_id), [`combineinds`](@ref TenNetLib.combineinds(inds::Vector{Index{Int}}; maxdim::Union{Nothing, Int} = nothing, kwargs...)), [`indexintersection`](@ref TenNetLib.indexintersection(inds1::Vector{Index{Int}}, inds2::Vector{Index{Int}}; maxdim::Union{Nothing, Int} = nothing, kwargs...)).

## Environments used by `StateEnvs`

`StateEnvs` builds these environments by itself: a `ProjMPOSum2` for a vector of MPOs, and one
`ProjMPS2` for each penalty state inside a [`ProjPenalty`](@ref). See
[Environments](../mps/advanced.md#Environments).

```@docs
ProjMPOSum2
ProjMPOSum2(Hs::Vector{MPO})
ProjMPS2
ProjMPS2(M::MPS)
```

## Methods of the built-in environments

These are the methods through which `StateEnvs` uses its built-in environments. They
implement three interfaces:
 - that of [`AbstractProjEnv`](@ref), for `ProjMPOSum2`, `ProjCouplingModel` and
   `ProjPenalty`;
 - that of `AbstractProjMPO` of ITensorMPS, for `ProjMPS2`;
 - that of [`AbstractLFTNProjEnv`](@ref), for the environments of loop-free networks.

### Matrix product states

Methods of `ProjMPOSum2`, the environment of a vector of MPOs:

```@docs
TenNetLib.product(P::ProjMPOSum2, v::ITensor)
position!(P::ProjMPOSum2, psi::MPS, k::Int)
nsite(P::ProjMPOSum2)
set_nsite!(P::ProjMPOSum2, nsite::Int)
```

Methods of `ProjMPS2`, the projector onto one penalty state:

```@docs
TenNetLib.product(P::ProjMPS2, v::ITensor)
position!(P::ProjMPS2, psi::MPS, k::Int)
set_nsite!(P::ProjMPS2, nsite::Int)
TenNetLib.contract(P::ProjMPS2, v::ITensor)
```

Methods of `ProjCouplingModel`, the environment of a `CouplingModel`:

```@docs
TenNetLib.product(P::ProjCouplingModel, v::ITensor)
position!(P::ProjCouplingModel, psi::MPS, pos::Int)
nsite(P::ProjCouplingModel)
set_nsite!(P::ProjCouplingModel, nsite::Int)
```

Methods of `ProjPenalty`, an environment with penalty states:

```@docs
TenNetLib.product(P::ProjPenalty, v::ITensor)
position!(P::ProjPenalty, psi::MPS, pos::Int)
```

### Loop-free tensor networks

Methods of `LFTNProjCouplingModel`, the environment of a `CouplingModel`:

```@docs
position!(env::LFTNProjCouplingModel, psi::AbstractLFTN, node::LFTNNode)
invalidate_env!(env::LFTNProjCouplingModel, link::LFTNLink)
TenNetLib.product(env::LFTNProjCouplingModel, psi::AbstractLFTN, v::ITensor)
Base.copy(env::LFTNProjCouplingModel)
```

Methods of `ProjLFTNO`, the environment of an `LFTNO` or a `BTTNO`:

```@docs
position!(env::ProjLFTNO, psi::AbstractLFTN, node::LFTNNode)
invalidate_env!(env::ProjLFTNO, link::LFTNLink)
TenNetLib.product(env::ProjLFTNO, psi::AbstractLFTN, v::ITensor)
Base.copy(env::ProjLFTNO)
```

Methods of `LFTNProjPenalty`, an environment with penalty states:

```@docs
position!(env::LFTNProjPenalty, psi::AbstractLFTN, node::LFTNNode)
invalidate_env!(env::LFTNProjPenalty, link::LFTNLink)
TenNetLib.product(env::LFTNProjPenalty, psi::AbstractLFTN, v::ITensor)
Base.copy(env::LFTNProjPenalty)
```

## Building blocks of the operators and networks

These names are not exported: write them with the module, e.g., `TenNetLib.combineinds`.

```@docs
TenNetLib.Vector2
TenNetLib.IDType
TenNetLib.IDTensors
TenNetLib.gen_rand_id
TenNetLib.combineinds(inds::Vector{Index{Int}}; maxdim::Union{Nothing, Int} = nothing, kwargs...)
TenNetLib.indexintersection(inds1::Vector{Index{Int}}, inds2::Vector{Index{Int}}; maxdim::Union{Nothing, Int} = nothing, kwargs...)
```
