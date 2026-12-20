# StateEnvs for loop-free networks

As for an MPS, a `StateEnvs` holds a loop-free tensor network together with its environments.
[`getpsi`](@ref getpsi(::StateEnvs)) and [`getenv`](@ref getenv(::StateEnvs)) work in the same
way as for an MPS. See [Environments](../advanced/environments.md).

**On this page:** [`StateEnvs`](@ref StateEnvs(psi::AbstractLFTN, H::CouplingModel)), [`position!`](@ref position!(::StateEnvs{<:AbstractLFTNProjEnv}, ::LFTNNode)), [`move_center!`](@ref move_center!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, node::LFTNNode; recalcEnv::Bool = false)), [`move_qnnode!`](@ref move_qnnode!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, node::LFTNNode)), [`updateH!`](@ref updateH!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, H)), [`product`](@ref TenNetLib.product(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, v::ITensor)), [`AbstractLFTNProjEnv`](@ref AbstractLFTNProjEnv), [`LFTNProjCouplingModel`](@ref LFTNProjCouplingModel), [`invalidate_env!`](@ref invalidate_env!(env::LFTNProjCouplingModel, link::LFTNLink)), [`ProjLFTNO`](@ref ProjLFTNO), [`LFTNProjPenalty`](@ref LFTNProjPenalty).

## The state and its environments

```@docs
StateEnvs(psi::AbstractLFTN, H::CouplingModel)
position!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, node::LFTNNode; maxdim::Int = typemax(Int), mindim::Int = 1, cutoff::Float64 = Float64_threshold(), svd_alg::String = "divide_and_conquer", normalize::Bool = true)
move_center!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, node::LFTNNode; recalcEnv::Bool = false)
move_qnnode!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, node::LFTNNode)
updateH!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, H)
TenNetLib.product(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, v::ITensor)
```

## Environments

An environment has a center, the node where it acts. It computes the tensors of a link only
when they are needed, and keeps them until the tensors on that side of the link change. The
inbuilt environments also define [`applyH`](@ref applyH(P::ProjLFTNO, phi::AbstractLFTN; kwargs...)),
which Global Subspace Expansion needs.

```@docs
AbstractLFTNProjEnv
LFTNProjCouplingModel
position!(env::LFTNProjCouplingModel, psi::AbstractLFTN, node::LFTNNode)
invalidate_env!(env::LFTNProjCouplingModel, link::LFTNLink)
TenNetLib.product(env::LFTNProjCouplingModel, psi::AbstractLFTN, v::ITensor)
Base.copy(env::LFTNProjCouplingModel)
ProjLFTNO
position!(env::ProjLFTNO, psi::AbstractLFTN, node::LFTNNode)
invalidate_env!(env::ProjLFTNO, link::LFTNLink)
TenNetLib.product(env::ProjLFTNO, psi::AbstractLFTN, v::ITensor)
Base.copy(env::ProjLFTNO)
LFTNProjPenalty
position!(env::LFTNProjPenalty, psi::AbstractLFTN, node::LFTNNode)
invalidate_env!(env::LFTNProjPenalty, link::LFTNLink)
TenNetLib.product(env::LFTNProjPenalty, psi::AbstractLFTN, v::ITensor)
Base.copy(env::LFTNProjPenalty)
```
