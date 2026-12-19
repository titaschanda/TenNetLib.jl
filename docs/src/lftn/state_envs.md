# `StateEnvs`: A container to store the network and its environments

As for MPS, at the lowest-level of abstraction, TenNetLib.jl uses `StateEnvs` to hold a
loop-free tensor network and its environments, to be modified in place. The functions
[`getpsi`](@ref getpsi(sysenv::StateEnvs)), [`getenv`](@ref getenv(sysenv::StateEnvs)) and
`Base.copy` work as for MPS.


```@docs
StateEnvs(psi::AbstractLFTN, H::CouplingModel)
position!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, node::LFTNNode; maxdim::Int = typemax(Int), mindim::Int = 1, cutoff::Float64 = Float64_threshold(), svd_alg::String = "divide_and_conquer", normalize::Bool = true)
move_center!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, node::LFTNNode; recalcEnv::Bool = false)
TenNetLib.product(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, v::ITensor)
```

## Environments

An environment has a center, the node where it acts. It computes the tensors of a link
only when they are needed, and keeps them until the tensors on that side of the link change:
when the center moves across the link, or when `invalidate_env!` is called (as after a
subspace expansion). The parts of the product that do not depend on the input vector are
computed once per position of the center.

```@docs
AbstractLFTNProjEnv
LFTNProjCouplingModel
position!(env::LFTNProjCouplingModel, psi::AbstractLFTN, node::LFTNNode)
invalidate_env!(env::LFTNProjCouplingModel, link::LFTNLink)
TenNetLib.product(env::LFTNProjCouplingModel, psi::AbstractLFTN, v::ITensor)
ProjLFTNO
position!(env::ProjLFTNO, psi::AbstractLFTN, node::LFTNNode)
invalidate_env!(env::ProjLFTNO, link::LFTNLink)
TenNetLib.product(env::ProjLFTNO, psi::AbstractLFTN, v::ITensor)
LFTNProjPenalty
position!(env::LFTNProjPenalty, psi::AbstractLFTN, node::LFTNNode)
invalidate_env!(env::LFTNProjPenalty, link::LFTNLink)
TenNetLib.product(env::LFTNProjPenalty, psi::AbstractLFTN, v::ITensor)
```

## A user-defined environment

Any subtype of `AbstractLFTNProjEnv` that defines the functions listed in its docstring can be
used with `StateEnvs`, `dmrg!` and the other functions that take a `StateEnvs`. See
[Environments](../concepts/environments.md) for an example.
