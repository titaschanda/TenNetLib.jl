# `StateEnvs`: A container to store the network and its environments

As for MPS, at the lowest-level of abstraction, TenNetLib.jl uses `StateEnvs` to hold a
loop-free tensor network and its environments, to be modified in place. The functions
[`getpsi`](@ref getpsi(sysenv::StateEnvs)), [`getenv`](@ref getenv(sysenv::StateEnvs)) and
`Base.copy` work as for MPS.

Skip this part if you want to avoid lower-level abstraction.

```@docs
StateEnvs(psi::AbstractLFTN, H::CouplingModel)
position!(sysenv::StateEnvs{<:LFTNProjEnv}, node::LFTNNode; maxdim::Int = typemax(Int), mindim::Int = 1, cutoff::Float64 = Float64_threshold(), svd_alg::String = "divide_and_conquer", normalize::Bool = true, node_to_skip::Union{LFTNNode, Nothing} = nothing)
move_center!(sysenv::StateEnvs{<:LFTNProjEnv}, node::LFTNNode; recalcEnv::Bool = false)
TenNetLib.product(sysenv::StateEnvs{<:LFTNProjEnv}, v::ITensor)
```

## Environments

```@docs
LFTNProjEnv
LFTNProjCouplingModel
position!(env::LFTNProjCouplingModel, psi::AbstractLFTN, source_node::LFTNNode, destination_node::LFTNNode; kwargs...)
TenNetLib.product(env::LFTNProjCouplingModel, psi::AbstractLFTN, v::ITensor)
LFTNProjPenalty
position!(env::LFTNProjPenalty, psi::AbstractLFTN, source_node::LFTNNode, destination_node::LFTNNode; kwargs...)
TenNetLib.product(env::LFTNProjPenalty, psi::AbstractLFTN, v::ITensor)
```
