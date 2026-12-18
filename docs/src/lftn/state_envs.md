# `StateEnvs`: A container to store the network and its environments

As for MPS, at the lowest-level of abstraction, TenNetLib.jl uses `StateEnvs` to hold a
loop-free tensor network and its environments, to be modified in place. The functions
[`getpsi`](@ref getpsi(sysenv::StateEnvs)), [`getenv`](@ref getenv(sysenv::StateEnvs)) and
`Base.copy` work as for MPS.

Skip this part if you want to avoid lower-level abstraction.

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
ProjBTTNO
position!(env::ProjBTTNO, psi::AbstractLFTN, node::LFTNNode)
invalidate_env!(env::ProjBTTNO, link::LFTNLink)
TenNetLib.product(env::ProjBTTNO, psi::AbstractLFTN, v::ITensor)
LFTNProjPenalty
position!(env::LFTNProjPenalty, psi::AbstractLFTN, node::LFTNNode)
invalidate_env!(env::LFTNProjPenalty, link::LFTNLink)
TenNetLib.product(env::LFTNProjPenalty, psi::AbstractLFTN, v::ITensor)
```

## A user-defined environment

Any subtype of `AbstractLFTNProjEnv` that defines the functions listed in its docstring can be
used with `StateEnvs`, `dmrg!` and the other functions that take a `StateEnvs`. For
example, an environment that counts the matrix-vector products:

```julia
mutable struct CountingEnv <: AbstractLFTNProjEnv
    PH::LFTNProjCouplingModel
    count::Int
end

Base.copy(env::CountingEnv) = CountingEnv(copy(env.PH), env.count)

TenNetLib.position!(env::CountingEnv, psi::AbstractLFTN, node::LFTNNode) =
    (position!(env.PH, psi, node); env)

TenNetLib.invalidate_env!(env::CountingEnv, link::LFTNLink) =
    (invalidate_env!(env.PH, link); env)

TenNetLib.invalidate_env!(env::CountingEnv) = (invalidate_env!(env.PH); env)

function TenNetLib.product(env::CountingEnv, psi::AbstractLFTN, v::ITensor)
    env.count += 1
    return product(env.PH, psi, v)
end

sysenv = StateEnvs(psi0, CountingEnv(LFTNProjCouplingModel(psi0, H), 0))
swdata = dmrg!(sysenv, params)
```
