# StateEnvs for loop-free networks

As for an MPS, a `StateEnvs` holds a loop-free tensor network together with its environments.
[`getpsi`](@ref getpsi(::StateEnvs)) and [`getenv`](@ref getenv(::StateEnvs)) work in the same
way as for an MPS. See [Environments](../advanced/environments.md).

**On this page:** [`StateEnvs`](@ref StateEnvs(psi::AbstractLFTN, H::CouplingModel)), [`position!`](@ref position!(::StateEnvs{<:AbstractLFTNProjEnv}, ::LFTNNode)), [`move_center!`](@ref move_center!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, node::LFTNNode; recalcEnv::Bool = false)), [`move_qnnode!`](@ref move_qnnode!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, node::LFTNNode)), [`updateH!`](@ref updateH!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, H)), [`product`](@ref TenNetLib.product(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, v::ITensor)), [`LFTNProjPenalty`](@ref LFTNProjPenalty), [`AbstractLFTNProjEnv`](@ref AbstractLFTNProjEnv), [`LFTNProjCouplingModel`](@ref LFTNProjCouplingModel), [`ProjLFTNO`](@ref ProjLFTNO).

## The state and its environments

```@docs
StateEnvs(psi::AbstractLFTN, H::CouplingModel)
position!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, node::LFTNNode; maxdim::Int = typemax(Int), mindim::Int = 1, cutoff::Float64 = Float64_threshold(), svd_alg::String = "divide_and_conquer", normalize::Bool = true)
move_center!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, node::LFTNNode; recalcEnv::Bool = false)
move_qnnode!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, node::LFTNNode)
updateH!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, H)
TenNetLib.product(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, v::ITensor)
```

## Excited states

For excited states, the environment of the Hamiltonian is combined with projectors onto the
penalty states.

```@docs
LFTNProjPenalty
```

## User-defined environments

An environment has a center, the node where it acts. It computes the tensors of a link only
when they are needed, and keeps them until the tensors on that side of the link change. Any
subtype of `AbstractLFTNProjEnv` that defines the functions listed in its docstring can be
used with `StateEnvs`, and so with DMRG and TDVP. Global Subspace Expansion needs the optional
`applyH`.

```@docs
AbstractLFTNProjEnv
```

## Built-in environments

`StateEnvs` uses `LFTNProjCouplingModel` for a `CouplingModel` and `ProjLFTNO` for an `LFTNO`
or a `BTTNO`. They also define [`applyH`](@ref applyH(P::ProjLFTNO, phi::AbstractLFTN; kwargs...)).
Their methods are described in the [Developer notes](../developer/internals.md).

```@docs
LFTNProjCouplingModel
ProjLFTNO
```
