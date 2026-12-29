# StateEnvs for MPS

A `StateEnvs` holds an MPS together with its environments, and the sweeps update it in
place. The how-to guide on
[continuing a calculation with other parameters](howto.md#Continuing-a-calculation-with-other-parameters)
shows it in use, and [Environments](advanced.md#Environments) explains how the environments
work. Some functions add methods to functions of ITensors or ITensorMPS, such as
`position!`, `nsite` and `product`. Their headers show the module in which the function is
defined.

**On this page:** [`StateEnvs`](@ref StateEnvs), [`getpsi`](@ref getpsi(sysenv::StateEnvs)), [`getenv`](@ref getenv(sysenv::StateEnvs)), [`updateH!`](@ref updateH!(sysenv::StateEnvs{<:ProjEnv}, H)), [`move_center!`](@ref move_center!(sysenv::StateEnvs{<:ProjEnv}, pos::Int; recalc_env::Bool = false)), [`nsite`](@ref nsite(sysenv::StateEnvs{<:ProjEnv})), [`set_nsite!`](@ref set_nsite!(sysenv::StateEnvs{<:ProjEnv}, nsite::Int)), [`position!`](@ref position!(sysenv::StateEnvs{<:ProjEnv}, pos::Int)), [`product`](@ref TenNetLib.product(sysenv::StateEnvs{<:ProjEnv}, v::ITensor)), [`ProjPenalty`](@ref ProjPenalty), [`AbstractProjEnv`](@ref AbstractProjEnv), [`ProjEnv`](@ref ProjEnv), [`invalidate_env!`](@ref invalidate_env!(P::ITensorMPS.AbstractProjMPO, first::Int, last::Int)), [`ProjCouplingModel`](@ref ProjCouplingModel).

## The state and its environments

```@docs
StateEnvs
StateEnvs(psi::MPS, H::T) where T <: Union{MPO, Vector{MPO}, CouplingModel}
getpsi(sysenv::StateEnvs)
getenv(sysenv::StateEnvs)
updateH!(sysenv::StateEnvs{<:ProjEnv}, H)
move_center!(sysenv::StateEnvs{<:ProjEnv}, pos::Int; recalc_env::Bool = false)
nsite(sysenv::StateEnvs{<:ProjEnv})
set_nsite!(sysenv::StateEnvs{<:ProjEnv}, nsite::Int)
position!(sysenv::StateEnvs{<:ProjEnv}, pos::Int)
TenNetLib.product(sysenv::StateEnvs{<:ProjEnv}, v::ITensor)
Base.copy(sysenv::StateEnvs)
Base.length(sysenv::StateEnvs)
```

## Excited states

For excited states, the environment of the Hamiltonian is combined with projectors onto the
penalty states.

```@docs
ProjPenalty
ProjPenalty(H, mpsv::Vector{MPS})
```

## User-defined environments

Any subtype of `AbstractProjEnv` that defines the functions listed in its docstring can be used
with `StateEnvs`, and so with DMRG and TDVP. Noise needs the optional `noiseterm`, and Global
Subspace Expansion the optional `applyH`.

```@docs
AbstractProjEnv
ProjEnv
invalidate_env!(P::ITensorMPS.AbstractProjMPO, first::Int, last::Int)
```

## Built-in environments

Besides `ProjMPO` of ITensorMPS, which is used for an `MPO`, the library defines
`ProjCouplingModel`, the environment of a `CouplingModel`, below. The environments of a vector
of MPOs (`ProjMPOSum2`) and of the projector onto one penalty state (`ProjMPS2`) are described
in the [Developer notes](../developer/internals.md).

```@docs
ProjCouplingModel
ProjCouplingModel(M::CouplingModel)
```
