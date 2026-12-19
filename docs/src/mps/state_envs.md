# `StateEnvs`: A container to store the MPS and its environments

At the lowest-level of abstraction, TenNetLib.jl defines `StateEnvs` to hold an MPS and its
environments to be modified in place.

See [Environments](../concepts/environments.md) for what the environments are, and how to
write your own.

```@docs
StateEnvs
getpsi(sysenv::StateEnvs)
getenv(sysenv::StateEnvs)
StateEnvs(psi::MPS, H::T) where T <: Union{MPO, Vector{MPO}, CouplingModel}
updateH!(sysenv::StateEnvs{<:ProjEnv}, H)
move_center!(sysenv::StateEnvs{<:ProjEnv}, pos::Int; recalcEnv::Bool = false)
nsite(sysenv::StateEnvs{<:ProjEnv})
set_nsite!(sysenv::StateEnvs{<:ProjEnv}, nsite::Int)
position!(sysenv::StateEnvs{<:ProjEnv}, pos::Int)
TenNetLib.product(sysenv::StateEnvs{<:ProjEnv}, v::ITensor)
Base.copy(sysenv::StateEnvs)
Base.length(sysenv::StateEnvs)
```

## Excited states

For excited states, the environments of the Hamiltonian are combined with projectors onto
the given penalty states.

```@docs
ProjPenalty
ProjPenalty(H, mpsv::Vector{MPS}; weight=1.0)
```

## User-defined environments

Any environment that is a subtype of `AbstractProjEnv` and defines the functions listed
below can be used in DMRG and TDVP, e.g., `sysenv = StateEnvs(psi, P)` followed by
`dmrg!(sysenv, params, 2)` or `engine = TDVPEngine(sysenv)`.

```@docs
AbstractProjEnv
ProjEnv
invalidate_env!(P::ITensorMPS.AbstractProjMPO, first::Int, last::Int)
```

## Inbuilt environments

Besides `ProjMPO` of ITensorMPS (for an `MPO`), TenNetLib.jl defines the environments of a sum of
MPOs, of a `CouplingModel`, and the projector onto an MPS used by `ProjPenalty`.

```@docs
ProjMPOSum2
ProjMPOSum2(Hs::Vector{MPO})
ProjCouplingModel
ProjCouplingModel(M::CouplingModel)
ProjMPS2
ProjMPS2(M::MPS)
```
