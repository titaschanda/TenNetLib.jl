# `StateEnvs`: A container to store the MPS and its environments

At the lowest-level of abstraction, TenNetLib.jl defines `StateEnvs` to hold an MPS and its
environments to be modified in place.

Skip this part if you want to avoid lower-level abstraction.

```@docs
StateEnvs
getpsi(sysenv::StateEnvs)
getenv(sysenv::StateEnvs)
StateEnvs(psi::MPS, H::T) where T <: Union{MPO, Vector{MPO}, CouplingModel}
updateH!(sysenv::StateEnvs{<:ProjEnv}, H; recalcEnv::Bool = true)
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
invalidate_env!(P::ITensorMPS.AbstractProjMPO, first::Int, last::Int)
```
