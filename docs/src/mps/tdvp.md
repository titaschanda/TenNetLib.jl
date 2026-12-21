# TDVP for MPS

Time evolution of an MPS by TDVP: a `TDVPEngine` holds the state, its environments and the
data of the sweeps, and `tdvpsweep!` evolves it by one time step. See the
[TDVP tutorial](../tutorials/tdvp.md). The engine also holds loop-free networks: see
[TDVP for loop-free networks](../lftn/tdvp.md).

**On this page:** [`TDVPEngine`](@ref TDVPEngine), [`tdvpsweep!`](@ref tdvpsweep!(engine::TDVPEngine{<:ProjEnv}, time_step::Union{Float64, ComplexF64})), [`krylov_extend!`](@ref krylov_extend!(engine::TDVPEngine; kwargs...)), [`updateH!`](@ref updateH!(engine::TDVPEngine{<:ProjEnv}, H::T) where T <: Union{MPO, Vector{MPO}, CouplingModel}), [`getpsi`](@ref getpsi(engine::TDVPEngine)), [`sweepcount`](@ref sweepcount(engine::TDVPEngine)), [`getenergy`](@ref getenergy(engine::TDVPEngine)), [`getentropy`](@ref getentropy(engine::TDVPEngine{<:ProjEnv})), [`maxchi`](@ref maxchi(engine::TDVPEngine)), [`totalerror`](@ref totalerror(engine::TDVPEngine)), [`sweeperror`](@ref sweeperror(engine::TDVPEngine)), [`sweepdata`](@ref sweepdata(engine::TDVPEngine)), [`abstime`](@ref abstime(engine::TDVPEngine)).

## The engine

```@docs
TDVPEngine
TDVPEngine(psi::MPS, H::T) where T <: Union{MPO, Vector{MPO}, CouplingModel}
TDVPEngine(psi::MPS, H::T, Ms::Vector{MPS}; weight::Real) where T <: Union{MPO, Vector{MPO}, CouplingModel}
TDVPEngine(sysenv::StateEnvs{<:ProjEnv})
```

## Time steps

```@docs
tdvpsweep!(engine::TDVPEngine{<:ProjEnv}, time_step::Union{Float64, ComplexF64})
krylov_extend!(engine::TDVPEngine; kwargs...)
updateH!(engine::TDVPEngine{<:ProjEnv}, H::T) where T <: Union{MPO, Vector{MPO}, CouplingModel}
updateH!(engine::TDVPEngine{<:ProjEnv}, H::T, Ms::Vector{MPS}; weight::Real) where T <: Union{MPO, Vector{MPO}, CouplingModel}
```

## The state and the data of the sweeps

```@docs
getpsi(engine::TDVPEngine)
sweepcount(engine::TDVPEngine)
getenergy(engine::TDVPEngine)
getentropy(engine::TDVPEngine{<:ProjEnv})
maxchi(engine::TDVPEngine)
totalerror(engine::TDVPEngine)
sweeperror(engine::TDVPEngine)
sweepdata(engine::TDVPEngine)
abstime(engine::TDVPEngine)
Base.copy(engine::TDVPEngine)
```
