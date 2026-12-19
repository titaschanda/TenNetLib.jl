# Performing TDVP

See [Time evolution of MPS](../tutorials/mps_tdvp.md) for examples.

## `TDVPEngine`

TenNetLib.jl defines a struct, called `TDVPEngine`, to store essential data during TDVP sweeps.

```@docs
TDVPEngine
TDVPEngine(psi::MPS, H::T) where T <: Union{MPO, Vector{MPO}, CouplingModel}
TDVPEngine(psi::MPS, H::T, Ms::Vector{MPS}; weight::Float64) where T <: Union{MPO, Vector{MPO}, CouplingModel}
TDVPEngine(sysenv::StateEnvs{<:ProjEnv})
getpsi(engine::TDVPEngine)
sweepcount(engine::TDVPEngine)
getenergy(engine::TDVPEngine)
getentropy(engine::TDVPEngine)
maxchi(engine::TDVPEngine)
totalerror(engine::TDVPEngine)
sweeperror(engine::TDVPEngine)
krylov_extend!(engine::TDVPEngine; kwargs...)
sweepdata(engine::TDVPEngine)
abstime(engine::TDVPEngine)
updateH!(engine::TDVPEngine, H::T) where T <: Union{MPO, Vector{MPO}, CouplingModel}
updateH!(engine::TDVPEngine, H::T, Ms::Vector{MPS}; weight::Float64) where T <: Union{MPO, Vector{MPO}, CouplingModel}
Base.copy(engine::TDVPEngine)
```

## `tdvpsweep!`

Following function performs one TDVP sweep.

```@docs
tdvpsweep!
```

**Note:** With the inbuilt solvers (`eig_solver` and `exp_solver`), an unknown option, e.g., a
misspelt one, gives an error.
