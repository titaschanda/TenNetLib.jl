# Sweeping through the network

At a lower level of abstraction, TenNetLib.jl allows to control each fullsweep manually to
update `StateEnvs`.

Skip this part if you want to avoid lower-level abstraction.

The data after each fullsweep are stored in the same [`SweepData`](@ref) as for MPS. For
loop-free tensor networks, only `sweepcount`, `maxchi` and `energy` are filled.

## `sweeppath`

```@docs
default_sweeppath
```

## Perform a fullsweep

```@docs
fullsweep!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, solver, swdata::SweepData; kwargs...)
```
