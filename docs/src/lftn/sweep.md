# Sweeps of loop-free networks

A sweep updates the nodes along a path, and then along the reversed path. The data of each
sweep is recorded in a [`SweepData`](@ref), as for an MPS.

```@docs
default_sweeppath
```

```@docs
fullsweep!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, solver, swdata::SweepData; kwargs...)
```
