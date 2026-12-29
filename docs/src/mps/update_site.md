# Local updates of MPS

Updates of one site or one bond of a `StateEnvs`: the steps of the [sweeps](sweep.md). They
can also be called by hand, in any order: if the orthogonality center is somewhere else, it
is moved first.

**On this page:** [`update_position!`](@ref update_position!(sysenv::StateEnvs{<:ProjEnv}, solver, pos::Int, nsite::Int, ortho::String; kwargs...)).

```@docs
update_position!(sysenv::StateEnvs{<:ProjEnv}, solver, pos::Int, nsite::Int, ortho::String; kwargs...)
```
