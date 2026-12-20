# Local updates of MPS

Updates of one site or one bond of a `StateEnvs`. If the orthogonality center is somewhere
else, it is moved first, so the positions can be updated in any order.

**On this page:** [`update_position!`](@ref update_position!(sysenv::StateEnvs{<:ProjEnv}, solver, pos::Int, nsite::Int, ortho::String; kwargs...)).

```@docs
update_position!(sysenv::StateEnvs{<:ProjEnv}, solver, pos::Int, nsite::Int, ortho::String; kwargs...)
```
