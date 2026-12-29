# Built-in solvers

The solvers of the local updates: `eig_solver` for DMRG and `exp_solver` for TDVP, both based
on [KrylovKit.jl](https://jutho.github.io/KrylovKit.jl/stable/). Their options are
`ishermitian` and those whose names start with `solver_`. They can be given to every function
from the drivers down to the local updates (see
[the options of the built-in solvers](../start/settings.md#Options-of-the-built-in-solvers)).
In the sweeps and the local updates, any function with the same signature can take the place
of a built-in solver (see
[a solver of your own](../developer/extending.md#A-solver-of-your-own)).

**On this page:** [`eig_solver`](@ref eig_solver), [`exp_solver`](@ref exp_solver).

```@docs
eig_solver
exp_solver
```
