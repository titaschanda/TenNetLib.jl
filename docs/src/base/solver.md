# Built-in solvers

The solvers of the local updates: `eig_solver` for DMRG and `exp_solver` for TDVP, both based
on [KrylovKit.jl](https://jutho.github.io/KrylovKit.jl/stable/). Any function with the same
signature can be used as a solver; see [Solvers](../advanced/solvers.md).

**On this page:** [`eig_solver`](@ref eig_solver), [`exp_solver`](@ref exp_solver).

```@docs
eig_solver
exp_solver
```
