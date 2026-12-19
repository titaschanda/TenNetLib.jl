# Solvers

The solvers of the local updates: `eig_solver` (lowest eigenvector, for DMRG) and `exp_solver`
(exponential, for TDVP). They use [KrylovKit.jl](https://jutho.github.io/KrylovKit.jl/stable/).
Any function with the same signature can be given as a solver.

```@docs
eig_solver
exp_solver
```
