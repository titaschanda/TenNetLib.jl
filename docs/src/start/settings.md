# Solvers and global settings

The local solvers and their options, the threads over the terms of a Hamiltonian, and the
numerical threshold below which numbers are treated as zero. They are the same for every kind
of state.

## The built-in solvers

A local update replaces the tensor of a site, a bond or a node by the result of a solver.
TenNetLib.jl has two solvers, both based on
[KrylovKit.jl](https://jutho.github.io/KrylovKit.jl/stable/):
 - [`eig_solver`](@ref) returns the lowest eigenvector of the effective Hamiltonian, for DMRG;
 - [`exp_solver`](@ref) returns $e^{\tau H_{\mathrm{eff}}}$ applied to the tensor, where $\tau$
   is the time step, for TDVP.

`dmrg!`, `dmrg1` and `dmrg2` always use `eig_solver`, and `tdvpsweep!` always uses
`exp_solver`. In the sweeps and the local updates, a function of your own can take their
place; see [a solver of your own](../developer/extending.md#A-solver-of-your-own).

## Options of the built-in solvers

Apart from `ishermitian`, the options of the built-in solvers start with `solver_`. Like all
options, they can be given to any function above the solver, from `dmrg2` down to
`update_position!`. Most of them are passed on to `eigsolve` or `exponentiate` of KrylovKit:

| Option | Meaning | `eig_solver` | `exp_solver` |
|:-------|:--------|:-------------|:-------------|
| `ishermitian` | the Hamiltonian is Hermitian | `true` | `true` |
| `solver_which_eigenvalue` | which eigenvalue, see `which` of `eigsolve` | `:SR` | |
| `solver_tol` | tolerance | `1e-12` | `1e-12` |
| `solver_krylovdim` | dimension of the Krylov space | `5` | `30` |
| `solver_maxiter` | number of restarts | `2` | `100` |
| `solver_outputlevel` | `verbosity` of KrylovKit | `0` | `0` |
| `solver_eager` | see KrylovKit | `false` | `true` |
| `solver_check_convergence` | error if not converged | `false` | `true` |

With `ishermitian = false`, the energies are complex.

The algorithms of infinite MPS take the same options, with defaults of their own: iDMRG raises
`solver_krylovdim` to `10` (see
[`idmrg!`](@ref idmrg!(sysenv::UnitCellEnvs, params::DMRGParams, nsite::Int))), and VUMPS has
the defaults listed in
[`vumps_update_site`](@ref vumps_update_site(sysenv::UnitCellEnvs, pos::Int)).

## Threads over terms

The terms of a `CouplingModel` and the MPOs of a vector of MPOs can be applied in parallel over
Julia threads. This is off by default, and is switched on with
[`using_threaded_loop`](@ref):

```julia
using_threaded_loop(true)
```

Julia must be started with several threads, for example with `julia -t 8`. Inside the
threaded loops, the threading of BLAS, of Strided.jl and of block-sparse contractions is
switched off, so that the different kinds of threads do not compete. It is restored after the
loop.

With a single `MPO`, `LFTNO` or `BTTNO`, there are no terms to distribute. The work is in a few
large contractions, which are parallelized by BLAS and, with QNs, by the block-sparse threading
of ITensors:

```julia
ITensors.enable_threaded_blocksparse()
```

The same macro can run loops of your own in parallel; see
[threaded loops in your own code](../developer/extending.md#Threaded-loops-in-your-own-code).

## The numerical threshold

[`Float64_threshold`](@ref) is the value below which numbers are treated as zero. It is the
default `cutoff` of most truncations, and coefficients of `OpStrings` below it are dropped.
The tolerances at the level of rounding errors are multiples of it and change with it, such as
the noise below which a sweep counts as without noise, 100 times the threshold. Larger
tolerances are fixed numbers, for example `solver_tol` (see
[the options of the built-in solvers](#Options-of-the-built-in-solvers)). The threshold is
$10^{-15}$ by default, and can be changed for the whole session:

```julia
Float64_threshold(1e-14)
```
