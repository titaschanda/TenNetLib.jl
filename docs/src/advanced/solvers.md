# Solvers

A local update replaces the tensor of a site, a bond or a node by the result of a solver.
TenNetLib.jl has two solvers, both based on
[KrylovKit.jl](https://jutho.github.io/KrylovKit.jl/stable/):
 - [`eig_solver`](@ref) returns the lowest eigenvector of the effective Hamiltonian, for DMRG;
 - [`exp_solver`](@ref) returns $e^{\tau H_{\mathrm{eff}}}$ applied to the tensor, where $\tau$
   is the time step, for TDVP.

A user-defined function with the same signature can be used in their place, in the sweeps
(`fullsweep!`, `dynamic_fullsweep!`) and the local updates (`update_position!`) of MPS and of
loop-free networks. `dmrg!`, `dmrg1` and `dmrg2` always use `eig_solver`, and `tdvpsweep!`
always uses `exp_solver`.

## The signature

A solver is called as

```julia
energy, phi = solver(env, phi0, time_step; kwargs...)
```

where
 - `env` is the [`StateEnvs`](@ref), with its environments prepared for the update. `env(v)`
   applies the effective Hamiltonian to a tensor `v`;
 - `phi0` is the current tensor at the place of the update, used as the starting vector;
 - `time_step` is `nothing` for DMRG, and the time step for TDVP, with the opposite sign
   (`-time_step`) in the backward steps;
 - `kwargs` are all the options given to the function that called the solver.

The solver returns the energy and the new tensor. A solver for time evolution can return
`NaN` as the energy.

## Options of the built-in solvers

Apart from `ishermitian`, the options of the built-in solvers start with `solver_`. Like all
options, they can be given to any function above the solver, from `dmrg2` down to
`update_position!`. Most of them are passed on to `eigsolve` or `exponentiate` of KrylovKit:

| Option | Meaning | `eig_solver` | `exp_solver` |
|:-------|:--------|:-------------|:-------------|
| `ishermitian` | the Hamiltonian is Hermitian | `true` | `true` |
| `solver_which_eigenvalue` | which eigenvalue, see `which` of `eigsolve` | `:SR` | |
| `solver_tol` | tolerance | `1000 * Float64_threshold()` (`1e-12`) | `1e-12` |
| `solver_krylovdim` | dimension of the Krylov space | `5` | `30` |
| `solver_maxiter` | number of restarts | `2` | `100` |
| `solver_outputlevel` | `verbosity` of KrylovKit | `0` | `0` |
| `solver_eager` | see KrylovKit | `false` | `true` |
| `solver_check_convergence` | error if not converged | `false` | `true` |

With `ishermitian = false`, the energies are complex.

## A solver of your own

A user-defined solver is passed to
[`fullsweep!`](@ref fullsweep!(::StateEnvs{<:ProjEnv}, ::Any, ::Int, ::SweepData)) or to
[`update_position!`](@ref update_position!(::StateEnvs{<:ProjEnv}, ::Any, ::Int, ::Int, ::String)).
The options of a user-defined solver are not checked, so it can define its own. The example
below is a Lanczos eigensolver, written with `eigsolve` of KrylovKit, that reads its Krylov
dimension from the option `my_krylovdim`. KrylovKit is a dependency of TenNetLib.jl, but must
be added to your own environment (`pkg> add KrylovKit`) before `using KrylovKit` works.

!!! info "Assumes"
    The chain of the tutorial [DMRG with MPS](../tutorials/dmrg.md): `H`, the Hamiltonian;
    `psi0`, an initial MPS.

```julia
using KrylovKit

function lanczos_solver(env, phi0, time_step; kwargs...)
    krylovdim = get(kwargs, :my_krylovdim, 10)

    # lowest eigenvalue (:SR, smallest real part) of the effective Hamiltonian env
    vals, vecs, info = eigsolve(env, phi0, 1, :SR;
                                ishermitian = true, krylovdim = krylovdim, tol = 1e-12)
    return vals[1], vecs[1]
end

# ten two-site sweeps, as dmrg! does with eig_solver
sysenv = StateEnvs(psi0, H)
swdata = SweepData()
for sweep = 1 : 10
    fullsweep!(sysenv, lanczos_solver, 2, swdata; maxdim = 128, cutoff = 1e-12,
               my_krylovdim = 20)
end
```

Solvers are used in the same way for loop-free tensor networks. In the backward steps of
their TDVP, `env` is a function that applies the Hamiltonian of a link to the tensor of that
link, so a solver for time evolution must use `env` only through `env(v)`.
