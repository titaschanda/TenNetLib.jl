# Extending the library

The algorithms of TenNetLib.jl work with environments and solvers of your own. This page
shows how to write them and how to run loops of your own over threads, and describes how the
options and the source code of the library are organized, for those who want to add to it.

## User-defined environments

The environment object of a `StateEnvs` stores the environments and applies the effective
Hamiltonian (see the environments of [MPS](../mps/advanced.md#Environments) and of
[loop-free networks](../lftn/advanced.md#Environments)). The algorithms use it only through a
few functions. Any new type that defines these functions can therefore take the place of the
built-in environments, and works with `dmrg!`, `fullsweep!`, `update_position!` and
`TDVPEngine`; `krylov_extend!` also needs the optional `applyH`. This allows, for example, a
Hamiltonian that is neither an MPO nor a sum of terms, or a faster contraction for a
Hamiltonian with a special structure.

### Matrix product states

An environment of an MPS is a subtype of [`AbstractProjEnv`](@ref). The algorithms call the
following functions on it:

| Function | Called | What it must do |
|:---------|:-------|:-----|
| `position!(P, psi, pos)` | before each update at `pos` | compute the environments needed at `pos` |
| `product(P, v)` | many times in each update | return $H_{\mathrm{eff}}\, v$ |
| `invalidate_env!(P, first, last)` | after the tensors of sites `first:last` change | discard the environments that contain them |
| `nsite(P)`, `set_nsite!(P, n)` | when switching between single-site and two-site updates, and to zero sites in the backward steps of single-site and dynamic TDVP | give or set the number of sites of an update: `2`, `1` or `0` |
| `length(P)`, `copy(P)` | when a `StateEnvs` is built or copied | give the number of sites, and copy |
| `noiseterm(P, phi, ortho)` | in DMRG with noise | return the noise term (optional) |
| [`applyH(P, phi)`](@ref applyH(::ProjMPO, ::MPS)) | in Global Subspace Expansion | return $H\vert\phi\rangle$ for a whole MPS (optional) |

These functions belong to ITensors, ITensorMPS and TenNetLib.jl. A new environment imports
them and adds methods for its own type. The example below is an environment for $H + c$,
where $c$ is a constant: it wraps the environment of $H$, passes every function on to it, and
adds $c\, v$ in `product`.

```julia
using ITensors, ITensorMPS, TenNetLib
import ITensorMPS: position!, nsite, set_nsite!, noiseterm
import ITensors: product
import TenNetLib: invalidate_env!, applyH

# H + shift, where H is given by the environment PH
struct ShiftedEnv{T} <: AbstractProjEnv
    PH::T
    shift::Float64
end

# The effective Hamiltonian: that of H, plus the shift
product(P::ShiftedEnv, v::ITensor) = product(P.PH, v) + P.shift * v

# The environments themselves are those of H
function position!(P::ShiftedEnv, psi::MPS, pos::Int)
    position!(P.PH, psi, pos)
    return P
end

function invalidate_env!(P::ShiftedEnv, first::Int, last::Int)
    invalidate_env!(P.PH, first, last)
    return P
end

# Number of sites of an update
nsite(P::ShiftedEnv) = nsite(P.PH)

function set_nsite!(P::ShiftedEnv, n::Int)
    set_nsite!(P.PH, n)
    return P
end

Base.length(P::ShiftedEnv) = length(P.PH)
Base.copy(P::ShiftedEnv) = ShiftedEnv(copy(P.PH), P.shift)

# Optional: noise in DMRG, and Global Subspace Expansion
noiseterm(P::ShiftedEnv, phi::ITensor, ortho::String) = noiseterm(P.PH, phi, ortho)
applyH(P::ShiftedEnv, phi::MPS; kwargs...) = applyH(P.PH, phi; kwargs...)
```

`applyH` returns $H|\phi\rangle$ without the shift. This is enough for the subspace expansion,
since $H$ and $H + c$ span the same Krylov space. The new environment is used like the built-in
ones. Here `H` is an MPO, `psi0` an initial MPS and `params` a `DMRGParams`, as in the
tutorial [ground states with DMRG](../mps/tutorial_dmrg.md), and `psi_gs` a ground state, as in
[finding excited states](../mps/howto.md#Finding-excited-states):

```julia
P = ShiftedEnv(ProjMPO(H), 2.0)

# DMRG
sysenv = StateEnvs(psi0, P)
swdata = dmrg!(sysenv, params, 2)

# DMRG with penalty states
sysenv = StateEnvs(psi0, P, [psi_gs]; weight = 10.0)

# time evolution
engine = TDVPEngine(StateEnvs(psi0, P))
```

### Loop-free tensor networks

An environment of a loop-free network is a subtype of [`AbstractLFTNProjEnv`](@ref):

| Function | Called | What it must do |
|:---------|:-------|:-----|
| `position!(P, psi, node)` | before each update at `node`; `psi` already has its orthogonality center there | compute the environments needed at `node` |
| `product(P, psi, v)` | many times in each update | return $H_{\mathrm{eff}}\, v$ at the orthogonality center of `psi` |
| `invalidate_env!(P, link)` | after the tensors on one side of `link` change | discard the environments of `link` |
| `invalidate_env!(P)` | when a `StateEnvs` is built, by `updateH!` and `krylov_extend!`, with `recalc_env = true` in `move_center!`, and when the network has no orthogonality center | discard all the environments |
| `copy(P)` | when a `StateEnvs` is built or copied | copy |
| [`applyH(P, phi)`](@ref applyH(::ProjLFTNO, ::AbstractLFTN)) | in Global Subspace Expansion | return $H\vert\phi\rangle$ for a whole network (optional) |

Time evolution needs nothing more: the backward steps of TDVP use `product`. The same shifted
Hamiltonian for a loop-free network:

```julia
# uses the imports of the MPS example above
# H + shift, where H is given by the environment PH
struct ShiftedTreeEnv{T} <: AbstractLFTNProjEnv
    PH::T
    shift::Float64
end

product(P::ShiftedTreeEnv, psi::AbstractLFTN, v::ITensor) =
    product(P.PH, psi, v) + P.shift * v

function position!(P::ShiftedTreeEnv, psi::AbstractLFTN, node::LFTNNode)
    position!(P.PH, psi, node)
    return P
end

function invalidate_env!(P::ShiftedTreeEnv, link::LFTNLink)
    invalidate_env!(P.PH, link)
    return P
end

function invalidate_env!(P::ShiftedTreeEnv)
    invalidate_env!(P.PH)
    return P
end

Base.copy(P::ShiftedTreeEnv) = ShiftedTreeEnv(copy(P.PH), P.shift)
```

Here it wraps the environment of a `BTTNO` or an `LFTNO` `H`, with `psi0` and `params` as in
the tutorial [DMRG on a binary tree](../lftn/tutorial_dmrg.md):

```julia
sysenv = StateEnvs(psi0, ShiftedTreeEnv(ProjLFTNO(psi0, H), 2.0))
swdata = dmrg!(sysenv, params)

# time evolution
engine = TDVPEngine(StateEnvs(psi0, ShiftedTreeEnv(ProjLFTNO(psi0, H), 2.0)))
```

For the Global Subspace Expansion, it would also define
`applyH(P::ShiftedTreeEnv, phi::AbstractLFTN; kwargs...) = applyH(P.PH, phi; kwargs...)`. The
expansion calls it with `maxdim` and `cutoff` only.

## A solver of your own

The sweeps (`fullsweep!`, `dynamic_fullsweep!`) and the local updates (`update_position!`) of
MPS and of loop-free networks take the solver of the local problems as an argument, so that a
function of your own can take the place of the built-in [`eig_solver`](@ref) and
[`exp_solver`](@ref) (see [the built-in solvers](../start/settings.md#The-built-in-solvers)).
`dmrg!`, `dmrg1` and `dmrg2` always use `eig_solver`, and `tdvpsweep!` always uses
`exp_solver`.

### The signature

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

### An eigensolver of your own

A user-defined solver is passed to
[`fullsweep!`](@ref fullsweep!(::StateEnvs{<:ProjEnv}, ::Any, ::Int, ::SweepData)) or to
[`update_position!`](@ref update_position!(::StateEnvs{<:ProjEnv}, ::Any, ::Int, ::Int, ::String)).
The options of a user-defined solver are not checked, so it can define its own. The example
below is a Lanczos eigensolver, written with `eigsolve` of KrylovKit, that reads its Krylov
dimension from the option `my_krylovdim`. KrylovKit is a dependency of TenNetLib.jl, but must
be added to your own environment (`pkg> add KrylovKit`) before `using KrylovKit` works. `H` and
`psi0` are those of the tutorial [ground states with DMRG](../mps/tutorial_dmrg.md).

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

## Threaded loops in your own code

The macro [`@threaded_loop`](@ref) runs a `for` loop in parallel when `using_threaded_loop()`
is `true`, and serially otherwise (see
[threads over terms](../start/settings.md#Threads-over-terms)). Like the built-in loops, it
switches the other kinds of threading off. Results written to separate entries of an array
need no protection. Results added to one shared variable must be added under a lock (see the
docstring of `@threaded_loop`). For example, the energies of the `states` found in
[finding excited states](../mps/howto.md#Finding-excited-states), computed in parallel:

```julia
Es = zeros(length(states))
@threaded_loop for k = 1 : length(states)
    Es[k] = real(inner(states[k]', H, states[k]))
end
```

## How the options are passed and checked

Options are named arguments. The high-level functions and the drivers pass them down through
`kwargs...` to the sweeps, the local updates and the solver, and each function reads the
options it uses, with their defaults, at its top. With the built-in solvers, every option is
checked against the set of known options of its kind of state, defined in
`src/base/solver.jl`: an unknown option, such as a misspelled one, raises an error instead of
being ignored. A new option must therefore be added to its set there. With a user-defined
solver the options are not checked, so that the solver can have options of its own.

## Layout of the source

| Path | Contents |
|:--|:--|
| `src/TenNetLib.jl` | the imports, and the `include`s in their order |
| `src/export.jl` | every exported name, grouped by file |
| `src/base/` | `OpStrings`, `CouplingModel`, Jordan-Wigner strings, graphs of loop-free networks, the construction of operators, the solvers and their sets of options, global settings |
| `src/mps/` | finite MPS: environments, `StateEnvs`, local updates, sweeps, DMRG, TDVP, measurements, `MPO` from `OpStrings` |
| `src/lftn/` | loop-free networks: `LFTN`, `BTTN`, their graphs and operators, environments, local updates, sweeps, DMRG, TDVP, gates, sums, measurements, drawings |
| `src/camps/` | Clifford-augmented MPS: circuits, disentangling, rotations of operators, CA-DMRG, time evolution, measurements |
| `src/ucmps/` | infinite MPS: states, the infinite MPO, environments, VUMPS, iDMRG, measurements |
| `test/` | one test file per area, each run in its own module, and shared helpers |
| `docs/` | this documentation; its figures are TikZ files in `docs/figures/src` |
| `examples/` | the scripts of the tutorials |
