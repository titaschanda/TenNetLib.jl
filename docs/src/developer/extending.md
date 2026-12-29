# Extending the library

The algorithms of TenNetLib.jl work with environments and solvers of your own. This page
shows how to write them, and how to run loops of your own over threads. For those who want to
add to the library, it also describes how the options and the source code are organized.

## User-defined environments

The environment object of a `StateEnvs` stores the environments and applies the effective
Hamiltonian (see the environments of [MPS](../mps/advanced.md#Environments) and of
[loop-free networks](../lftn/advanced.md#Environments)). The algorithms use it only through a
few functions, so any new type that defines these functions can take the place of the
built-in environments. This allows, for example, a Hamiltonian that is neither an MPO nor a
sum of terms, or a faster contraction for a Hamiltonian with a special structure. Such an
environment works with `dmrg!`, `fullsweep!`, `update_position!` and `TDVPEngine`.
`krylov_extend!` also needs the optional `applyH`.

### Matrix product states

A new environment of an MPS is a subtype of [`AbstractProjEnv`](@ref). The algorithms call
the following functions on it:

| Function | Called | What it must do |
|:---------|:-------|:-----|
| `position!(P, psi, pos)` | before each update at `pos` | compute the environments needed at `pos` |
| `product(P, v)` | many times in each update | return $H_{\mathrm{eff}}\, v$ |
| `invalidate_env!(P, first, last)` | after the tensors of sites `first:last` change | discard the environments that contain them |
| `nsite(P)`, `set_nsite!(P, n)` | before each update | give or set the number of sites of the update: `2`, `1`, or `0` in the backward steps of single-site and dynamic TDVP |
| `length(P)`, `copy(P)` | when a `StateEnvs` is built or copied | give the number of sites, and copy |
| `noiseterm(P, phi, ortho)` | in DMRG with noise | return the noise term (optional) |
| [`applyH(P, phi)`](@ref applyH(::ProjMPO, ::MPS)) | in the Global Subspace Expansion | return $H\vert\phi\rangle$ for a whole MPS (optional) |

These functions belong to ITensors, ITensorMPS and TenNetLib.jl. A new environment imports
them and adds methods for its own type. The example below is an environment for $H + c$,
where $c$ is a constant. It wraps the environment of $H$, passes every function on to it, and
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

`applyH` returns $H|\phi\rangle$ without the shift. This is enough for the Global Subspace
Expansion, since $H$ and $H + c$ span the same Krylov space.

The new environment is used like the built-in ones. In the example below, `H` is an MPO,
`psi0` an initial MPS and `params` a `DMRGParams`, as in the tutorial
[ground states with DMRG](../mps/tutorial_dmrg.md). `psi_gs` is a ground state, as in
[finding excited states](../mps/howto.md#Finding-excited-states):

```julia
PH = ProjMPO(H)
P = ShiftedEnv(PH, 2.0)

# DMRG
sysenv = StateEnvs(psi0, P)
swdata = dmrg!(sysenv, params, 2)

# DMRG with penalty states
sysenv = StateEnvs(psi0, P, [psi_gs]; weight = 10.0)
swdata = dmrg!(sysenv, params, 2)

# time evolution
sysenv = StateEnvs(psi0, P)
engine = TDVPEngine(sysenv)
```

### Loop-free tensor networks

A new environment of a loop-free network is a subtype of [`AbstractLFTNProjEnv`](@ref). The
algorithms call the following functions on it:

| Function | Called | What it must do |
|:---------|:-------|:-----|
| `position!(P, psi, node)` | before each update at `node`, with the orthogonality center of `psi` already there | compute the environments needed at `node` |
| `product(P, psi, v)` | many times in each update | return $H_{\mathrm{eff}}\, v$ at the orthogonality center of `psi` |
| `invalidate_env!(P, link)` | after the tensors on one side of `link` change | discard the environments of `link` |
| `invalidate_env!(P)` | when a `StateEnvs` is built, by `updateH!` and `krylov_extend!`, with `recalc_env = true` in `move_center!`, and when the network has no orthogonality center | discard all the environments |
| `copy(P)` | when a `StateEnvs` is built or copied | copy |
| [`applyH(P, phi)`](@ref applyH(::ProjLFTNO, ::AbstractLFTN)) | in the Global Subspace Expansion | return $H\vert\phi\rangle$ for a whole network (optional) |

Time evolution needs nothing more: the backward steps of TDVP use `product`. Here is the
shifted Hamiltonian of the MPS example, written for a loop-free network:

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

# Optional: Global Subspace Expansion, which calls applyH with maxdim and cutoff only
applyH(P::ShiftedTreeEnv, phi::AbstractLFTN; kwargs...) =
    applyH(P.PH, phi; kwargs...)
```

In the example below, `ShiftedTreeEnv` wraps the environment of `H`, a `BTTNO` or an
`LFTNO`. `psi0` and `params` are those of the tutorial
[DMRG on a binary tree](../lftn/tutorial_dmrg.md):

```julia
PH = ProjLFTNO(psi0, H)
P = ShiftedTreeEnv(PH, 2.0)

# DMRG
sysenv = StateEnvs(psi0, P)
swdata = dmrg!(sysenv, params)

# time evolution
sysenv = StateEnvs(psi0, P)
engine = TDVPEngine(sysenv)
```

## A solver of your own

The sweeps and the local updates take the solver of the local problems as an argument:
`fullsweep!` and `update_position!` of MPS and of loop-free networks, and
`dynamic_fullsweep!` of MPS. A function of your own can therefore take the place of the
built-in [`eig_solver`](@ref) and [`exp_solver`](@ref). `dmrg!`, `dmrg1`, `dmrg2` and
`tdvpsweep!` always use the built-in ones (see
[the built-in solvers](../start/settings.md#The-built-in-solvers)).

### The signature

A solver is called as

```julia
energy, phi = solver(env, phi0, time_step; kwargs...)
```

where
 - `env` is the [`StateEnvs`](@ref), with its environments prepared for the update. `env(v)`
   applies the effective Hamiltonian to a tensor `v`;
 - `phi0` is the current tensor at the place of the update, used as the starting vector;
 - `time_step` is `nothing` for DMRG. For TDVP, it is the time step, with the opposite sign
   (`-time_step`) in the backward steps;
 - `kwargs` are all the options given to the function that called the solver.

The solver returns the energy and the new tensor. A solver for time evolution can return
`NaN` as the energy.

### An eigensolver of your own

A user-defined solver is passed to
[`fullsweep!`](@ref fullsweep!(::StateEnvs{<:ProjEnv}, ::Any, ::Int, ::SweepData)) or to
[`update_position!`](@ref update_position!(::StateEnvs{<:ProjEnv}, ::Any, ::Int, ::Int, ::String)).
Its options are not checked, so it can define its own.

The example below is a Lanczos eigensolver, written with `eigsolve` of KrylovKit. It reads
its Krylov dimension from the option `my_krylovdim`. `H` and `psi0` are those of the tutorial
[ground states with DMRG](../mps/tutorial_dmrg.md). KrylovKit is a dependency of TenNetLib.jl,
but `using KrylovKit` works only after you add it to your own environment
(`pkg> add KrylovKit`).

```julia
using KrylovKit

function lanczos_solver(env, phi0, time_step; kwargs...)
    krylovdim = get(kwargs, :my_krylovdim, 10)

    # lowest eigenvalue (:SR, smallest real part) of the effective Hamiltonian env
    vals, vecs, info = eigsolve(env, phi0, 1, :SR; ishermitian = true,
                                krylovdim = krylovdim, tol = 1e-12)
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
link. A solver for time evolution must therefore use `env` only through `env(v)`.

## Threaded loops in your own code

The macro [`@threaded_loop`](@ref) runs a `for` loop in parallel when `using_threaded_loop()`
is `true` and Julia runs with more than one thread. Otherwise, it runs the loop serially (see
[threads over terms](../start/settings.md#Threads-over-terms)). As in the loops of the library,
the other kinds of threading are switched off inside it. Results written to separate entries
of an array need no protection. Results added to one shared variable must be added under a
lock (see the docstring of `@threaded_loop`).

For example, this loop computes in parallel the energies of the `states` found in
[finding excited states](../mps/howto.md#Finding-excited-states):

```julia
nstates = length(states)
Es = zeros(nstates)

@threaded_loop for k = 1 : nstates
    Es[k] = real(inner(states[k]', H, states[k]))
end
```

## How the options are passed and checked

Options are named arguments. The high-level functions and the drivers pass them down through
`kwargs...` to the sweeps, the local updates and the solver. Each function reads the options
it uses, with their defaults, at its top.

With the built-in solvers, every option is checked against the set of known options of its
kind of state. These sets are defined in `src/base/solver.jl`. An unknown option, such as a
misspelled one, raises an error instead of being ignored. A new option must therefore be added
to its set there. With a user-defined solver, the options are not checked, so that the solver
can have options of its own. Only the options of another function still raise an error, such
as those of `krylov_extend!` given to `fullsweep!`.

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
| `docs/` | this documentation; `docs/figures/make_figures.jl` makes its figures, from the TikZ files in `docs/figures/src` and from the functions of the library |
| `examples/` | the scripts of the tutorials |
