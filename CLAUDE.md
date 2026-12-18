# TenNetLib.jl

Tensor-network library for quantum many-body problems, built on ITensors.jl and
ITensorMPS.jl. Registered Julia package (Julia 1.10+).

- **MPS**: one-/two-site DMRG, excited states, TDVP (one-site, two-site, dynamic),
  Global Subspace Expansion (GSE).
- **TTN**: variational ground and excited states on any loop-free graph.
- **Planned** (in priority order): augmented TTN, iDMRG/VUMPS, PEPS, time evolution
  with PEPS/TTN.

Current goal: first improve the existing code, then expand it.

## Commands

```
julia --project=. -e 'using Pkg; Pkg.test()'   # full test suite
julia --project=. test/test_TTN.jl             # one test file
julia --project=docs docs/make.jl              # build docs
```

The tests are smoke tests: they run DMRG/TDVP/TTN on a 12-site Heisenberg chain but
contain no `@test` assertions. A passing suite only means nothing threw, so check
numbers explicitly (e.g. against exact diagonalisation or ITensorMPS `dmrg`).

## Layout

| Path | Contents |
|---|---|
| `src/TenNetLib.jl` | Imports and `include` order (order matters) |
| `src/export.jl` | All exports, grouped by file |
| `src/base/` | `OpStrings`, `CouplingModel`, Jordan-Wigner (`bosonize`), `Graph`, KrylovKit solvers, global settings |
| `src/mps/` | Projected environments (`proj*.jl`), `StateEnvs`, updates, sweeps, DMRG, TDVP, measurements |
| `src/ttn/` | `TTN`, generators, link environments, `StateEnvsTTN`, updates, sweeps, optimisation, measurements |
| `docs/src/` | Documenter pages; `index.md` is a copy of `README.md` |
| `claude/` | Markdown instruction files for different agents |

## Architecture

Both halves use the same layers, and each layer is public:

| Layer | MPS | TTN |
|---|---|---|
| State + environments | `StateEnvs` | `StateEnvsTTN` |
| Local update | `update_position!` | `update_position!`, `subspace_expand!` |
| Sweep | `fullsweep!`, `dynamic_fullsweep!` | `fullsweep!` |
| Driver | `dmrg!`, `tdvpsweep!` | `optimize!` |
| High level | `dmrg1`, `dmrg2` | `optimize` |

Options pass down through `kwargs...` from driver to solver (`solver_*` names go to
KrylovKit).

**Hamiltonians.** MPS code accepts `MPO`, `Vector{MPO}` or `CouplingModel`; TTN code
accepts only `CouplingModel`. Excited states add a penalty `weight` times projectors
onto given states.

**MPS environments.** `ProjEnv` is the union of ITensorMPS's `AbstractProjMPO` and
`AbstractProjEnv` (`src/mps/projenv.jl`, whose docstring lists the functions a new
environment must define). `StateEnvs` and `TDVPEngine` accept any `ProjEnv`, including
user-defined ones. `ProjPenalty{T}` adds the penalty states to any environment; the old
names `ProjMPO_MPS2`, `ProjMPOSum_MPS` and `ProjCouplingModel_MPS` are aliases.

**`CouplingModel`.** `terms[n]` is a `Dict{id => ITensor}` for site `n`. Tensors with
the same id on different sites form one term, joined by `"OpLink"` indices.
Environments use the same id scheme; completed terms are summed into one tensor with
a new id.

**TTN.** Nodes are `(ll, nn)::Int2` (layer, position). Physical site `n` is treated as
node `(0, n)` in links. `LinkTypeTTN` is unordered. All tensors have zero flux; the
symmetry sector is fixed by a dummy index tagged `"QN"` on one node.

## Conventions

- A full sweep is left-to-right plus right-to-left. `ortho = "left"` means sweeping
  left-to-right.
- `tdvpsweep!(engine, time_step)` applies $e^{\mathrm{time\_step}\, H}$, so real time
  needs `-im * dt`. Each half sweep uses half the step.
- Noise cannot be combined with `reverse_step` (TDVP).
- GSE (`krylov_extend!`) works for every environment that defines `applyH` (all the inbuilt
  ones do). The dynamic TDVP schedule (`nsite = "dynamic"`) runs GSE plus a one-site sweep with
  `cutoff = 0` at the first and every `extendat`th sweep, then chooses one-site or two-site per bond
  from the two-site projection error (`dynamic_threshold`).
- `measure`, `entropy` and `bond_spectrum` move the orthogonality centre of the state
  they are given. Use `getpsi(sysenv)`, not `sysenv.psi`, if sweeps will continue.
- To move the orthogonality centre inside a `StateEnvs`, use `move_center!(sysenv, pos)`,
  not `orthogonalize!`: it also discards the outdated environments. After any other change
  to `sysenv.psi`, call `move_center!(sysenv, pos; recalcEnv = true)`.
- `updateH!` always recalculates all environments. `recalcEnv = false` is deprecated there
  and has no effect.
- MPS code finds link indices by their connections (`commonind`, `_mps_links`), not by the
  `"Link"` tag. Keep it that way.
- Index tags carry meaning: `"Site"`, `"Link"`, `"OpLink"`, `"QN"`.
- Threading over terms is off by default (`using_threaded_loop(true)`). Use
  `@threaded_loop`, which disables BLAS, Strided and block-sparse threading inside the
  loop, and take a lock when accumulating results.
- `TenNetLib.dmrg` is not exported (it would clash with ITensorMPS): qualify it.
- If a function name already exists in Base, ITensors or ITensorMPS, add methods to that
  function (as for `product`, `entropy`, `add!`) instead of defining a new one.

## Coding style (must be followed)

New and edited code must look like the author's existing code. Read the neighbouring
functions first and copy their style. Do not run an auto-formatter or restyle code you
are not otherwise changing.

- **Layout**: 4-space indentation. A full-width `####...` line separates functions.
  Continuation lines align with the opening parenthesis, usually one argument per line.
- **Names**: `CamelCase` types, `snake_case` functions, `!` for mutating functions, `_`
  prefix for internal helpers, and a `TTN` suffix for TTN versions of MPS types.
- **Types**: annotate arguments, and annotate return types where practical
  (`)::Vector{ITensor} where T`).
- **Loops**: `for ii = 1 : N`, with spaces around `:`; `ii`, `jj`, `ll`, `nn` as counters.
- **Short forms**: `f(x) = ...` for one-liners; `cond && (x = y)` for short conditionals.
- **Options**: mid-level functions take `kwargs...` and read them at the top with a type
  and default, e.g. `maxdim::Int = get(kwargs, :maxdim, typemax(Int))`.
- **Errors**: ``error("`function_name()`: What went wrong !!")``.
- **Docstrings**: indented signature (`    function name(...)`), short description, then
  `#### Arguments:`, `#### Named arguments and their default values:`,
  `#### Return values:` and `#### Example:` as needed. List items look like
  `` - `name::Type = default`: Meaning.``

## When changing code

- Follow the coding style below.
- New public function: add it to `src/export.jl` and to a page in `docs/src/`. The
  `@docs` blocks list full signatures, so update them when a signature changes.
- New option passed through `kwargs...` in MPS code: add it to `_mps_options` in
  `src/base/solver.jl`, otherwise the inbuilt solvers reject it as unknown.
- Keep `README.md` and `docs/src/index.md` identical.
- Cover both QN-conserving and dense tensors, and both real and complex ones.
- The code relies on names that may be internal to ITensors/ITensorMPS (`QNBlocks`,
  `OneITensor`, `AbstractProjMPO`, `default_sequence`, `check_hascommoninds`, ...).
  Check the installed source before using or changing these, and keep `[compat]` in
  `Project.toml` accurate.
- Do not break the public API without asking.
