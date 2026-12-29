# First steps

Read this page first. It runs a first calculation and presents the four kinds of states of the
library. It also lists the conventions that the other pages assume, including those of the
figures.

## Loading the packages

TenNetLib.jl is installed together with ITensors.jl and ITensorMPS.jl, as shown on the
[home page](../index.md). Load all three packages at the start of a session or script:

```julia
using ITensors, ITensorMPS, TenNetLib
```

TenNetLib.jl uses the types of ITensors.jl and ITensorMPS.jl directly:
 - site indices are made with `siteinds`;
 - quantum numbers are `QN`s;
 - matrix product states and operators are the `MPS` and `MPO` of ITensorMPS.

An `MPS`, `MPO` or `ITensor` returned by TenNetLib.jl can therefore be passed to any function
of ITensors.jl and ITensorMPS.jl, and the other way round. TenNetLib.jl defines its own types
for the loop-free tensor networks, the Clifford circuits and the infinite MPS, and for their
operators.

## A first calculation

We compute the ground state of the Heisenberg chain of $N$ spins $1/2$,
```math
H = \sum_{j=1}^{N-1} \vec{S}_j \cdot \vec{S}_{j+1}
  = \sum_{j=1}^{N-1} \left[ S^z_j S^z_{j+1} + \tfrac{1}{2} \left( S^+_j S^-_{j+1} + S^-_j S^+_{j+1} \right) \right] .
```

With `conserve_qns = true`, the site indices carry the quantum number $S^z$, and DMRG stays in
the symmetry sector of the initial state:

```julia
N = 32
sites = siteinds("S=1/2", N; conserve_qns = true)
```

The Hamiltonian is written as an [`OpStrings`](../base/opstrings.md), a sum of terms. Each
term is a coefficient followed by operators and the sites they act on. The operator names are
those that ITensors defines for the site type, here `"S=1/2"`:

```julia
os = OpStrings()
for j = 1 : N - 1
    os += 1.0, "Sz" => j, "Sz" => j + 1
    os += 0.5, "S+" => j, "S-" => j + 1
    os += 0.5, "S-" => j, "S+" => j + 1
end
```

The `OpStrings` is then converted to the form that the algorithm needs. For an MPS, this is
an `MPO`:

```julia
H = MPO(os, sites)
```

DMRG needs an initial state. Here it is a random MPS, built around the Néel state so that it
lies in the symmetry sector of total $S^z = 0$:

```julia
neel = [isodd(n) ? "Up" : "Dn" for n = 1 : N]
psi0 = random_mps(sites, neel; linkdims = 4)
```

[`DMRGParams`](@ref) sets three stages of five sweeps each, with the bond dimension raised from
stage to stage. [`dmrg2`](@ref dmrg2(::MPS, ::MPO, ::DMRGParams)) runs two-site DMRG and
returns the energy and the final state:

```julia
params = DMRGParams(; maxdim = [32, 64, 128],
                    nsweeps = [5, 5, 5],
                    cutoff = 1e-12)

energy, psi = dmrg2(psi0, H, params)
```

`psi` is an `MPS` of ITensorMPS, so it can be measured with the functions of TenNetLib.jl or
of ITensorMPS:

```julia
sz = measure(Float64, psi, "Sz")                     # <Sz_j> for every j
czz = measure(Float64, psi, ["Sz" => 1, "Sz" => N])  # <Sz_1 Sz_N>
```

The tutorial [ground states with DMRG](../mps/tutorial_dmrg.md) goes through the same
calculation in more detail.

## Four kinds of states

The library works with four kinds of states, and each has its own section in this
documentation:

| Kind of state | Types | Algorithms |
|:--|:--|:--|
| [Finite MPS](../mps/overview.md) | `MPS` of ITensorMPS | DMRG, excited states, TDVP, Global Subspace Expansion |
| [Loop-free networks](../lftn/overview.md) | [`BTTN`](@ref), [`LFTN`](@ref) | DMRG, excited states, TDVP, Global Subspace Expansion, gates |
| [Clifford-augmented MPS](../camps/overview.md) | an `MPS` and a [`CliffordCircuit`](@ref) | CA-DMRG, time evolution that moves entanglement into the circuit |
| [Infinite MPS](../ucmps/overview.md) | [`UnitCellMPS`](@ref) | VUMPS, infinite DMRG |

All four take their Hamiltonian from an `OpStrings` written as above, converted to the form
that the algorithm needs (see [Writing Hamiltonians](hamiltonians.md)). For all four, DMRG
runs in stages set by a [`DMRGParams`](@ref), and VUMPS has its own schedule (see
[Choosing the parameters](parameters.md)).

## Conventions

 - **Code**: the snippets of this documentation are written for the REPL. In a script file, put
   the code inside `let ... end`, as the complete programs of the tutorials do. Otherwise, a
   loop that adds terms to `os` raises an `UndefVarError`.
 - **Options**: all options are named arguments. They are passed down from the top-level
   functions to the lowest ones. For example, the options of the eigensolver can be given to
   `dmrg2`. With the built-in solvers, an unknown option, such as a misspelled one, raises an
   error.
 - **Output**: `outputlevel = 1` (the default) prints a summary after each sweep,
   `outputlevel = 2` also prints each local update, and `outputlevel = 0` prints nothing.
 - **Sweeps**: a sweep of an MPS goes from left to right and back. A sweep of a loop-free
   network goes along a path through all nodes and back.
 - **Time steps**: a [`TDVPEngine`](@ref) holds the state during a time evolution.
   [`tdvpsweep!(engine, time_step)`](@ref tdvpsweep!(::TDVPEngine{<:ProjEnv}, ::Union{Float64, ComplexF64}))
   applies $e^{\tau H}$, where $\tau$ is `time_step`. A real-time step `dt` is therefore
   `time_step = -im * dt`, and an imaginary-time step $\beta$ is $\tau = -\beta$.
 - **Fermions**: the conversion of an `OpStrings` to an `MPO`, a `CouplingModel`, a `BTTNO`,
   an `LFTNO` or a `UnitCellMPO` adds the Jordan-Wigner strings of fermionic operators, and so
   does `measure`. Gates are applied as they are given.
 - **State and environments**: a [`StateEnvs`](@ref) holds a state together with its
   environments, the contracted parts of $\langle\psi|H|\psi\rangle$ around the place of an
   update. The sweeps update it in place. It is called `sysenv` in this documentation.
   `getpsi(sysenv)` returns a shallow copy of its state. `sysenv.psi` is the state itself. It
   must not be changed without updating the environments (see
   [Keeping the environments valid](../mps/advanced.md#Keeping-the-environments-valid)).

## Diagrams

The figures of this documentation draw tensors as shapes and indices as lines. A line between
two shapes is an index that the two tensors share and that is summed over.

![Legend of the diagrams](../assets/figures/legend.svg)
*The shapes and lines used in the figures.*

A state is drawn with its physical legs pointing down. In a figure of
$\langle\psi|H|\psi\rangle$, the state $|\psi\rangle$ is on top, the operator $H$ in the
middle, and $\langle\psi|$ at the bottom.

## Where to go next

 - The other pages of Getting started cover what the four kinds of states share:
   [writing Hamiltonians](hamiltonians.md), [choosing the parameters](parameters.md), and
   [solvers and global settings](settings.md). Read them now, or come back to them when you
   need them.
 - Each kind of state has its own section, with an overview, tutorials, how-to guides and a
   page on how it works: [finite MPS](../mps/overview.md),
   [loop-free networks](../lftn/overview.md),
   [Clifford-augmented MPS](../camps/overview.md) and [infinite MPS](../ucmps/overview.md).
 - [Troubleshooting](../troubleshooting.md) lists the common problems and every error message.

**Next:** [Finite MPS](../mps/overview.md).
