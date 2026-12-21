# Getting started

This page goes through a first calculation, lists the forms of the Hamiltonian, and states
the conventions of the library and of its figures.

## Loading the packages

TenNetLib.jl is installed together with ITensors.jl and ITensorMPS.jl, as shown on the
[home page](index.md). All three packages are loaded at the start of a script:

```julia
using ITensors, ITensorMPS, TenNetLib
```

TenNetLib.jl uses the types of ITensors.jl and ITensorMPS.jl directly. Site indices are made with
`siteinds`, quantum numbers are `QN`s, and matrix product states and operators are the `MPS`
and `MPO` of ITensorMPS. An `MPS`, `MPO` or `ITensor` returned by TenNetLib.jl can therefore be
passed to any function of ITensors.jl and ITensorMPS.jl, and the other way round. The loop-free
tensor networks and their operators are types of TenNetLib.jl.

## A first calculation

We compute the ground state of the Heisenberg chain of $N$ spins $1/2$,
```math
H = \sum_{j=1}^{N-1} \vec{S}_j \cdot \vec{S}_{j+1}
  = \sum_{j=1}^{N-1} \left[ S^z_j S^z_{j+1} + \tfrac{1}{2} \left( S^+_j S^-_{j+1} + S^-_j S^+_{j+1} \right) \right] .
```

The Hamiltonian is written as an [`OpStrings`](base/opstrings.md), a sum of terms. Each term is
a coefficient followed by operators and the sites they act on:

```julia
N = 32
sites = siteinds("S=1/2", N; conserve_qns = true)

os = OpStrings()
for j = 1 : N - 1
    os += 1.0, "Sz" => j, "Sz" => j + 1
    os += 0.5, "S+" => j, "S-" => j + 1
    os += 0.5, "S-" => j, "S+" => j + 1
end
```

The operator names are those that ITensors defines for the site type, here `"S=1/2"`. The
`OpStrings` is then converted to the form that the algorithm needs. For an MPS, this is an
`MPO`:

```julia
H = MPO(os, sites)
```

Two-site DMRG starts from a random MPS in the sector of total $S^z = 0$, and runs three
stages of five sweeps each, with the bond dimension raised from stage to stage:

```julia
neel = [isodd(n) ? "Up" : "Dn" for n = 1 : N]
psi0 = random_mps(sites, neel; linkdims = 4)

params = DMRGParams(; maxdim = [32, 64, 128], nsweeps = [5, 5, 5], cutoff = 1e-12)
energy, psi = dmrg2(psi0, H, params)
```

`psi` is an `MPS` of ITensorMPS, and can be measured with the functions of TenNetLib.jl or of
ITensorMPS:

```julia
sz = measure(Float64, psi, "Sz")
czz = measure(Float64, psi, ["Sz" => 1, "Sz" => N])
```

## Forms of the Hamiltonian

The same `OpStrings` also gives the Hamiltonian in the other forms the library uses: a
`CouplingModel`, which keeps the terms apart, and the operators `BTTNO` and `LFTNO` of
loop-free networks. [Writing Hamiltonians](howto/operators.md#Which-form-to-use) compares them.

## Conventions

 - Options of the algorithms are named arguments. They are passed down from the top-level
   functions to the lowest ones, so that, for example, the options of the eigensolver can be
   given to `dmrg2`. With the built-in solvers, an unknown option, such as a misspelled one,
   raises an error.
 - `outputlevel = 1` (the default) prints a summary after each sweep, `outputlevel = 2` after
   each local update, and `outputlevel = 0` prints nothing.
 - A sweep of an MPS goes from left to right and back. A sweep of a loop-free network goes
   along a path through all nodes and back.
 - [`tdvpsweep!(engine, time_step)`](@ref tdvpsweep!(::TDVPEngine{<:ProjEnv}, ::Union{Float64, ComplexF64}))
   applies $e^{\tau H}$, where $\tau$ is `time_step`. A real-time step `dt` is therefore
   `time_step = -im * dt`, and an imaginary-time step $\beta$ is `time_step` $= -\beta$. The
   `engine` is a [`TDVPEngine`](@ref), which holds the state during the evolution.
 - The conversion of an `OpStrings` (to an `MPO`, a `CouplingModel`, a `BTTNO` or an `LFTNO`)
   and `measure` add the Jordan-Wigner strings of fermionic operators. Gates are applied as
   they are given.
 - A [`StateEnvs`](@ref) holds a state together with its environments, and is updated in place
   by the sweeps; it is called `sysenv` in this documentation. `getpsi(sysenv)` returns a
   shallow copy of its state. `sysenv.psi` is the state itself, and must not be changed
   without updating the environments; see [Environments](advanced/environments.md).

## Diagrams

The figures of this documentation draw tensors as shapes and indices as lines. A line between
two shapes is an index that the two tensors share and that is summed over.

![Legend of the diagrams](assets/figures/legend.svg)
*The shapes and lines used in the figures.*

A state is drawn with its physical legs pointing down. In a figure of
$\langle\psi|H|\psi\rangle$, the state $|\psi\rangle$ is on top, the operator $H$ in the
middle, and $\langle\psi|$ at the bottom.

## Where to go next

 - `dmrg2` runs the whole calculation with one call. The same calculation can also be written
   step by step, down to the update of a single site, and continued with other parameters;
   see [Layers of abstraction](advanced/layers.md).
 - The tutorials go through complete calculations: [DMRG with MPS](tutorials/dmrg.md),
   [time evolution with TDVP](tutorials/tdvp.md),
   [building loop-free networks](tutorials/lftn_networks.md),
   [DMRG on loop-free networks](tutorials/lftn_dmrg.md),
   [time evolution on loop-free networks](tutorials/lftn_tdvp.md) and
   [fermions](tutorials/fermions.md).
 - The how-to guides answer single questions, one per section, once you know the basics:
   [choosing the parameters](howto/parameters.md), [writing Hamiltonians](howto/operators.md),
   [tasks with MPS](howto/mps.md) and [tasks with loop-free networks](howto/lftn.md).
 - The advanced topics explain how the library works inside: the
   [layers of abstraction](advanced/layers.md),
   [MPS and loop-free networks side by side](advanced/side_by_side.md),
   [environments](advanced/environments.md),
   [sweeps of loop-free networks](advanced/lftn_sweeps.md),
   [operators and their application](advanced/operators.md), [solvers](advanced/solvers.md)
   and [threads](advanced/threads.md).
 - [Clifford-augmented MPS](camps/overview.md), an experimental feature, have their own
   section, with an overview, two tutorials and how-to guides.

**Next:** [DMRG with MPS](tutorials/dmrg.md).
