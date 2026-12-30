<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/titaschanda/TenNetLib.jl/main/docs/src/assets/logo-dark.png">
    <img alt="TenNetLib.jl" src="https://raw.githubusercontent.com/titaschanda/TenNetLib.jl/main/docs/src/assets/logo.png" width="340">
  </picture>
</p>

<h1 align="center">TenNetLib.jl</h1>

<p align="center">
  <a href="https://github.com/titaschanda/TenNetLib.jl/actions/workflows/CI.yml?query=branch%3Amain"><img alt="Build status" src="https://github.com/titaschanda/TenNetLib.jl/actions/workflows/CI.yml/badge.svg?branch=main"></a>
  <a href="https://titaschanda.github.io/TenNetLib.jl/dev/"><img alt="Documentation" src="https://img.shields.io/badge/docs-dev-blue.svg"></a>
  <a href="https://github.com/titaschanda/TenNetLib.jl/blob/main/LICENSE"><img alt="License" src="https://img.shields.io/github/license/titaschanda/TenNetLib.jl"></a>
</p>

Tensor network algorithms for quantum many-body problems in Julia. TenNetLib.jl works with
four kinds of states: finite matrix product states (MPS), loop-free networks (tensor networks
on any graph without loops), Clifford-augmented MPS (an MPS together with a circuit of
Clifford gates), and infinite MPS. It is built on
[ITensors.jl](https://github.com/ITensor/ITensors.jl) and
[ITensorMPS.jl](https://github.com/ITensor/ITensorMPS.jl), and works directly with their
tensors, site indices and matrix product states.

## Installation

TenNetLib.jl is registered in the Julia General Registry and requires Julia 1.10 or later.
Install it together with ITensors.jl and ITensorMPS.jl:

```
julia> ]
pkg> add ITensors ITensorMPS TenNetLib
```

## Features

### Finite MPS (`MPS`)

- **[Ground and excited states](https://titaschanda.github.io/TenNetLib.jl/dev/mps/tutorial_dmrg/)**:
  two-site (`dmrg2`) and single-site (`dmrg1`) DMRG, with noise and Global Subspace Expansion
  to leave local minima, and penalty states for excited states.
- **[Time evolution](https://titaschanda.github.io/TenNetLib.jl/dev/mps/tutorial_tdvp/)**:
  TDVP in real and imaginary time, with two-site, single-site and dynamic updates
  (single-site or two-site chosen bond by bond), and time-dependent Hamiltonians.
- **[Measurements](https://titaschanda.github.io/TenNetLib.jl/dev/mps/howto/)**: expectation
  values of products of operators, correlation functions, entanglement entropies, and
  entanglement spectra resolved by symmetry sector.

### Loop-free networks (`LFTN`, `BTTN`)

Tensor networks on **[any graph without loops](https://titaschanda.github.io/TenNetLib.jl/dev/lftn/overview/)**:
binary trees, fork tensor networks, stars, chains, or a graph built node by node, with
physical sites on any node. The layered binary tree has its own types: `BTTN` for the state
and `BTTNO` for its operator. The library builds the tree from the number of sites.

- **[Building networks](https://titaschanda.github.io/TenNetLib.jl/dev/lftn/tutorial_networks/)**:
  from the graphs of the library or from your own. `draw_network` draws them as images in
  Jupyter, Pluto and VS Code.
- **[Ground and excited states](https://titaschanda.github.io/TenNetLib.jl/dev/lftn/tutorial_dmrg/)**:
  DMRG with subspace expansion, penalty states, and Global Subspace Expansion.
- **[Time evolution](https://titaschanda.github.io/TenNetLib.jl/dev/lftn/tutorial_tdvp/)**:
  single-site TDVP, with Global Subspace Expansion to enlarge the links.
- **[Operators and gates](https://titaschanda.github.io/TenNetLib.jl/dev/lftn/howto/)**:
  operators with the structure of the network (`LFTNO`, `BTTNO`), gates and operators applied
  with `apply`, and sums of networks.
- **[Measurements](https://titaschanda.github.io/TenNetLib.jl/dev/lftn/tutorial_dmrg/#Measuring-the-ground-state)**:
  expectation values, and the entanglement across any link.

### Clifford-augmented MPS (`MPS` and `CliffordCircuit`, experimental)

**[An MPS together with a circuit of Clifford gates](https://titaschanda.github.io/TenNetLib.jl/dev/camps/overview/)**.
The circuit carries part of the entanglement, so that the MPS needs a smaller bond dimension.

- **[Ground states](https://titaschanda.github.io/TenNetLib.jl/dev/camps/tutorial_dmrg/)**:
  Clifford-augmented DMRG (`clifford_dmrg`).
- **[Time evolution](https://titaschanda.github.io/TenNetLib.jl/dev/camps/tutorial_tdvp/)**:
  TDVP that moves entanglement into the circuit (`CliffordTDVPEngine`).
- **[Measurements and operators](https://titaschanda.github.io/TenNetLib.jl/dev/camps/howto/)**:
  expectation values, operators applied to the state, and overlaps, all computed through the
  circuit.

### Infinite MPS (`UnitCellMPS`)

**[Infinite MPS with a unit cell of any size](https://titaschanda.github.io/TenNetLib.jl/dev/ucmps/overview/)**,
in the thermodynamic limit.

- **[Ground states](https://titaschanda.github.io/TenNetLib.jl/dev/ucmps/tutorial_vumps/)**:
  VUMPS (`vumps`) and infinite DMRG (`idmrg1`, `idmrg2`), for cells of two sites or more,
  with quantum numbers and a charge per cell.
- **[Hamiltonians](https://titaschanda.github.io/TenNetLib.jl/dev/start/hamiltonians/#Writing-the-Hamiltonian-of-an-infinite-MPS)**:
  the infinite MPO `UnitCellMPO`, built from `OpStrings`.
- **[Measurements](https://titaschanda.github.io/TenNetLib.jl/dev/ucmps/howto/#Measuring-through-a-window)**:
  expectation values, entanglement, correlation lengths and overlaps per cell.

### Shared by all kinds of states

- **[Hamiltonians](https://titaschanda.github.io/TenNetLib.jl/dev/start/hamiltonians/)**:
  written once, as `OpStrings`, and converted to an `MPO`, a `CouplingModel`, an
  `LFTNO`/`BTTNO` or a `UnitCellMPO`.
- **[Fermions](https://titaschanda.github.io/TenNetLib.jl/dev/mps/tutorial_fermions/)**: the
  Jordan-Wigner strings are added automatically. This works for every kind of state except
  Clifford-augmented MPS, which take only spins $`1/2`$ and qubits.
- **[Quantum numbers](https://titaschanda.github.io/TenNetLib.jl/dev/start/first_steps/#A-first-calculation)**:
  every algorithm works with QN-conserving site indices.
- **[Layers of abstraction](https://titaschanda.github.io/TenNetLib.jl/dev/mps/advanced/)**:
  from one function call down to a single local update, with environments and solvers of
  your own.

## Examples

Each example below finds the ground state of the Heisenberg chain with one kind of state.
All four are complete programs once the packages are loaded with
`using ITensors, ITensorMPS, TenNetLib`, as in the first one.

### Finite MPS

The ground state of the Heisenberg chain of $`N`$ spins $`1/2`$, by two-site DMRG:

```julia
using ITensors, ITensorMPS, TenNetLib

let
    N = 32
    sites = siteinds("S=1/2", N; conserve_qns = true)

    os = OpStrings()
    for j = 1 : N - 1
        os += 1.0, "Sz" => j, "Sz" => j + 1
        os += 0.5, "S+" => j, "S-" => j + 1
        os += 0.5, "S-" => j, "S+" => j + 1
    end

    H = MPO(os, sites)

    neel = [isodd(n) ? "Up" : "Dn" for n = 1 : N]
    psi0 = random_mps(sites, neel; linkdims = 4)

    params = DMRGParams(; maxdim = [32, 64, 128],
                        nsweeps = [5, 5, 5],
                        cutoff = 1e-12)

    energy, psi = dmrg2(psi0, H, params)
end
```

### Loop-free networks

The same chain, now on a binary tree tensor network. Only the initial state, the operator and
the parameters change. `dmrg1` runs single-site DMRG, which grows the links by subspace
expansion while the noise is on:

```julia
let
    N = 32
    sites = siteinds("S=1/2", N; conserve_qns = true)

    os = OpStrings()
    for j = 1 : N - 1
        os += 1.0, "Sz" => j, "Sz" => j + 1
        os += 0.5, "S+" => j, "S-" => j + 1
        os += 0.5, "S-" => j, "S+" => j + 1
    end

    psi0 = random_bttn(sites; linkdims = 32, qn = QN("Sz", 0))

    H = BTTNO(os, psi0)

    params = DMRGParams(; maxdim = [32, 64, 128],
                        nsweeps = [5, 5, 5],
                        cutoff = 1e-12,
                        noise = [1e-3, 1e-5, 1e-5],
                        noisedecay = 2.0,
                        disable_noise_after = [4, 4, 3])

    energy, psi = dmrg1(psi0, H, params)
end
```

### Clifford-augmented MPS

Some of the entanglement of a quantum state is of a simple kind: the kind a circuit of
Clifford gates creates. A Clifford-augmented MPS (CAMPS) keeps that part in a circuit
$`C`$ of two-site Clifford gates, and the rest in an MPS $`|\phi\rangle`$:
$`|\Psi\rangle = C^\dagger |\phi\rangle`$. Clifford gates turn Pauli strings into Pauli
strings, so every operator can be moved through the circuit exactly. All calculations are
therefore done with the MPS part, which needs a smaller bond dimension than an MPS of the
state itself. The feature is still experimental. For the Heisenberg chain:

```julia
let
    N = 32
    # no quantum numbers: every Clifford gate can be used
    sites = siteinds("S=1/2", N)

    os = OpStrings()
    for j = 1 : N - 1
        os += 1.0, "Sz" => j, "Sz" => j + 1
        os += 0.5, "S+" => j, "S-" => j + 1
        os += 0.5, "S-" => j, "S+" => j + 1
    end

    psi0 = random_mps(sites; linkdims = 4)

    params = DMRGParams(; maxdim = [32, 64, 128],
                        nsweeps = [5, 5, 5],
                        cutoff = 1e-12)

    energy, phi, circuit = clifford_dmrg(psi0, os, params; clifford_startdim = 32)

    sz = measure(Float64, circuit, phi, "Sz")  # measured through the circuit
end
```

### Infinite MPS

An infinite MPS repeats the tensors of a unit cell of $`L`$ sites along an infinite chain. It
describes the ground state of a translation-invariant chain directly in the thermodynamic
limit. Every quantity per site is computed exactly for this state. The only approximation is
the bond dimension. TenNetLib.jl finds such ground states with VUMPS and with infinite DMRG.
The terms of the Hamiltonian are written once per cell, with their first site in the cell:

```julia
let
    L = 2
    sites = siteinds("S=1/2", L; conserve_qns = true)
    sites = unitcell_siteinds(sites)

    os = OpStrings()
    for j = 1 : L  # each term once, starting in the cell
        os += 1.0, "Sz" => j, "Sz" => j + 1
        os += 0.5, "S+" => j, "S-" => j + 1
        os += 0.5, "S-" => j, "S+" => j + 1
    end

    H = UnitCellMPO(os, sites)

    psi0 = random_unitcell_mps(sites; linkdims = 8)

    params = VUMPSParams(; maxdim = [32, 64, 128],
                         niter = [100, 100, 400],
                         cutoff = 1e-12,
                         galerkin_tol = 1e-6,
                         expand_cutoff = 1e-8)

    energy, psi = vumps(psi0, H, params)

    xi = correlation_length(psi)  # in sites
end
```

## Documentation

The [documentation](https://titaschanda.github.io/TenNetLib.jl/dev/) contains:

- **[Getting started](https://titaschanda.github.io/TenNetLib.jl/dev/start/first_steps/)**:
  a first calculation, the conventions, and what the four kinds of states share: writing
  Hamiltonians, choosing the parameters, solvers and global settings.
- A section for each kind of state, with an overview, tutorials, how-to guides and a page on
  how it works:
  **[finite MPS](https://titaschanda.github.io/TenNetLib.jl/dev/mps/overview/)**,
  **[loop-free networks](https://titaschanda.github.io/TenNetLib.jl/dev/lftn/overview/)**,
  **[Clifford-augmented MPS](https://titaschanda.github.io/TenNetLib.jl/dev/camps/overview/)**
  and **[infinite MPS](https://titaschanda.github.io/TenNetLib.jl/dev/ucmps/overview/)**.
- The **[API reference](https://titaschanda.github.io/TenNetLib.jl/dev/base/opstrings/)**,
  **[Troubleshooting](https://titaschanda.github.io/TenNetLib.jl/dev/troubleshooting/)**, the
  **[developer notes](https://titaschanda.github.io/TenNetLib.jl/dev/developer/extending/)**
  and the **[changelog](https://titaschanda.github.io/TenNetLib.jl/dev/changelog/)**.

## Citing

If you use TenNetLib.jl in your work, please cite it as

T. Chanda, [https://titaschanda.github.io/TenNetLib.jl/](https://titaschanda.github.io/TenNetLib.jl/)

and ITensor, on which it is built:

M. Fishman, S. R. White and E. M. Stoudenmire, *The ITensor Software Library for Tensor
Network Calculations*, [SciPost Phys. Codebases 4 (2022)](https://scipost.org/10.21468/SciPostPhysCodeb.4).

## Found an issue or bug?

> "Beware of bugs in the above code; I have only proved it correct, not tried it."
>
> — Donald Knuth

If you find bugs or mistakes of any kind, please let us know by adding an issue to the
[GitHub issue tracker](https://github.com/titaschanda/TenNetLib.jl/issues).
You are also welcome to submit a
[pull request](https://github.com/titaschanda/TenNetLib.jl/pulls).
