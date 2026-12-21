# TenNetLib.jl

A Tensor Network Library (TenNetLib.jl) built on top of [ITensors.jl](https://github.com/ITensor/ITensors.jl) and [ITensorMPS.jl](https://github.com/ITensor/ITensorMPS.jl) for quantum many-body problems.

| **Build Status** | **Documentation** |
|:----------------:|:-----------------:|
| [![Build Status](https://github.com/titaschanda/TenNetLib.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/titaschanda/TenNetLib.jl/actions/workflows/CI.yml?query=branch%3Amain) | [![](https://img.shields.io/badge/docs-dev-blue.svg)](https://titaschanda.github.io/TenNetLib.jl/dev/) |

TenNetLib.jl implements DMRG and TDVP for matrix product states, for tensor networks on any
graph without loops, and for matrix product states augmented by Clifford circuits. It works with the tensors, site indices and matrix product states of
ITensors.jl and ITensorMPS.jl. See the
[documentation](https://titaschanda.github.io/TenNetLib.jl/dev/). TenNetLib.jl requires Julia
1.10 or later.

## Features

Matrix product states (MPS):
 - ground and excited states by single-site and two-site DMRG, with noise or with Global
   Subspace Expansion (GSE),
 - real- and imaginary-time evolution by the time-dependent variational principle (TDVP), with
   single-site, two-site or dynamic updates,
 - expectation values of products of operators, with Jordan-Wigner strings for fermions added
   automatically, entanglement entropies, and entanglement spectra resolved by symmetry sector.

Loop-free tensor networks (LFTN), i.e., tensor networks on graphs without loops, such as binary
trees (`BTTN`), fork tensor networks or stars, with physical sites on any node:
 - ground and excited states by single-site DMRG with subspace expansion, and Global Subspace
   Expansion (GSE) to leave local minima,
 - real- and imaginary-time evolution by single-site TDVP,
 - application of gates and of operators, and sums of networks,
 - expectation values of products of operators, entanglement entropies, and entanglement
   spectra resolved by symmetry sector,
 - drawings of networks, operators and graphs, shown as images in Jupyter, Pluto and VS Code.

Clifford-augmented MPS (CAMPS, experimental) write a state of spins $1/2$ or qubits as
$|\Psi\rangle = C^\dagger |\phi\rangle$, where a circuit $C$ of two-site Clifford gates
carries part of the entanglement, so that the MPS $|\phi\rangle$ needs a smaller bond
dimension. Operators are moved through the circuit exactly. TenNetLib.jl offers:
 - ground states by Clifford-augmented DMRG (CA-DMRG),
 - real- and imaginary-time evolution by TDVP, with new gates added between time steps,
 - turning any MPS into a CAMPS, and rotating operators into the frame of a circuit,
 - expectation values, operators applied to the state, and overlaps of two states.

Hamiltonians are written once, as `OpStrings`, and converted to an `MPO`, to a
`CouplingModel` (a list of terms that can be applied in parallel), or to an `LFTNO`/`BTTNO`
(an operator with the structure of a loop-free tensor network). All of them work with
QN-conserving site indices.

Every algorithm can be run with one function call, or step by step down to a single local
update. User-defined environments can be used with `StateEnvs` and everything built on it
(`dmrg!`, `TDVPEngine`, sweeps and local updates), and user-defined solvers with sweeps and
local updates.

## Installation

TenNetLib.jl is registered in the Julia General Registry. Install it together with
ITensors.jl and ITensorMPS.jl:

```
julia> ]
pkg> add ITensors ITensorMPS TenNetLib
```

## Examples

Ground state of the Heisenberg chain of $N$ spins $1/2$,

$$
H = \sum_{j=1}^{N-1} \vec{S}_j \cdot \vec{S}_{j+1}
  = \sum_{j=1}^{N-1} \left[ S^z_j S^z_{j+1} + \frac{1}{2} \left( S^+_j S^-_{j+1} + S^-_j S^+_{j+1} \right) \right],
$$

by two-site DMRG with an MPS:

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

    params = DMRGParams(; maxdim = [32, 64, 128], nsweeps = [5, 5, 5], cutoff = 1e-12)
    energy, psi = dmrg2(psi0, H, params)
end
```

The same ground state with a binary tree tensor network (`BTTN`). The Hamiltonian becomes a
`BTTNO`, an operator on the same binary tree, and the bond dimension grows by subspace
expansion while the noise is switched on:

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

    psi0 = random_bttn(sites; linkdims = 8, qn = QN("Sz", 0))
    H = BTTNO(os, psi0)

    params = DMRGParams(; maxdim = [16, 32, 64], nsweeps = [5, 5, 5], cutoff = 1e-12,
                        noise = [1e-3, 1e-5, 1e-7], noisedecay = 2.0,
                        disable_noise_after = [4, 4, 3])
    energy, psi = dmrg1(psi0, H, params)
end
```

The same chain as a Clifford-augmented MPS, by CA-DMRG. The sites have no QNs, so that every
Clifford gate can be used, and expectation values are measured through the circuit:

```julia
using ITensors, ITensorMPS, TenNetLib

let
    N = 32
    sites = siteinds("S=1/2", N)

    os = OpStrings()
    for j = 1 : N - 1
        os += 1.0, "Sz" => j, "Sz" => j + 1
        os += 0.5, "S+" => j, "S-" => j + 1
        os += 0.5, "S-" => j, "S+" => j + 1
    end

    psi0 = random_mps(sites; linkdims = 4)
    params = DMRGParams(; maxdim = [16, 32, 64, 128], nsweeps = [4, 4, 6, 6],
                        cutoff = 1e-12, noise = 1e-4, noisedecay = 2,
                        disable_noise_after = 3)
    energy, phi, circuit = clifford_dmrg(psi0, os, params; clifford_startdim = 32)
    sz = measure(Float64, circuit, phi, "Sz")
end
```

## Documentation

 - [Getting started](https://titaschanda.github.io/TenNetLib.jl/dev/getting_started/): a first
   calculation, step by step, and the conventions of the library.
 - **Tutorials**, each one complete calculation from start to end: [DMRG with MPS](https://titaschanda.github.io/TenNetLib.jl/dev/tutorials/dmrg/),
   [time evolution with TDVP](https://titaschanda.github.io/TenNetLib.jl/dev/tutorials/tdvp/),
   [building loop-free networks](https://titaschanda.github.io/TenNetLib.jl/dev/tutorials/lftn_networks/),
   [DMRG on loop-free networks](https://titaschanda.github.io/TenNetLib.jl/dev/tutorials/lftn_dmrg/),
   [time evolution on loop-free networks](https://titaschanda.github.io/TenNetLib.jl/dev/tutorials/lftn_tdvp/) and
   [fermions](https://titaschanda.github.io/TenNetLib.jl/dev/tutorials/fermions/).
 - **How-to guides**, one task per section: [choosing the parameters](https://titaschanda.github.io/TenNetLib.jl/dev/howto/parameters/),
   [writing Hamiltonians](https://titaschanda.github.io/TenNetLib.jl/dev/howto/operators/),
   [tasks with MPS](https://titaschanda.github.io/TenNetLib.jl/dev/howto/mps/) and
   [tasks with loop-free networks](https://titaschanda.github.io/TenNetLib.jl/dev/howto/lftn/).
 - **Advanced topics**, how the library works inside: [the layers of abstraction](https://titaschanda.github.io/TenNetLib.jl/dev/advanced/layers/),
   [MPS and loop-free networks side by side](https://titaschanda.github.io/TenNetLib.jl/dev/advanced/side_by_side/),
   [environments and how to write new ones](https://titaschanda.github.io/TenNetLib.jl/dev/advanced/environments/),
   [sweeps of loop-free networks](https://titaschanda.github.io/TenNetLib.jl/dev/advanced/lftn_sweeps/),
   [tensor network operators and their application](https://titaschanda.github.io/TenNetLib.jl/dev/advanced/operators/),
   [solvers](https://titaschanda.github.io/TenNetLib.jl/dev/advanced/solvers/) and [threads](https://titaschanda.github.io/TenNetLib.jl/dev/advanced/threads/).
 - **Clifford-augmented MPS**, an experimental feature with its own section: [overview](https://titaschanda.github.io/TenNetLib.jl/dev/camps/overview/),
   [ground states with CA-DMRG](https://titaschanda.github.io/TenNetLib.jl/dev/camps/tutorial_dmrg/),
   [time evolution](https://titaschanda.github.io/TenNetLib.jl/dev/camps/tutorial_tdvp/) and
   [how-to guides](https://titaschanda.github.io/TenNetLib.jl/dev/camps/howto/).
 - [Troubleshooting](https://titaschanda.github.io/TenNetLib.jl/dev/troubleshooting/), the
   [API reference](https://titaschanda.github.io/TenNetLib.jl/dev/base/opstrings/) and the
   [changelog](https://titaschanda.github.io/TenNetLib.jl/dev/changelog/).

## Citing

If you use TenNetLib.jl in your work, please cite it as

T. Chanda, [https://titaschanda.github.io/TenNetLib.jl/](https://titaschanda.github.io/TenNetLib.jl/)

and ITensor, on which it is built:

M. Fishman, S. R. White and E. M. Stoudenmire, *The ITensor Software Library for Tensor
Network Calculations*, [SciPost Phys. Codebases 4 (2022)](https://scipost.org/10.21468/SciPostPhysCodeb.4).

## Found an issue or bug?

> "Beware of bugs in the above code; I have only proved it correct, not tried it."
>    -- Donald Knuth

If you find bugs or mistakes of any kind, please let us know by adding an issue to the
[GitHub issue tracker](https://github.com/titaschanda/TenNetLib.jl/issues).
You are also welcome to submit a [pull request](https://github.com/titaschanda/TenNetLib.jl/pulls).
