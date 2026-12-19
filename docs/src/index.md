# TenNetLib.jl

A Tensor Network Library (TenNetLib.jl) built on top of [ITensors.jl](https://github.com/ITensor/ITensors.jl) and [ITensorMPS.jl](https://github.com/ITensor/ITensorMPS.jl) for quantum many-body problems.

| **Build Status** | **Documentation** |
|:----------------:|:-----------------:|
| [![Build Status](https://github.com/titaschanda/TenNetLib.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/titaschanda/TenNetLib.jl/actions/workflows/CI.yml?query=branch%3Amain) | [![](https://img.shields.io/badge/docs-dev-blue.svg)](https://titaschanda.github.io/TenNetLib.jl/dev/) |

The source code is on [**GitHub**](https://github.com/titaschanda/TenNetLib.jl), and the
documentation is [**here**](https://titaschanda.github.io/TenNetLib.jl/dev/). TenNetLib.jl
requires Julia 1.10 or later.

## Overview

TenNetLib.jl implements widely used tensor network (TN) algorithms with a **multi-layered
abstraction**: the same algorithm can be run with one line of code, or step by step, with
full control over every sweep and every local update.

**Matrix product states (MPS)**
 - Ground and excited states by single-site and two-site DMRG, with noise or with Global
   Subspace Expansion (GSE).
 - Real and imaginary time evolution by the time dependent variational principle (TDVP):
   single-site, two-site, and a dynamical choice between the two at each bond.
 - Measurements: local and multi-site expectation values (with automatic Jordan-Wigner
   strings for fermions), entanglement entropy, and bond spectra resolved by symmetry sector.

**Loop-free tensor networks (LFTN)**, on **any graph without loops**
 - `BTTN`: binary tree tensor networks for any number of sites, and `LFTN`: tensor networks on
   any loop-free graph, e.g., fork tensor networks, stars, combs, or trees with extra nodes.
   Helper functions build such graphs.
 - Ground and excited states by single-site DMRG with subspace expansion.
 - `apply` gates of any number of sites (e.g., Trotter circuits), and operators, to a network.
 - Measurements of multi-site correlations, with Jordan-Wigner strings for fermions.

**Hamiltonians** are written once, as `OpStrings`, and turned into
 - an `MPO`, with one SVD per bond (as `MPO(::OpSum)` of ITensorMPS),
 - a `CouplingModel`, which applies the terms one by one,
 - an `LFTNO` or `BTTNO`: a tree tensor network operator with the structure of the network.

Every Hamiltonian can conserve QNs (e.g., the particle number, or the magnetization), and be
real or complex. User-defined environments can be plugged into every algorithm.

| A binary tree tensor network (`BTTN`) for 16 sites | Layers of abstraction |
|:---:|:---:|
| ![BTTN of 16 sites](https://raw.githubusercontent.com/titaschanda/TenNetLib.jl/main/docs/src/assets/figures/bttn_16.svg) | ![Layers](https://raw.githubusercontent.com/titaschanda/TenNetLib.jl/main/docs/src/assets/figures/layers.svg) |

## Installation

TenNetLib.jl is registered in the Julia General Registry. Install it together with
ITensors.jl and ITensorMPS.jl:

```
julia> ]

pkg> add ITensors ITensorMPS TenNetLib
```

## Quick start

### Ground state of an MPS by DMRG

```julia
using ITensors, ITensorMPS, TenNetLib

N = 32
sites = siteinds("S=1/2", N; conserve_qns = true)

os = OpStrings()
for j = 1 : N - 1
    os += 1.0, "Sz" => j, "Sz" => j + 1
    os += 0.5, "S+" => j, "S-" => j + 1
    os += 0.5, "S-" => j, "S+" => j + 1
end
H = MPO(os, sites)

psi0 = MPS(sites, [isodd(n) ? "Up" : "Dn" for n = 1 : N])
params = DMRGParams(; nsweeps = [5, 5], maxdim = [20, 50], cutoff = 1e-14,
                    noise = 1e-3, noisedecay = 2, disable_noise_after = 3)

# dmrg2 for two-site DMRG, dmrg1 for single-site DMRG
en, psi = dmrg2(psi0, H, params)
```

### Time evolution of an MPS by TDVP

```julia
engine = TDVPEngine(psi0, H)
for step = 1 : 100
    # `exp(time_step * H)` is applied: real time needs `-im * dt`. `nsite = "dynamic"`
    # chooses single-site or two-site updates bond by bond.
    tdvpsweep!(engine, -0.01im; nsite = "dynamic", maxdim = 200, cutoff = 1e-12,
               extendat = 5, outputlevel = 0)
    psi = getpsi(engine)
    # Measure `psi` here
end
```

### Ground state of a binary tree tensor network

```julia
# Long-range interactions, 1/r^2
os = OpStrings()
for i = 1 : N - 1, j = i + 1 : N
    os += 1.0 / (j - i)^2, "Sz" => i, "Sz" => j
    os += 0.5 / (j - i)^2, "S+" => i, "S-" => j
    os += 0.5 / (j - i)^2, "S-" => i, "S+" => j
end

psi0 = random_bttn(sites; linkdims = 16, qn = QN("Sz", 0))
H = BTTNO(os, psi0)     # or `CouplingModel(os, sites)`

params = DMRGParams(; maxdim = [32, 64], nsweeps = [5, 10], cutoff = 1e-14,
                    noise = 1e-2, noisedecay = 5, disable_noise_after = 5)
en, psi = dmrg1(psi0, H, params)
```

## Where to go next

The **tutorials** walk through every feature with complete examples, from the high-level
functions down to the local updates:
 - [Hamiltonians and operators](tutorials/hamiltonians.md): `OpStrings`, `MPO`,
   `CouplingModel`, `LFTNO` and `BTTNO`, and which one to use.
 - [Ground and excited states of MPS](tutorials/mps_dmrg.md).
 - [Time evolution of MPS](tutorials/mps_tdvp.md).
 - [Tree tensor networks](tutorials/trees.md), and [networks on any loop-free graph](tutorials/graphs.md).
 - [Gates and operators on tree tensor networks](tutorials/apply.md).
 - [Fermions](tutorials/fermions.md).

The **concepts** pages explain how the library is built: the
[layers of abstraction](concepts/layers.md), the [environments](concepts/environments.md)
(and how to write your own), and [how operators are built](concepts/operators.md) from
`OpStrings`. The **reference** pages list every function.

## Found an issue or bug?

> "Beware of bugs in the above code; I have only proved it correct, not tried it."
>    -- Donald Knuth

If you find bugs or mistakes of any kind, please let us know by adding an issue to the
[GitHub issue tracker](https://github.com/titaschanda/TenNetLib.jl/issues).
You are also welcome to submit a [pull request](https://github.com/titaschanda/TenNetLib.jl/pulls).

## Future functionality?

Here is a list of future additions, in decreasing order of priority. Any help or suggestion is
welcome.
 - **Augmented Tree Tensor Networks (aTTN)** for variational ground states of 2D problems.
 - **Infinite DMRG (iDMRG)** and/or **Variational Uniform Matrix Product States (VUMPS)** for
   1D and quasi-1D problems directly in the thermodynamic limit.
 - **Projected Entangled Pair States (PEPS)** for 2D problems.
 - Time evolution with PEPS and tree tensor networks.

Please feel free to ask for a new feature by adding a request to the
[GitHub issue tracker](https://github.com/titaschanda/TenNetLib.jl/issues) labelled
`feature request`. A pull request with the needed changes speeds up the process.
