# TenNetLib.jl

Tensor network algorithms for quantum many-body problems in Julia: DMRG and TDVP for matrix
product states, for tensor networks on any graph without loops, and for matrix product states
augmented by Clifford circuits. Built on
[ITensors.jl](https://itensor.github.io/ITensors.jl/stable/) and
[ITensorMPS.jl](https://itensor.github.io/ITensorMPS.jl/stable/).

![Matrix product states and loop-free tensor networks](assets/figures/landing.svg)
*The networks of TenNetLib.jl: matrix product states, binary trees, fork tensor networks and
any other graph without loops.*

```
julia> ]
pkg> add ITensors ITensorMPS TenNetLib
```

TenNetLib.jl requires Julia 1.10 or later. Its source code is on
[GitHub](https://github.com/titaschanda/TenNetLib.jl).

## Which page to read

 - **[Getting started](getting_started.md)**
   A first calculation, step by step, and the conventions of the library.
 - **[Tutorials](tutorials/dmrg.md)**
   Complete calculations: DMRG and TDVP with MPS, building loop-free networks, DMRG and TDVP
   on them, and fermions.
 - **[How-to guides](howto/parameters.md)**
   Single tasks, from choosing the parameters to measuring correlation functions.
 - **[Advanced topics](advanced/layers.md)**
   How the library works inside, and how to extend it.
 - **[Troubleshooting](troubleshooting.md)**
   Common problems, error messages and their solutions.
 - **[API reference](base/opstrings.md)**
   Every public function, with all its options.

## Capabilities

 - **[Ground and excited states](tutorials/dmrg.md)**
   Two-site and single-site DMRG, with noise and Global Subspace Expansion to leave local
   minima, and penalty states for excited states.
 - **[Time evolution](tutorials/tdvp.md)**
   TDVP in real and imaginary time, with two-site, single-site and dynamic updates for MPS,
   single-site updates for loop-free networks, and time-dependent Hamiltonians.
 - **[Loop-free tensor networks](tutorials/lftn_networks.md)**
   Binary trees, fork tensor networks, stars and networks on any graph without loops, with
   their own DMRG, single-site TDVP, Global Subspace Expansion, operators and gates, and
   drawings shown as images in Jupyter, Pluto and VS Code.
 - **[Hamiltonians and fermions](tutorials/fermions.md)**
   Written once as an `OpStrings`, converted to an `MPO`, a `CouplingModel`, or an
   `LFTNO`/`BTTNO` for loop-free networks.
   Jordan-Wigner strings are added automatically.
 - **[Measurements](howto/mps.md)**
   Expectation values of products of operators, correlation functions, entanglement entropies
   and entanglement spectra resolved by symmetry sector.
 - **[Layers of abstraction](advanced/layers.md)**
   From one call of `dmrg2` down to a single local update. User-defined environments work
   with `StateEnvs` and everything built on it (`dmrg!`, `TDVPEngine`, the sweeps and the
   local updates); user-defined solvers work with the sweeps and the local updates.
 - **[Clifford-augmented MPS](camps/overview.md)**
   An MPS together with a circuit of Clifford gates that carries part of the entanglement,
   so that the MPS needs a smaller bond dimension: ground states, time evolution and
   measurements. Experimental.

## Example

The ground state of the Heisenberg chain of $N$ spins $1/2$,
```math
H = \sum_{j=1}^{N-1} \vec{S}_j \cdot \vec{S}_{j+1}
  = \sum_{j=1}^{N-1} \left[ S^z_j S^z_{j+1} + \tfrac{1}{2} \left( S^+_j S^-_{j+1} + S^-_j S^+_{j+1} \right) \right] ,
```
by two-site DMRG:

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

The same ground state on a binary tree tensor network is computed in the tutorial
[DMRG on loop-free networks](tutorials/lftn_dmrg.md).

## MPS and loop-free networks compared

| | Matrix product states | Loop-free tensor networks |
|:--|:--|:--|
| Ground states | two-site and single-site DMRG | single-site DMRG with subspace expansion |
| Excited states | DMRG with penalty states | DMRG with penalty states |
| Leaving local minima | noise, Global Subspace Expansion | noise, Global Subspace Expansion |
| Time evolution | TDVP: two-site, single-site with Global Subspace Expansion, dynamic | single-site TDVP with Global Subspace Expansion, Trotter gates with `apply` |
| Hamiltonian | `MPO`, vector of MPOs, `CouplingModel` | `LFTNO`, `BTTNO`, `CouplingModel` |
| Applying an operator | `apply` of ITensorMPS, `applyH` for a `CouplingModel` | `apply`, `applyH` for a `CouplingModel` |
| Expectation values | `measure` | `measure` |
| Entanglement | `entanglement_entropy`, `bond_spectrum` | `entanglement_entropy`, `bond_spectrum` |

Both work with quantum numbers, add the Jordan-Wigner strings of fermionic operators
automatically, accept user-defined environments and solvers, and can apply the terms of a
`CouplingModel` in parallel over threads. The functions of both are compared in
[MPS and loop-free networks side by side](advanced/side_by_side.md).

## Clifford-augmented MPS

Some of the entanglement of a quantum state is of a simple kind: the kind a circuit of
Clifford gates creates. A Clifford-augmented MPS (CAMPS) keeps that part in a circuit $C$ of
two-site Clifford gates, and the rest in an MPS $|\phi\rangle$:
$|\Psi\rangle = C^\dagger |\phi\rangle$. Since Clifford gates turn Pauli strings into
Pauli strings, every operator can be moved through the circuit exactly, and all calculations
are done with the MPS part, which needs a smaller bond dimension than an MPS of the state
itself.

TenNetLib.jl finds ground states with Clifford-augmented DMRG, evolves states in time, turns
any MPS into a CAMPS, and measures, applies operators and computes overlaps through the
circuit. The feature is still experimental. Start with the
[overview of Clifford-augmented MPS](camps/overview.md), which leads on to two tutorials and
the how-to guides.

```julia
energy, phi, circuit = clifford_dmrg(psi0, os, params; clifford_startdim = 32)
sz = measure(Float64, circuit, phi, "Sz")     # measured through the circuit
```

## Citing

If you use TenNetLib.jl in your work, please cite it as

T. Chanda, [https://titaschanda.github.io/TenNetLib.jl/](https://titaschanda.github.io/TenNetLib.jl/)

and ITensor, on which it is built:

M. Fishman, S. R. White and E. M. Stoudenmire, *The ITensor Software Library for Tensor
Network Calculations*, [SciPost Phys. Codebases 4 (2022)](https://scipost.org/10.21468/SciPostPhysCodeb.4).

Bugs and questions go to the [GitHub issue tracker](https://github.com/titaschanda/TenNetLib.jl/issues);
pull requests are welcome.

**[Next: Getting started →](getting_started.md)**
