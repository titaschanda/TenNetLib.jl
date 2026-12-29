# TenNetLib.jl

Tensor network algorithms for quantum many-body problems in Julia, for four kinds of states:
finite matrix product states, tensor networks on any graph without loops, matrix product
states augmented by Clifford circuits, and infinite matrix product states. Built on
[ITensors.jl](https://itensor.github.io/ITensors.jl/stable/) and
[ITensorMPS.jl](https://itensor.github.io/ITensorMPS.jl/stable/).

![The four kinds of states of TenNetLib.jl](assets/figures/landing.svg)
*The four kinds of states of TenNetLib.jl: a finite MPS, a loop-free network (here a binary
tree), a Clifford-augmented MPS, and an infinite MPS with a unit cell of two sites.*

```
julia> ]
pkg> add ITensors ITensorMPS TenNetLib
```

TenNetLib.jl requires Julia 1.10 or later. Its source code is on
[GitHub](https://github.com/titaschanda/TenNetLib.jl).

## Which page to read

 - **[Getting started](start/first_steps.md)**
   A first calculation, the conventions, and what the four kinds of states share: the
   Hamiltonians, the parameters and the solvers.
 - **[Finite MPS](mps/overview.md)**
   DMRG, excited states and TDVP for matrix product states: tutorials, how-to guides and how
   it works.
 - **[Loop-free networks](lftn/overview.md)**
   Binary trees, forks, stars and any other graph without loops: building networks, DMRG and
   TDVP.
 - **[Clifford-augmented MPS](camps/overview.md)**
   An MPS together with a circuit of Clifford gates: ground states, time evolution and
   measurements. Experimental.
 - **[Infinite MPS](ucmps/overview.md)**
   Unit cells in the thermodynamic limit: ground states with VUMPS and infinite DMRG, and
   their measurements.
 - **[API reference](base/opstrings.md)**
   Every public function, with all its options.

Common problems and every error message are explained in
[Troubleshooting](troubleshooting.md).

## Capabilities

 - **[Finite MPS](mps/overview.md)**
   Two-site and single-site DMRG, with noise and Global Subspace Expansion to leave local
   minima, and penalty states for excited states. TDVP in real and imaginary time, with
   two-site, single-site and dynamic updates, and time-dependent Hamiltonians.
 - **[Loop-free networks](lftn/overview.md)**
   Binary trees, fork tensor networks, stars and networks on any graph without loops, with
   their own DMRG, single-site TDVP, Global Subspace Expansion, operators and gates, sums,
   and drawings shown as images in Jupyter, Pluto and VS Code.
 - **[Clifford-augmented MPS](camps/overview.md)**
   An MPS together with a circuit of Clifford gates that carries part of the entanglement,
   so that the MPS needs a smaller bond dimension: ground states with CA-DMRG, time evolution,
   measurements and overlaps. Experimental.
 - **[Infinite MPS](ucmps/overview.md)**
   Infinite MPS with a unit cell of any size, in the thermodynamic limit: ground states with
   VUMPS and with infinite DMRG, charges per cell, and measurements of expectation values,
   entanglement, correlation lengths and overlaps per cell.

## Shared by all kinds of states

 - **[Hamiltonians and fermions](start/hamiltonians.md)**
   Written once as an `OpStrings`, and converted to the form that each algorithm needs: an
   `MPO`, a `CouplingModel`, an `LFTNO` or `BTTNO`, or a `UnitCellMPO`. Jordan-Wigner strings
   are added automatically.
 - **[Quantum numbers and measurements](start/first_steps.md#A-first-calculation)**
   Conserved quantum numbers in every algorithm, and expectation values of products of
   operators, correlation functions, entanglement entropies and entanglement spectra resolved
   by symmetry sector.
 - **[Layers of abstraction](mps/advanced.md#Layers-of-abstraction)**
   From one call of `dmrg2` down to a single local update. Environments and solvers of your
   own work with the sweeps and the local updates, and the terms of a `CouplingModel` can be
   applied in parallel over threads.

## Finite MPS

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

The same calculation can be continued with other parameters, followed in time with TDVP, or
written step by step, down to a single local update. Start with the
[overview of finite MPS](mps/overview.md).

## Loop-free networks

A loop-free network places the sites on the nodes of any graph without loops: a binary tree, a
fork, a star, or a graph of your own. The same Heisenberg chain, `sites` and `os`, on a binary
tree tensor network, by single-site DMRG, whose links grow while the noise is on:

```julia
psi0 = random_bttn(sites; linkdims = 8, qn = QN("Sz", 0))
H = BTTNO(os, psi0)
params = DMRGParams(; maxdim = [16, 32, 64], nsweeps = [5, 5, 5], cutoff = 1e-12,
                    noise = [1e-3, 1e-5, 1e-7], noisedecay = 2.0,
                    disable_noise_after = [4, 4, 3])
energy, psi = dmrg1(psi0, H, params)
```

Start with the [overview of loop-free networks](lftn/overview.md).

## Clifford-augmented MPS

Some of the entanglement of a quantum state is of a simple kind: the kind a circuit of
Clifford gates creates. A Clifford-augmented MPS (CAMPS) keeps that part in a circuit $C$ of
two-site Clifford gates, and the rest in an MPS $|\phi\rangle$:
$|\Psi\rangle = C^\dagger |\phi\rangle$. Every operator moves through the circuit exactly,
so all calculations are done with the MPS part, which needs a smaller bond dimension than an
MPS of the state itself. The feature is still experimental.

```julia
energy, phi, circuit = clifford_dmrg(psi0, os, params; clifford_startdim = 32)
sz = measure(Float64, circuit, phi, "Sz")     # measured through the circuit
```

Start with the [overview of Clifford-augmented MPS](camps/overview.md).

## Infinite MPS

An infinite MPS repeats the tensors of a unit cell of $L$ sites along an infinite chain. It
describes the ground state of a translation-invariant chain in the thermodynamic limit, where
every quantity per site, such as the energy density, the entanglement or a correlation length,
is computed exactly; the only approximation is the bond dimension. The Heisenberg chain with a
cell of two sites, by VUMPS:

```julia
L = 2
sites = unitcell_siteinds(siteinds("S=1/2", L; conserve_qns = true))
os = OpStrings()
for j = 1 : L                          # each term once, starting in the cell
    os += 1.0, "Sz" => j, "Sz" => j + 1
    os += 0.5, "S+" => j, "S-" => j + 1
    os += 0.5, "S-" => j, "S+" => j + 1
end
params = VUMPSParams(; maxdim = [32, 64, 128], niter = 200, cutoff = 1e-12,
                     galerkin_tol = 1e-8)
energy, psi = vumps(random_unitcell_mps(sites; linkdims = 8), UnitCellMPO(os, sites), params)
```

Start with the [overview of infinite MPS](ucmps/overview.md).

## Citing

If you use TenNetLib.jl in your work, please cite it as

T. Chanda, [https://titaschanda.github.io/TenNetLib.jl/](https://titaschanda.github.io/TenNetLib.jl/)

and ITensor, on which it is built:

M. Fishman, S. R. White and E. M. Stoudenmire, *The ITensor Software Library for Tensor
Network Calculations*, [SciPost Phys. Codebases 4 (2022)](https://scipost.org/10.21468/SciPostPhysCodeb.4).

Bugs and questions go to the [GitHub issue tracker](https://github.com/titaschanda/TenNetLib.jl/issues);
pull requests are welcome.

**[Next: Getting started →](start/first_steps.md)**
