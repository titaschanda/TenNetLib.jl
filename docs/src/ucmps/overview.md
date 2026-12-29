# Infinite MPS

The ground state of a translation-invariant chain in the thermodynamic limit can be written as
an infinite MPS whose tensors repeat with a period of $L$ sites, the *unit cell*. $L$ may be
larger than the period of the Hamiltonian when the state breaks its translation symmetry. Such
a state is given by finitely many tensors, and every quantity per site or per cell (the energy
density, the entanglement, the correlation lengths, local expectation values) is computed
exactly for it, without finite-size or boundary effects. The only approximation is the finite
bond dimension.

![An infinite MPS with a unit cell of two sites](../assets/figures/ucmps_chain.svg)
*An infinite MPS with a unit cell of $L = 2$ sites: the tensors $A^1$ and $A^2$ repeat in every
cell. The dashed lines are the edges between cells.*

## The mixed canonical form

The tensors of a cell are always stored in the *mixed canonical form*: the left-canonical
tensors $A_L^i$, the right-canonical tensors $A_R^i$ and the bond tensors $C^i$, on the bond
right of each site $i$, with
```math
A_L^i C^i = C^{i-1} A_R^i \equiv A_C^i , \qquad \lVert C^i \rVert = 1 .
```
$A_C^i$ is the *centre* tensor of site $i$: the state reads
$\cdots A_L A_L\, A_C^i\, A_R A_R \cdots$ with the centre on any site, or
$\cdots A_L\, C^i\, A_R \cdots$ with the centre on any bond. The singular values of $C^i$ are
the Schmidt coefficients of the cut at that bond, so the entanglement of the half-infinite
chain is read off directly from the state.

![The mixed canonical form](../assets/figures/ucmps_canonical.svg)
*The conditions of the mixed canonical form: the left-canonical $A_L$ (green), the
right-canonical $A_R$ (blue), and the centre $A_C$ (red), written with the bond tensor $C$
(orange) on either side. A bar is the complex conjugate.*

The *transfer matrix* of one cell, the product of $A_L \otimes \bar A_L$ over the sites of the
cell, has the eigenvalue 1, with the identity as its left eigenvector. A state is *injective*
when this eigenvalue is not degenerate; the next eigenvalue $\lambda_2$ then gives the
correlation length $\xi = -L / \ln |\lambda_2|$ in sites. A state that is not injective, a
superposition of symmetry-broken states, has no unique canonical form or environments: the
code refuses it when it fixes the gauge of a given cell, and warns about it at the end of a
run.

## Two algorithms

TenNetLib.jl finds ground states of infinite chains with two algorithms, which share the
state, the Hamiltonian, the environments and the measurements:

 - **VUMPS**, the variational uniform MPS algorithm, works directly in the thermodynamic
   limit. At every iteration it solves small eigenvalue problems built from the exact
   environments of the infinite chain, until the state is a stationary point of the energy.
   Its convergence is measured by the *Galerkin error*, the norm of the gradient of the energy
   in the tangent space, which is zero at a stationary point. The bonds grow during the run.
 - **iDMRG**, infinite DMRG, runs DMRG sweeps over the unit cell of a chain that grows by one
   cell on each side with every sweep. A sweep costs as much as a finite DMRG sweep over one
   cell; the bonds grow through truncated two-site updates or, with single-site updates,
   through the noise. Its functions are those of the finite DMRG: `update_position!`,
   `fullsweep!`, `idmrg!` with [`DMRGParams`](@ref), and the high-level `idmrg1`, `idmrg2`.

## What you can do

| Task | Function |
|:--|:--|
| Make the site indices of one cell, with a charge per cell | [`unitcell_siteinds`](@ref unitcell_siteinds(sites::Vector{I}, charge::QN = QN()) where I <: Index) |
| Make a state | [`UnitCellMPS`](@ref UnitCellMPS(sites::Vector{I}, states::Vector) where I <: Index) (product state), [`random_unitcell_mps`](@ref random_unitcell_mps(::Type{ElT}, sites::Vector{I}, states::Vector) where {ElT <: Number, I <: Index}), [`UnitCellMPS(A, sites)`](@ref UnitCellMPS(A::Vector{ITensor}, sites::Vector{I}) where I <: Index) |
| Make the Hamiltonian | [`UnitCellMPO`](@ref UnitCellMPO(os::OpStrings{T}, sites::Vector{I}) where {T <: Number, I <: Index}) |
| Find a ground state with VUMPS | [`vumps`](@ref vumps(psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::VUMPSParams) where I <: Index), [`vumps!`](@ref vumps!(sysenv::UnitCellEnvs, params::VUMPSParams)) with [`VUMPSParams`](@ref VUMPSParams) |
| Find a ground state with iDMRG | [`idmrg1`](@ref idmrg1(psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::DMRGParams) where I <: Index), [`idmrg2`](@ref idmrg2(psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::DMRGParams) where I <: Index), [`idmrg!`](@ref idmrg!(sysenv::UnitCellEnvs, params::DMRGParams, nsite::Int)) |
| Measure through a finite window of the state | [`make_finite_mps`](@ref make_finite_mps(psi::UnitCellMPS, N::Int)), then the functions of a finite MPS |
| Measure directly on the state | [`measure`](@ref measure(psi::UnitCellMPS, opstr::String, pos::Int)), [`entanglement_entropy`](@ref entanglement_entropy(psi::UnitCellMPS, bond::Int)), [`bond_spectrum`](@ref bond_spectrum(psi::UnitCellMPS, bond::Int)), [`correlation_length`](@ref correlation_length(psi::UnitCellMPS)) |
| Compare two states, or take the value of an MPO | [`inner`](@ref ITensors.inner(psi::UnitCellMPS, phi::UnitCellMPS)), [`transfer_matrix`](@ref transfer_matrix(psi::UnitCellMPS, phi::UnitCellMPS)) |
| Change the bond dimension between runs | [`truncate!`](@ref ITensorMPS.truncate!(sysenv::UnitCellEnvs)), [`subspace_expand!`](@ref subspace_expand!(sysenv::UnitCellEnvs)) |
| Repeat the cell | [`enlarge_cell`](@ref enlarge_cell(psi::UnitCellMPS, k::Int)) |

## Things to know before you start

**The site indices of one cell.** States, Hamiltonians and operators are all made from the
indices returned by `unitcell_siteinds`, which adds the cell tag `"c=1"` to the site indices
of one cell. With QNs, every cell carries the same charge, and the QN labels of the sites are
shifted so that each cell is neutral; the operators keep their names.

**Each term once, starting in the cell.** The Hamiltonian is given as `OpStrings`, with each
term written once, with its first site in the cell. A site beyond $L$ belongs to the next
cell: in a cell of $L$ sites, the term `"Sz" => L, "Sz" => L + 1` couples the last site of a
cell to the first site of the next one. Terms of any range are allowed, and the Jordan-Wigner
strings of fermionic terms are added, also across cells.

**A cell of at least two sites.** VUMPS and iDMRG need a cell of at least two sites. A state
of one site can still be made, measured and enlarged with `enlarge_cell`.

**Energies per cell and per site.** `vumps`, `idmrg1` and `idmrg2` return the energy per
site. In a [`UnitCellEnvs`](@ref UnitCellEnvs), `sysenv.energy` is the energy per cell.

**Measurements.** One-site expectation values, the entanglement and the correlation lengths are
read directly from the state. Everything else (correlation functions, operators on several
sites, the entanglement of a block) comes from a finite window of the state, an ordinary `MPS`
measured with the functions of the finite code. Site $j$ of the chain is site $j + 1$ of the
window, whose first and last sites stand for the rest of the chain.

!!! warning "The parallel update of VUMPS"
    For now, the parallel update (`update = "parallel"`) can stall far from the solution,
    depending on the start, for dense states that break a continuous symmetry at a finite bond
    dimension, where the sequential update, the default, converges. Use it to save time per
    iteration or with several threads, and check the Galerkin error.

!!! warning "Degenerate singular values without QNs"
    Without conserved QNs, a symmetric state has degenerate singular values (pairs
    $S^z \leftrightarrow -S^z$, for example). A bond dimension that splits such a group keeps
    VUMPS from converging: the Galerkin error stays flat. Conserve the QNs, or choose bond
    dimensions that do not split the groups.

## Where to go next

 - **[Tutorial: the Heisenberg chain with VUMPS](tutorial_vumps.md)** finds the ground state
   of the infinite Heisenberg chain and measures it.
 - **[Tutorial: iDMRG, then VUMPS](tutorial_idmrg.md)** finds the same state with two-site
   iDMRG and finishes it with VUMPS.
 - **[How-to guides](howto.md)** show single tasks: charges and fillings, continuing a run,
   measurements, larger cells, the parameters.
 - **[How it works](advanced.md)** explains the environments, the iterations of VUMPS, the
   schedule of `vumps!` and the sweeps of iDMRG, and writes the loops by hand.
 - The **API reference** has its own section for infinite MPS:
   [states](states.md), [the MPO and the environments](envs.md), [VUMPS](vumps.md),
   [iDMRG](idmrg.md) and [measurements](measure.md).

## References

 - V. Zauner-Stauber, L. Vanderstraeten, M. T. Fishman, F. Verstraete and J. Haegeman,
   *Variational optimization algorithms for uniform matrix product states*,
   [Phys. Rev. B **97**, 045145 (2018)](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.97.045145);
   [arXiv:1701.07035](https://arxiv.org/abs/1701.07035). VUMPS.
 - L. Vanderstraeten, J. Haegeman and F. Verstraete, *Tangent-space methods for uniform matrix
   product states*, [SciPost Phys. Lect. Notes **7** (2019)](https://scipost.org/10.21468/SciPostPhysLectNotes.7);
   [arXiv:1810.07006](https://arxiv.org/abs/1810.07006). The mixed canonical form, the
   environments and the tangent space.
 - I. P. McCulloch, *Infinite size density matrix renormalization group, revisited*,
   [arXiv:0804.2509](https://arxiv.org/abs/0804.2509) (2008). iDMRG on a unit cell.
 - S. R. White, *Density matrix formulation for quantum renormalization groups*,
   [Phys. Rev. Lett. **69**, 2863 (1992)](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.69.2863).
   DMRG and infinite DMRG.

**Next:** [Tutorial: the Heisenberg chain with VUMPS](tutorial_vumps.md).
