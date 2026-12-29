# Infinite MPS

The ground state of a translation-invariant chain in the thermodynamic limit can be written as
an infinite MPS whose tensors repeat every $L$ sites. These $L$ sites form the *unit cell*,
and the state is given by the finitely many tensors of one cell. $L$ may be larger than the
period of the Hamiltonian when the state breaks its translation symmetry.

For such a state, every quantity per site or per cell is computed exactly, without finite-size
or boundary effects. Examples are the energy density, the entanglement, the correlation
lengths and local expectation values. The only approximation is the finite bond dimension.

![An infinite MPS with a unit cell of two sites](../assets/figures/ucmps_chain.svg)
*An infinite MPS with a unit cell of $L = 2$ sites: the tensors $A^1$ and $A^2$ repeat in every
cell. The dashed lines are the edges between cells.*

TenNetLib.jl stores the tensors of a cell in the *mixed canonical form*: left-canonical
tensors $A_L$, right-canonical tensors $A_R$, and a bond tensor $C$ on every bond (see
[the state](advanced.md#The-state) in How it works). It finds ground states of infinite
chains with two algorithms, VUMPS and infinite DMRG (iDMRG), described below.

The functions of infinite MPS follow those of [finite MPS](../mps/overview.md), with the same
order of arguments. For example, iDMRG takes a `DMRGParams` as `dmrg2` does, and a finite
window of the state is measured with the functions of an `MPS`. Read that section first.

## Two algorithms

The two algorithms share the state, the Hamiltonian, the environments and the measurements:

 - **VUMPS**, the variational uniform MPS algorithm, works directly in the thermodynamic
   limit. Its iterations go on until the state is a stationary point of the energy. Their
   convergence is measured by the *Galerkin error*: the norm of the gradient of the energy in
   the tangent space, which is zero at a stationary point. The bonds grow during the run. Its
   functions are `vumps` and the lower-level `vumps!`, which take a
   [`VUMPSParams`](@ref VUMPSParams).
 - **iDMRG**, infinite DMRG, runs DMRG sweeps over the unit cell of a growing chain. Every
   sweep adds one cell to each side of the chain (two cells with two-site updates on a cell
   of two sites). A sweep costs about as much as a finite DMRG sweep over one cell. Two-site
   updates grow the bonds by themselves. Single-site updates grow them only through the
   noise. Its functions follow those of the finite DMRG: `idmrg2` and `idmrg1`, the
   lower-level `idmrg!` with [`DMRGParams`](@ref), and the layers `fullsweep!` and
   `update_position!`.

## What you can do

| Task | Function |
|:--|:--|
| Build the site indices of one cell, with a charge per cell | [`unitcell_siteinds`](@ref unitcell_siteinds(sites::Vector{I}, charge::QN = QN()) where I <: Index) |
| Build a state | [`UnitCellMPS`](@ref UnitCellMPS(sites::Vector{I}, states::Vector) where I <: Index) (product state), [`random_unitcell_mps`](@ref random_unitcell_mps(::Type{ElT}, sites::Vector{I}, states::Vector) where {ElT <: Number, I <: Index}), [`UnitCellMPS(A, sites)`](@ref UnitCellMPS(A::Vector{ITensor}, sites::Vector{I}) where I <: Index) |
| Build the Hamiltonian | [`UnitCellMPO`](@ref UnitCellMPO(os::OpStrings{T}, sites::Vector{I}) where {T <: Number, I <: Index}) |
| Find a ground state with VUMPS | [`vumps`](@ref vumps(psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::VUMPSParams) where I <: Index), [`vumps!`](@ref vumps!(sysenv::UnitCellEnvs, params::VUMPSParams)) with [`VUMPSParams`](@ref VUMPSParams) |
| Find a ground state with iDMRG | [`idmrg1`](@ref idmrg1(psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::DMRGParams) where I <: Index), [`idmrg2`](@ref idmrg2(psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::DMRGParams) where I <: Index), [`idmrg!`](@ref idmrg!(sysenv::UnitCellEnvs, params::DMRGParams, nsite::Int)) |
| Measure through a finite window of the state | [`make_finite_mps`](@ref make_finite_mps(psi::UnitCellMPS, N::Int)), then the functions of a finite MPS |
| Measure directly on the state | [`measure`](@ref measure(psi::UnitCellMPS, opstr::String, pos::Int)), [`entanglement_entropy`](@ref entanglement_entropy(psi::UnitCellMPS, bond::Int)), [`bond_spectrum`](@ref bond_spectrum(psi::UnitCellMPS, bond::Int)), [`correlation_length`](@ref correlation_length(psi::UnitCellMPS)) |
| Compare two states, or take the value of an MPO | [`inner`](@ref ITensors.inner(psi::UnitCellMPS, phi::UnitCellMPS)), [`transfer_matrix`](@ref transfer_matrix(psi::UnitCellMPS, phi::UnitCellMPS)) |
| Change the bond dimension between runs | [`truncate!`](@ref ITensorMPS.truncate!(sysenv::UnitCellEnvs)), [`subspace_expand!`](@ref subspace_expand!(sysenv::UnitCellEnvs)) |
| Repeat the cell | [`enlarge_cell`](@ref enlarge_cell(psi::UnitCellMPS, k::Int)) |
| Write the iterations and sweeps by hand | [`vumps_iteration!`](@ref vumps_iteration!(sysenv::UnitCellEnvs)), [`fullsweep!`](@ref fullsweep!(sysenv::UnitCellEnvs, solver, nsite::Int, swdata::SweepData)), [`update_position!`](@ref update_position!(sysenv::UnitCellEnvs, solver, pos::Int, nsite::Int, ortho::String)) |

## Things to know before you start

**The site indices of one cell.** States, Hamiltonians and operators are all made from the
indices returned by `unitcell_siteinds`. This function adds the cell tag `"c=1"` to the site
indices of one cell. With QNs, every cell carries the same charge. The QN labels of the sites
are then shifted so that each cell is neutral, but the operators keep their names.

**Each term once, starting in the cell.** The Hamiltonian is given as `OpStrings`. Each term
is written once, with its first site in the cell. A site beyond $L$ belongs to the next cell.
Terms of any range are allowed. `UnitCellMPO` adds the Jordan-Wigner strings of fermionic
terms, also across cells.

**A cell of at least two sites.** VUMPS and iDMRG need a cell of at least two sites. A state
with a cell of one site can still be made and measured, and enlarged with `enlarge_cell`.

**Energies per cell and per site.** `vumps`, `idmrg1` and `idmrg2` return the energy per
site. A [`UnitCellEnvs`](@ref UnitCellEnvs) `sysenv` holds a state together with its
environments, and its field `sysenv.energy` is the energy per cell.

**Measurements.** Some quantities are read directly from the state: single-site expectation
values, the entanglement, the correlation lengths, the overlaps per cell and the value per
site of a `UnitCellMPO`. Everything else comes from a finite window of the state, for example
correlation functions and products of operators on several sites. The window is an ordinary
`MPS`, measured with the functions of the finite code (see
[measuring through a window](howto.md#Measuring-through-a-window)).

!!! warning "Degenerate singular values without QNs"
    Without conserved QNs, a symmetric state has degenerate singular values, for example in
    pairs related by $S^z \leftrightarrow -S^z$. A bond dimension that splits such a group
    keeps VUMPS from converging: the Galerkin error stays flat. Conserve the QNs, or choose
    bond dimensions that do not split the groups.

## Where to go next

 - **[Tutorial: ground states with VUMPS](tutorial_vumps.md)** finds the ground state of the
   infinite Heisenberg chain and measures it.
 - **[Tutorial: iDMRG, then VUMPS](tutorial_idmrg.md)** finds the same state with two-site
   iDMRG and finishes it with VUMPS.
 - **[How-to guides](howto.md)** show single tasks, for example charges and fillings, larger
   cells, continuing a run, single-site iDMRG, measurements and the parameters.
 - **[How it works](advanced.md)** explains the layers of the algorithms, the mixed canonical
   form, the infinite MPO, the environments, the iterations of VUMPS, the schedule of
   `vumps!` and the sweeps of iDMRG, and writes the loops by hand.
 - The **API reference** has its own section for infinite MPS:
   [states](states.md), [the MPO and the environments](envs.md), [VUMPS](vumps.md),
   [iDMRG](idmrg.md) and [measurements](measure.md).

## References

 - V. Zauner-Stauber, L. Vanderstraeten, M. T. Fishman, F. Verstraete and J. Haegeman,
   *Variational optimization algorithms for uniform matrix product states*,
   [Phys. Rev. B **97**, 045145 (2018)](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.97.045145);
   [arXiv:1701.07035](https://arxiv.org/abs/1701.07035). VUMPS.
 - L. Vanderstraeten, J. Haegeman and F. Verstraete, *Tangent-space methods for uniform matrix
   product states*,
   [SciPost Phys. Lect. Notes **7** (2019)](https://scipost.org/10.21468/SciPostPhysLectNotes.7);
   [arXiv:1810.07006](https://arxiv.org/abs/1810.07006). The mixed canonical form, the
   environments and the tangent space.
 - I. P. McCulloch, *Infinite size density matrix renormalization group, revisited*,
   [arXiv:0804.2509](https://arxiv.org/abs/0804.2509) (2008). iDMRG on a unit cell.
 - S. R. White, *Density matrix formulation for quantum renormalization groups*,
   [Phys. Rev. Lett. **69**, 2863 (1992)](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.69.2863).
   DMRG and infinite DMRG.

**Next:** [Tutorial: ground states with VUMPS](tutorial_vumps.md).
