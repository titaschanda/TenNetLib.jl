# Changelog

## Unreleased (since v0.2.3)

This version renames the tree tensor networks and removes old names. Code written for v0.2.3
needs changes where it uses trees or the removed names below.

### Loop-free tensor networks

 - The tree tensor networks (`TTN`) are replaced by loop-free tensor networks:
   [`LFTN`](@ref) on any graph without loops and [`BTTN`](@ref) on a binary tree, both
   subtypes of [`AbstractLFTN`](@ref). The functions are renamed accordingly, without aliases,
   e.g., `random_lftn`, `random_bttn`, `binary_tree_graph`, `sitenode`, `nodesites`,
   `qnnode`, `move_center!`, `LFTNNode` and `LFTNLink`.
 - `StateEnvs`, `SweepData`, `DMRGParams`, `dmrg!`, `dmrg1`, `TDVPEngine` and `tdvpsweep!`
   are shared by MPS and loop-free networks.
 - New operators with the structure of a network: [`LFTNO`](@ref) and [`BTTNO`](@ref), built
   from an `OpStrings`.
 - New functions to build graphs: [`chain_graph`](@ref), [`fork_graph`](@ref),
   [`star_graph`](@ref), [`attach_node!`](@ref), [`insert_node!`](@ref) and
   [`attach_chain!`](@ref); `binary_tree_graph` takes the keyword argument `topsites`.
 - New: `apply` of gates and of operators to a network, [`inner`](@ref ITensors.inner(::AbstractLFTN, ::AbstractLFTN))
   and `norm`.
 - New: single-site TDVP for networks, with `TDVPEngine` and `tdvpsweep!` (see
   [Time evolution on loop-free networks](tutorials/lftn_tdvp.md)); `fullsweep!` and
   `update_position!` take `time_step`.
 - New: the Global Subspace Expansion for networks,
   [`krylov_extend!`](@ref krylov_extend!(::AbstractLFTN, ::Any)), and
   [`applyH`](@ref applyH(::CouplingModel, ::AbstractLFTN)). The environment of a
   `CouplingModel` keeps the operator network that `applyH` builds.
 - New: [`entropy`](@ref TenNetLib.entropy(::AbstractLFTN, ::LFTNLink)) and
   [`bond_spectrum`](@ref bond_spectrum(::AbstractLFTN, ::LFTNLink)) at a link,
   [`updateH!`](@ref updateH!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any)), sums of networks
   (`+`, `-`, `*`, `add!`) and [`move_qnnode!`](@ref move_qnnode!(::AbstractLFTN, ::LFTNNode)).
 - User-defined environments for networks, as subtypes of [`AbstractLFTNProjEnv`](@ref).
 - The default sweep path goes depth-first through the network.
 - The sweeps fill `maxtruncerr` of `SweepData`. `update_position!` returns the energy and the
   largest truncation error; `position!` returns the largest truncation error.

### Matrix product states

 - User-defined environments, as subtypes of [`AbstractProjEnv`](@ref), work with
   `StateEnvs`, `dmrg!`, `TDVPEngine`, the sweeps and the local updates.
 - [`ProjPenalty`](@ref) replaces the three environment types for excited states. The old
   names `ProjMPO_MPS2`, `ProjMPOSum_MPS` and `ProjCouplingModel_MPS` are removed.
 - [`move_center!`](@ref move_center!(::StateEnvs{<:ProjEnv}, ::Int)) and `invalidate_env!`
   keep the environments of a `StateEnvs` valid when its state is changed.
 - The Global Subspace Expansion works with every environment that defines `applyH`: a vector
   of MPOs, a `CouplingModel`, penalty states and user-defined environments. New option
   `extension_applyH_oversample`.
 - New option `extension_maxdim` of the Global Subspace Expansion: the largest number of
   states added to each bond. `extension_cutoff` is now the absolute weight that may be left
   out at a bond (before, it was relative to the weight outside the present basis, so the
   expansion kept adding directions of negligible weight).
 - `TDVPEngine` holds an MPS or a loop-free network: `TDVPEngine{T, S}`, with the methods of
   MPS restricted to `TDVPEngine{<:ProjEnv}`.
 - New schedule of dynamic TDVP: Global Subspace Expansion at the first and at every
   `extendat`-th sweep, and a choice between single-site and two-site updates at each bond
   from the new option `dynamic_threshold`.
 - `MPO(os, sites)` is built like `MPO(::OpSum, sites)` of ITensorMPS, and takes only `cutoff`
   and `maxdim`.
 - Removed: the `recalcEnv` keyword argument of `updateH!`, the 5-argument constructors of
   `ProjMPS2` and `ProjCouplingModel`, and the 3-argument `+(os::OpStrings, coeff, ops)`.

### Fixes

 - `maxdim`, `cutoff` and `noise` given as keyword arguments of `dmrg!` silently overrode
   `DMRGParams`; they now raise an error.
 - `measure` divides by the norm of the state, so the state need not be normalized.
 - A `CouplingModel` with QNs failed for some numbers of terms on the same sites.
 - A `CouplingModel` built from real coefficients in a default `OpStrings()` had complex
   tensors.
 - Several errors in the tree tensor networks: subspace expansion, measurements on dense
   networks, and options that were not checked.
 - `random_bttn` and `random_lftn` with QNs and small `linkdims` could return a network of
   norm zero. The link dimensions with QNs are now at most `linkdims`.
