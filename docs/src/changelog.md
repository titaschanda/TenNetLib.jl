# Changelog

## v1.1.1

### Changes in behavior

 - `measure` of an operator on every site, `measure(psi, opstr; sites)` or
   `measure(circuit, phi, opstr; sites)`, rejects named arguments other than `sites`. Before,
   a misspelled `site = 3` was ignored, and the values of every site were returned.

### Fixes

 - [`random_bttn`](@ref) and [`random_lftn`](@ref) with QNs leave far fewer nodes whose links
   cannot grow. When a link had more symmetry sectors than `linkdims`, it kept, among sectors
   of equal dimension, the first ones in the order of their charges. The sectors kept by
   neighboring links then often did not fit together, and a node without sites could be left
   with links of dimension 1 only, which the sweeps cannot enlarge. For the Hubbard chain of 32
   sites at half filling with `linkdims = 8`, most networks had such a node, and DMRG stayed
   far above the ground state. Among sectors of equal dimension, a link now keeps those
   nearest to a reference sector, drawn with the probability that a random state has it, and
   breaks ties at random. For a given seed, the networks differ from before. Both functions
   now warn about a node whose links cannot grow. A binary tree with QNs and `linkdims = 2`
   still usually has one: start from a large `linkdims`, such as 32 or 64.
 - `tdvpsweep!` of an MPS, a loop-free network or a Clifford-augmented MPS rejects a nonzero
   `noise` with an error of its own. Before, the error came from a function that it calls and
   named `reverse_step` or `time_step`, options that `tdvpsweep!` sets itself.
 - `entanglement_entropy` no longer warns that a normalized state with many Schmidt states
   does not have unit norm. The weights of a bond add up to 1 only up to rounding errors that
   grow with their number, so the warning now allows a difference of `10 * Float64_threshold()`
   times the number of weights, at most `1e-10`. Before, it allowed a fixed
   `100 * Float64_threshold()`.
 - `update_position!` and `fullsweep!` of an infinite MPS reject `exp_solver` with an error
   of their own, as iDMRG has no time step. Before, the call failed with a `MethodError`, or
   with "Unknown option `time_step`" when a time step was given.
 - The warning of `vumps!` about a stage that converged with a large two-site gradient reads
   "... two-site gradient ... >= `galerkin_tol` = ...", which matches the test. Before, it read
   "> tolerance" and did not give the tolerance.

### Documentation

 - Every example of a loop-free network starts from `linkdims = 32`, and the DMRG schedules of
   these examples start at `maxdim = 32`. The last stage of the three-stage schedules starts
   with a noise of `1e-5`: with `cutoff = 1e-12`, the former `1e-7` let no link grow, and that
   stage stayed at the bond dimension of the one before.
 - Troubleshooting has new entries for the new warning and errors, and for the two errors of
   the options of the subspace expansion of loop-free networks, which were missing.
 - The code examples of the documentation, the docstrings and the README build each object
   before passing it on, and the pages of infinite MPS show the high-level functions (`vumps`,
   `idmrg1`, `idmrg2`) before the ones that take a `UnitCellEnvs`.

### Tests

 - The test of `enlarge_cell` compares VUMPS on the enlarged cell with VUMPS on the original
   cell, both with the parallel update, under which the enlarged cell repeats the iterations of
   the original one. Before, it required the energy not to rise in the first two iterations of
   the sequential update, which VUMPS does not guarantee, and it failed on some machines.

## v1.1.0

### Changes in behavior

 - `energy_err_goal` and `entropy_err_goal` end a stage of `dmrg!`, `dmrg1` and `dmrg2` only
   after two consecutive sweeps without noise in that stage. The same holds for
   `energy_err_goal` in `clifford_dmrg`. Before, the first sweep of a stage could be compared
   with the last sweep of the previous stage, and a sweep without noise with one with noise.
   Every stage now runs at least two sweeps without noise before it can end early, so a
   schedule may run more sweeps than before.
 - The default tolerance `solver_tol` of [`eig_solver`](@ref), the local eigensolver of every
   DMRG, is now `1e-12` instead of `1e-14`. The new default applies to `dmrg!`, `dmrg1`,
   `dmrg2`, `fullsweep!` and `update_position!` of MPS and loop-free networks, including
   excited states. It also applies to `dynamic_fullsweep!` of an MPS and to `clifford_dmrg`.
   The Lanczos iteration can now stop after its first Krylov space when the residual is below
   the tolerance. Set `solver_tol = 1e-14` to get the former behavior.
 - A noise below `100 * Float64_threshold()` counts as no noise everywhere. Before, the local
   updates of an MPS already applied any noise above `Float64_threshold()`.
 - Tolerances at the level of rounding errors are multiples of [`Float64_threshold`](@ref)
   and change with it. Larger tolerances are fixed numbers. As a result, the default
   `entanglement_tol` of `clifford_dmrg`, `clifford_disentangle` and `clifford_disentangle!`
   is `1e-10` and no longer changes with the threshold. The zero tests in the construction of
   operators from `OpStrings` and of Clifford gates, on the other hand, now change with it.
 - The warning of `dmrg!` about a stage of single-site updates that raises `maxdim` without
   noise now reads the same as that of `idmrg!`: "Stage ... raises `maxdim` to ... without
   noise; the bonds cannot grow."
 - The printed output has one format for every algorithm. Lines are framed by rules of 83
   characters, fields are written as `Key=value`, and noise, cutoffs, errors and tolerances
   are written as `1.00E-04`. The lines of single updates (`outputlevel = 2`) now read, for
   example, `At left sweep 1 bond 2 => E=..., Err=...`. Before, they read
   `Energy ..., Err ...`. The output of `clifford_disentangle` and `clifford_disentangle!`
   gives `ΔS`, the change of the sum of the entropies. Before, it gave `DeltaS`, the decrease
   of that sum.
 - Warnings end with a period, and `!!` now marks errors only. This changes two warnings: that
   of `measure(Float64, ...)` for a complex value, and that of `random_lftn` for a node with
   two legs or fewer. The warning of `entanglement_entropy` for a state without unit norm
   reads "`entanglement_entropy()`: The state does not have unit norm; the eigenvalues are
   normalized."
 - [`DMRGParams`](@ref) checks the schedule. It needs at least one stage, one entry per stage
   in every vector, positive `maxdim` and `nsweeps`, finite nonnegative `cutoff` and `noise`,
   and finite positive `noisedecay`. Its vectors can be changed after it is built, so the
   drivers check the schedule again when they start.
 - The constructors `LFTN(sites, graph, tensors, orthocenter)` and `BTTN(...)` check the
   indices. The site indices must be distinct, and each must be on exactly one tensor. Every
   other index, except the one tagged `"QN"`, must be shared by exactly two neighbors. The
   networks also reject the node label `LFTNNode()`, which marks an absent node.

### New features

 - Infinite MPS with a unit cell of any size ([overview](ucmps/overview.md)). The state,
   [`UnitCellMPS`](@ref UnitCellMPS), is in the mixed canonical form. The site indices of one
   cell, with a charge per cell, come from
   [`unitcell_siteinds`](@ref unitcell_siteinds(sites::Vector{I}, charge::QN = QN()) where I <: Index).
   The infinite MPO [`UnitCellMPO`](@ref UnitCellMPO) is built from `OpStrings`, with terms of
   any range and Jordan-Wigner strings across cells. The environments of the state and the
   MPO are [`UnitCellEnvs`](@ref UnitCellEnvs).
 - VUMPS, with the growth of the bonds by subspace expansion:
   [`vumps`](@ref vumps(psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::VUMPSParams) where I <: Index),
   [`vumps!`](@ref vumps!(sysenv::UnitCellEnvs, params::VUMPSParams)) with the schedule
   [`VUMPSParams`](@ref VUMPSParams), and the layers below them.
 - Infinite DMRG with the layers and options of the finite DMRG:
   [`idmrg1`](@ref idmrg1(psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::DMRGParams) where I <: Index),
   [`idmrg2`](@ref idmrg2(psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::DMRGParams) where I <: Index),
   [`idmrg!`](@ref idmrg!(sysenv::UnitCellEnvs, params::DMRGParams, nsite::Int)), and
   `update_position!` and `fullsweep!` for a `UnitCellEnvs`.
 - Measurements of infinite MPS: single-site values, entanglement and spectra, the transfer
   matrix and the correlation lengths, overlaps per cell, and values of an infinite MPO. A
   finite window of the state, from
   [`make_finite_mps`](@ref make_finite_mps(psi::UnitCellMPS, N::Int)), is measured with the
   functions of a finite MPS. [`enlarge_cell`](@ref enlarge_cell(psi::UnitCellMPS, k::Int))
   repeats the cell of a state or of an MPO.
 - `apply` of gates to a loop-free network takes `gate_cutoff`, the cutoff of the SVDs that
   split a gate across nodes. Its default is `min(cutoff, Float64_threshold())`. For every
   `cutoff` of at least `Float64_threshold()`, this is the former value.
 - [`applyH`](@ref applyH(::CouplingModel, ::MPS)) of a `CouplingModel` to an MPS takes
   `sketch_cutoff`, the cutoff of the SVDs that build its basis from the random MPS. The
   Global Subspace Expansion takes the same option as `extension_applyH_sketch_cutoff`. Its
   default, `Float64_threshold()`, replaces the fixed `1e-26`. These SVDs now drop a weight of
   up to the threshold, as the final truncation does.

### Fixes

 - A [`CouplingModel`](@ref) drops terms on the same sites that cancel each other. With
   `merge = false`, this applies only to terms on one site. The terms count as canceling when
   the norm of their sum is at most `Float64_threshold()` times the sum of their norms, that
   is, when the sum is zero up to rounding. Before, the compression divided by a zero norm and
   filled the model with `NaN`, or kept the rounding errors as a term.
 - Noisy sweeps of a loop-free network with the default `maxdim` no longer overflow the bond
   dimension allowed during the subspace expansion.

### Documentation

 - The documentation is organized by kind of state. Getting started holds what all of them
   share: a first calculation, writing Hamiltonians, choosing the parameters, and the solvers
   and global settings. Finite MPS, loop-free networks, Clifford-augmented MPS and infinite MPS
   each have a section with an overview, tutorials, how-to guides and a page on how it works.
   Environments and solvers of your own are explained in the developer notes. The pages have
   new addresses.

## v1.0.1

No changes to the code.

 - The documentation shows the logo of TenNetLib.jl in link previews (LinkedIn, Facebook and
   others), and its description follows the README.
 - Releases tagged by TagBot run the tests and build their documentation again.

## v1.0.0

This version renames the tree tensor networks and removes old names. Code written for v0.2.3
needs changes where it uses trees or the names listed under "Breaking changes".

From this version on, the public API follows semantic versioning: breaking changes come only
with a new major version. Features marked as experimental, at present the Clifford-augmented
MPS, are excluded: their functions and options may still change in a minor version.

### Breaking changes

 - The tree tensor networks (`TTN`) are replaced by loop-free tensor networks:
   [`LFTN`](@ref) on any graph without loops and [`BTTN`](@ref) on a binary tree, both
   subtypes of [`AbstractLFTN`](@ref). The functions and types are renamed accordingly, without
   aliases, e.g., `random_lftn`, `random_bttn`, `binary_tree_graph`, `sitenode`, `nodesites`,
   `qnnode`, `LFTNNode` and `LFTNLink`.
 - [`ProjPenalty`](@ref) replaces the three environment types for excited states of an MPS;
   the old names `ProjMPO_MPS2`, `ProjMPOSum_MPS` and `ProjCouplingModel_MPS` are removed.
   Unlike them, `ProjPenalty` (and `LFTNProjPenalty`) has no default `weight`, like every
   other function that takes penalty states.
 - `TDVPEngine` holds an MPS or a loop-free network: `TDVPEngine{T, S}`, with the methods of
   MPS restricted to `TDVPEngine{<:ProjEnv}`.
 - `MPO(os, sites)` is built like `MPO(::OpSum, sites)` of ITensorMPS, and takes only `cutoff`
   and `maxdim`.
 - `extension_cutoff` of the Global Subspace Expansion is the absolute weight that may be left
   out at a bond. Before, it was relative to the weight outside the present basis, so the
   expansion kept adding directions of negligible weight.
 - Removed: the `recalcEnv` named argument of `updateH!`, the 5-argument constructors of
   `ProjMPS2` and `ProjCouplingModel`, and the 3-argument `+(os::OpStrings, coeff, ops)`.
 - `entropy` of an MPS or a network is renamed
   [`entanglement_entropy`](@ref entanglement_entropy(::MPS, ::Int)). It is a function of
   TenNetLib.jl, no longer a method of the `entropy` of ITensors for the `MPS` of ITensorMPS.
 - `Graph` is renamed [`LFTNGraph`](@ref), like `LFTNNode` and `LFTNLink`; the name `Graph`
   clashed with Graphs.jl.
 - Options in snake case, like all the others: `energyErrGoal` is `energy_err_goal`,
   `entropyErrGoal` is `entropy_err_goal`, and the `recalcEnv` of `move_center!` is
   `recalc_env`.
 - [`position!`](@ref position!(::StateEnvs{<:AbstractLFTNProjEnv}, ::LFTNNode)) of a
   loop-free network moves the environments to a node, as for an MPS, and requires the
   orthogonality center there. It no longer moves the center: `move_center!` does.
 - `fullsweep!` and `dynamic_fullsweep!` return a named tuple
   `(energy_change, entropy_change)`, for an MPS and for a network (`entropy_change` is
   `nothing` for a network). `dE, dS = fullsweep!(...)` still works for an MPS.
 - `tdvpsweep!` has no `solver` named argument; it always uses `exp_solver`.
 - No longer exported, as they are internal: `Vector2`, `IDType`, `IDTensors`,
   `gen_rand_id`, `combineinds` and `indexintersection` (use `TenNetLib.combineinds`, ...).

### New features

#### Shared by MPS and loop-free networks

 - `StateEnvs`, `SweepData`, `DMRGParams`, `dmrg!`, `dmrg1`, `TDVPEngine` and `tdvpsweep!`
   work with both.
 - User-defined environments, as subtypes of [`AbstractProjEnv`](@ref) for an MPS and of
   [`AbstractLFTNProjEnv`](@ref) for a loop-free network, work with `StateEnvs`, `dmrg!`,
   `TDVPEngine`, the sweeps and the local updates.

#### Loop-free tensor networks

 - Operators with the structure of a network: [`LFTNO`](@ref) and [`BTTNO`](@ref), built
   from an `OpStrings`.
 - Functions to build graphs: [`chain_graph`](@ref), [`fork_graph`](@ref),
   [`star_graph`](@ref), [`attach_node!`](@ref), [`insert_node!`](@ref) and
   [`attach_chain!`](@ref); `binary_tree_graph` takes the named argument `topsites`.
 - `apply` of gates and of operators to a network,
   [`inner`](@ref ITensors.inner(::AbstractLFTN, ::AbstractLFTN)) and `norm`.
 - Single-site TDVP, with `TDVPEngine` and `tdvpsweep!` (see
   [Time evolution on loop-free networks](lftn/tutorial_tdvp.md)); `fullsweep!` and
   `update_position!` take `time_step`.
 - The Global Subspace Expansion,
   [`krylov_extend!`](@ref krylov_extend!(::AbstractLFTN, ::Any)), and
   [`applyH`](@ref applyH(::CouplingModel, ::AbstractLFTN)). The environment of a
   `CouplingModel` keeps the operator network that `applyH` builds.
 - [`entanglement_entropy`](@ref entanglement_entropy(::AbstractLFTN, ::LFTNLink)) and
   [`bond_spectrum`](@ref bond_spectrum(::AbstractLFTN, ::LFTNLink)) at a link,
   [`updateH!`](@ref updateH!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any)), sums of networks
   (`+`, `-`, `*`, `add!`) and [`move_qnnode!`](@ref move_qnnode!(::AbstractLFTN, ::LFTNNode)).
 - [`draw_network`](@ref draw_network(::AbstractLFTN)), which draws a network, an operator or
   a graph as an SVG image that Jupyter, Pluto and VS Code show. Graphs made by the graph
   functions are drawn with the layouts of the figures in the documentation.

#### Matrix product states

 - [`move_center!`](@ref move_center!(::StateEnvs{<:ProjEnv}, ::Int)) and `invalidate_env!`,
   which keep the environments of a `StateEnvs` valid when its state is changed.
 - The Global Subspace Expansion with every environment that defines `applyH`: a vector of
   MPOs, a `CouplingModel`, penalty states and user-defined environments. New option
   `extension_applyH_oversample`.
 - The option `extension_maxdim` of the Global Subspace Expansion: the largest number of
   states added to each bond.
 - A new schedule of dynamic TDVP: Global Subspace Expansion at the first and at every
   `extendat`-th sweep (never with `extendat = -1`), and a choice between single-site and
   two-site updates at each bond from the new option `dynamic_threshold`.

#### Clifford-augmented MPS (experimental)

 - States $|\Psi\rangle = C^\dagger |\phi\rangle$ of an MPS and a circuit of two-site
   Clifford gates ([`CliffordCircuit`](@ref)), for `"S=1/2"` and `"Qubit"` sites, without QNs
   or conserving $S^z$ or its parity. See [Clifford-augmented MPS](camps/overview.md).
 - Clifford-augmented DMRG of the ground state,
   [`clifford_dmrg`](@ref clifford_dmrg(psi0::MPS, os::OpStrings, params::DMRGParams)).
 - Time evolution with [`CliffordTDVPEngine`](@ref) and
   [`clifford_disentangle!`](@ref clifford_disentangle!(engine::CliffordTDVPEngine)).
 - Disentangling of any MPS,
   [`clifford_disentangle`](@ref clifford_disentangle(psi::MPS; kwargs...)), and operators
   rotated into the frame of a circuit,
   [`clifford_rotate`](@ref clifford_rotate(circuit::CliffordCircuit, os::OpStrings, sites::Vector{Index{T}}) where T)
   and [`clifford_rotate_opstrings`](@ref clifford_rotate_opstrings(circuit::CliffordCircuit, os::OpStrings, sites::Vector{<:Index})).
 - `measure`, `apply` and `inner` of states given by an MPS and a circuit.

### Changes

 - [`find_eccentric_central_node`](@ref) returns the smaller of two central nodes, whatever
   the order in which the nodes are stored. For an `LFTN`, the default sweep path, the noise,
   the root of an `LFTNO` and the drawings therefore use the same central node.
   [`find_sum_central_node`](@ref) breaks ties in the same way. Both raise an error when none
   of the given nodes is in the graph.
 - `weight` (the weight of the penalty states) can be any positive real number, e.g.,
   `weight = 10`, also in `StateEnvs`, `TDVPEngine` and `updateH!`, which before required a
   `Float64`.
 - The environment types `ProjCouplingModel`, `ProjLFTNO`, `LFTNProjCouplingModel` and
   `LFTNProjPenalty` have type parameters: the storage type of the site indices, and for
   `LFTNProjPenalty` also the type of the environment it adds the penalty to. Their fields
   therefore have concrete types. The operator of a `ProjLFTNO` is kept as an `LFTNO`, and the
   penalty states as `LFTN` networks, so the types do not depend on the form of the operator or
   of the penalty states. Code that builds them through their constructors is not affected.
 - The default sweep path of a loop-free network goes depth-first through the network.
 - The sweeps of a loop-free network fill `maxtruncerr` of `SweepData`. `update_position!`
   returns the energy and the largest truncation error; `position!` returns the largest
   truncation error.

### Fixes

 - A sweep that stopped with an error was counted in `sweepcount`; a sweep is now counted
   only once it has completed.
 - `weight` given to `dmrg!`, `fullsweep!`, `dynamic_fullsweep!`, `tdvpsweep!`,
   `krylov_extend!` or `update_position!` (MPS and loop-free networks) was ignored; with the
   built-in solvers it now raises an error, since the penalty states and their weight are
   given to `StateEnvs`, `TDVPEngine`, `updateH!`, `ProjPenalty`, `LFTNProjPenalty`, `dmrg1`
   or `dmrg2`. A user-defined solver may have an option of its own called `weight`. A
   `weight` that is `NaN` or infinite is rejected.
 - The `fullsweep!` of an MPS ignored the options of the dynamic sweeps (`extendat`,
   `eigthreshold`, `dynamic_threshold`) and of the Global Subspace Expansion, and
   `tdvpsweep!` with `nsite = "dynamic"` ignored `eigthreshold`, which has no effect with a
   time step; they now raise an error.
 - A negative `noise` in the TDVP of an MPS skipped the backward steps; any nonzero `noise`
   with `reverse_step = true` now raises an error.
 - `measure` with an empty list of operators failed with an unclear error; it now raises a
   clear one.
 - The penalty states of a loop-free network found the link indices by their `"Link"` tag;
   they now find them by their connections, so a network built by hand with other tags gives
   the right overlaps.
 - The `LFTN` and `BTTN` constructors accepted a tensor with two QN indices; they now require
   exactly one QN index in a network with QNs.
 - `maxdim`, `cutoff` and `noise` given as named arguments of `dmrg!` silently overrode
   `DMRGParams`; they now raise an error.
 - `dmrg!` ignored the options of the dynamic sweeps (`extendat`, `eigthreshold`,
   `dynamic_threshold`) and of the Global Subspace Expansion, `dmrg1` and `dmrg2` ignored
   `weight` without penalty states, and `tdvpsweep!` with `nsite = 1` or `2` ignored the
   options of the dynamic sweeps; they now raise an error.
 - `time_step` or `reverse_step` given to `dmrg!` (or to a sweep with `eig_solver`),
   `exp_solver` without a `time_step`, and `time_step` or `reverse_step` given to
   `tdvpsweep!`, which sets them itself, failed deep inside the solver or the update; they now
   raise an error.
 - `measure` required a normalized state; it now divides by the norm of the state.
 - A `CouplingModel` with QNs failed for some numbers of terms on the same sites; it now works
   for any number.
 - A `CouplingModel` built from real coefficients in a default `OpStrings()` had complex
   tensors; they are now real.
 - A `CouplingModel` with `chunksize < 2` never finished; it now raises an error.
 - A `CouplingModel` whose terms cancel only after the Jordan-Wigner strings are added failed
   with an unclear error; it now raises a clear one.
 - The tree tensor networks had several errors, in the subspace expansion, in measurements on
   networks without QNs, and in options that were not checked; they are fixed.
 - `random_bttn` and `random_lftn` with QNs and small `linkdims` could return a network of norm
   zero; they no longer do, and the bond dimensions with QNs are at most `linkdims`.
 - `random_lftn` with QNs could overflow on a node with three or more large subtrees; it no
   longer does.
 - `entanglement_entropy` and `bond_spectrum` of a network truncated it while moving its
   orthogonality center, which removed most of the states added by `krylov_extend!`; they no
   longer truncate it.
 - `StateEnvs` built from an environment of another state reused its environments, and two
   `StateEnvs` built from the same environment shared them; `StateEnvs` and `updateH!` now copy
   a given environment without the environments it holds.
 - `StateEnvs` and `updateH!` accepted an environment built for a network of another
   structure; they now reject it.
 - `normalize!` of a network and the updates of MPS and networks scaled tensors in place, and
   copies of a state share its tensors, so the sweeps could change the state given to
   `StateEnvs` and copies taken with `getpsi` (at the rounding level); they now replace the
   tensors.
 - The sweeps of an MPS of one site failed with an unclear error; they now raise a clear one.
 - `extendat = 0` failed with a division error; it now raises an error, and `extendat = -1`
   turns the expansion off.
 - With `extension_cutoff = 0`, the Global Subspace Expansion could add directions made of
   rounding errors; the cutoff is now at least the rounding level.
 - `krylov_extend!` of an MPS with an environment that does not define `applyH` failed with an
   unclear error; it now raises a clear one.
 - The `LFTN` and `BTTN` constructors did not check the structure of the network; they now
   check it, and reject a network with QNs but without its QN index.
 - A gate that changes the symmetry sector of a network whose QN index points out gave a
   tensor with a nonzero flux; it now gives a tensor with zero flux.
 - `inner` of two networks in the same sector whose QN indices point in opposite directions
   returned zero; it now returns the overlap.
 - Single-site TDVP evolved a repeated node of `sweeppath` twice; a `sweeppath` with a
   repeated node now raises an error.
