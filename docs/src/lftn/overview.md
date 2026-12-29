# Loop-free networks

A loop-free tensor network is a tensor network on a graph without loops, a tree. The sites
are on the nodes of the graph, and the links of the graph join the tensors of the nodes. The
simplest one is a matrix product state, on a chain. Binary tree tensor networks and fork
tensor networks are two others. In a balanced tree of $N$ sites, any two sites are connected
through at most about $2\log_2 N$ tensors. In an MPS, this number grows linearly with the
distance between the sites.

![Loop-free tensor networks](../assets/figures/lftn_kinds.svg)
*Loop-free tensor networks: a matrix product state, a binary tree tensor network and a fork
tensor network; the sites point down.*

Cutting any link splits the network into two parts. The network therefore has a canonical
form with an orthogonality center, as an MPS has. The algorithms of MPS carry over: DMRG and
TDVP update one node at a time.

TenNetLib.jl has two types of loop-free networks: a [`BTTN`](@ref BTTN) on a binary tree, and
an [`LFTN`](@ref LFTN) on any loop-free graph. The library generates binary trees, forks,
stars and chains. Any other graph can be given node by node. On these networks, TenNetLib.jl
runs DMRG and TDVP, applies gates and operators, adds networks, measures them and draws them.

## What you can do

| Task | Function |
|:--|:--|
| Describe the graph of a network | [`binary_tree_graph`](@ref binary_tree_graph(numsites::Int; topsites::Int = 0)), [`fork_graph`](@ref fork_graph(armlengths::Vector{Int})), [`star_graph`](@ref star_graph(armlengths::Vector{Int}; centersites::Int = 0)), [`chain_graph`](@ref chain_graph(numsites::Int)), or node by node with [`addedge!`](@ref addedge!(graph::LFTNGraph{T}, node1::T, node2::T) where T) |
| Build a random network | [`random_bttn`](@ref random_bttn) on a binary tree, [`random_lftn`](@ref random_lftn) on any graph |
| Build its Hamiltonian | [`BTTNO`](@ref BTTNO), [`LFTNO`](@ref LFTNO), [`CouplingModel`](@ref) |
| Find a ground state | [`dmrg1`](@ref dmrg1(psi0::AbstractLFTN, H::Union{CouplingModel, AbstractLFTNO}, params::DMRGParams; kwargs...)) |
| Find excited states | `dmrg1` with the states to project out and a `weight` |
| Continue a calculation with other parameters | [`StateEnvs`](@ref StateEnvs) and [`dmrg!`](@ref dmrg!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, params::DMRGParams; kwargs...)) |
| Leave a local minimum, enlarge the links | noise in [`DMRGParams`](@ref DMRGParams), [`krylov_extend!`](@ref krylov_extend!(psi::AbstractLFTN, H; kwargs...)) |
| Evolve in real or imaginary time | [`TDVPEngine`](@ref TDVPEngine(psi::AbstractLFTN, H)) and [`tdvpsweep!`](@ref tdvpsweep!(engine::TDVPEngine{<:AbstractLFTNProjEnv}, time_step::Union{Float64, ComplexF64})), single-site |
| Apply gates and operators | [`apply`](@ref ITensors.product(o::ITensor, psi::AbstractLFTN)), [`applyH`](@ref applyH(H::CouplingModel, phi::AbstractLFTN; kwargs...)) |
| Measure | [`measure`](@ref measure(::Type{T}, psi::AbstractLFTN, opstr::String; kwargs...) where T <: Union{ComplexF64, Float64}), [`entanglement_entropy`](@ref entanglement_entropy(psi::AbstractLFTN, link::LFTNLink)), [`bond_spectrum`](@ref bond_spectrum(psi::AbstractLFTN, link::LFTNLink; by_charge::Bool = false)) |
| Draw a network, an operator or a graph | [`draw_network`](@ref draw_network(psi::AbstractLFTN)) |
| Write sweeps and local updates by hand | [`fullsweep!`](@ref fullsweep!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any, ::SweepData)), [`update_position!`](@ref update_position!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any, ::LFTNNode)) |
| Use an environment or a solver of your own | see [Extending the library](../developer/extending.md) |

## Things to know before you start

**Nodes and links.** A node is labeled by a pair `(ll, nn)`. In a binary tree, `ll` is the
layer, counted from the bottom. A link joins two nodes `a` and `b`, given in either order:
`LFTNLink(a, b)`.

**The symmetry sector.** With QNs, every tensor of a network has zero flux. The symmetry
sector of the state is fixed by an extra index, tagged `"QN"`, on one node: the
[`qnnode`](@ref qnnode(psi::AbstractLFTN{ITensors.QNBlocks})). See
[Random networks](tutorial_networks.md#Random-networks).

**One node at a time.** DMRG and TDVP update one node at a time, and such an update cannot
enlarge a link. In DMRG, the links grow by
[subspace expansion](advanced.md#How-the-links-grow-during-DMRG), and only while the noise is
on. Every stage that raises `maxdim` therefore needs noise. TDVP never changes the bond
dimensions. Between time steps, the Global Subspace Expansion, `krylov_extend!`, enlarges
them.

**Always give `extension_maxdim`.** Without it, a Global Subspace Expansion can make the links
far larger than intended, and the next sweeps far slower. An update at a node with $k$ links
of bond dimension $m$ costs $m^{k+1}$: $m^4$ in a binary tree. See
[the Global Subspace Expansion](../start/parameters.md#Global-Subspace-Expansion).

**Measurements move the orthogonality center.** `measure`, `entanglement_entropy` and
`bond_spectrum` move the orthogonality center of the network they are given. If the sweeps of
a `StateEnvs` will continue, measure the copy returned by `getpsi(sysenv)`, as for an MPS.

## If you know the MPS functions

The tables below list the same tasks for a matrix product state and for a loop-free tensor
network. Functions marked "ITensorMPS" come from ITensorMPS.jl. All others are functions of
TenNetLib.jl. The loop-free column works for both `LFTN` and `BTTN`. Arguments are named as in
the tutorials, e.g., `psi0` for an initial state, `sysenv` for a `StateEnvs` and `engine` for
a `TDVPEngine`. `graph` and `site_to_node` describe the structure of a network (see
[building networks](tutorial_networks.md)).

### States and operators

| Task | MPS | Loop-free network |
|:-----|:----|:------------------|
| Random initial state | `random_mps(sites, states; linkdims)` (ITensorMPS) | `random_bttn(sites; linkdims, qn)`, `random_lftn(sites, graph, site_to_node; linkdims, qn)` |
| Product state | `MPS(sites, states)` (ITensorMPS) | not available |
| Hamiltonian | `MPO(os, sites)`, `CouplingModel(os, sites)` | `BTTNO(os, psi)`, `LFTNO(os, psi)`, `CouplingModel(os, sites)` |
| Largest bond dimension | `maxlinkdim(psi)` (ITensorMPS) | `maxlinkdim(psi)` |

### Ground and excited states

| Task | MPS | Loop-free network |
|:-----|:----|:------------------|
| Ground state | `dmrg2(psi0, H, params)`, `dmrg1(psi0, H, params)` | `dmrg1(psi0, H, params)` |
| Excited state | `dmrg2(psi0, H, [psi], params; weight)` | `dmrg1(psi0, H, [psi], params; weight)` |
| Leaving a local minimum | noise, `krylov_extend!(sysenv)` | noise, `krylov_extend!(sysenv)` |

### Lower-level functions

| Task | MPS | Loop-free network |
|:-----|:----|:------------------|
| State with environments | `StateEnvs(psi0, H)` | `StateEnvs(psi0, H)` |
| Copy of its state | `getpsi(sysenv)` | `getpsi(sysenv)` |
| DMRG on it | `dmrg!(sysenv, params, nsite)` | `dmrg!(sysenv, params)` |
| One sweep | `fullsweep!(sysenv, solver, nsite, swdata)` | `fullsweep!(sysenv, solver, swdata)` |
| One local update | `update_position!(sysenv, solver, pos, nsite, ortho)` | `update_position!(sysenv, solver, node)` |
| Enlarging all bonds | `krylov_extend!(sysenv)` | `krylov_extend!(sysenv)` |
| Enlarging one link | not needed | `subspace_expand!(sysenv.psi, node, nextnode, maxadd, noise)` |
| Moving the orthogonality center | `move_center!(sysenv, pos)` | `move_center!(sysenv, node)` |
| Moving the orthogonality center of a state without environments | `orthogonalize!(psi, j)` (ITensorMPS) | `orthogonalize!(psi, node)` |
| Environments at a position | `position!(sysenv, pos)` | `position!(sysenv, node)`, with the center already at `node` |
| New Hamiltonian | `updateH!(sysenv, H)` | `updateH!(sysenv, H)` |

### Time evolution, gates and operators

| Task | MPS | Loop-free network |
|:-----|:----|:------------------|
| Time evolution with TDVP | `TDVPEngine(psi0, H)`, `tdvpsweep!(engine, time_step)` | the same, single-site only |
| Applying gates | `apply(gate, psi)`, `apply(gates, psi)` (ITensorMPS) | `apply(gate, psi)`, `apply(gates, psi)` |
| Applying an operator | `apply(H, psi)` (ITensorMPS), `applyH(model, psi)` | `apply(H, psi)`, `applyH(model, psi)` |
| Sum of states | `+(psi, phi; maxdim, cutoff)` (ITensorMPS) | `+(psi, phi; maxdim, cutoff)`, `add!(psi, phi; maxdim, cutoff)` |

### Measurements

| Task | MPS | Loop-free network |
|:-----|:----|:------------------|
| Local expectation values | `measure(Float64, psi, "Sz")` | `measure(Float64, psi, "Sz")` |
| Correlation functions | `measure(psi, ["S+" => 1, "S-" => j])` | `measure(psi, ["S+" => 1, "S-" => j])` |
| Overlap | `inner(phi, psi)` (ITensorMPS) | `inner(phi, psi)` |
| Matrix element of `H` | `inner(psi', H, psi)` (ITensorMPS) | `inner(psi, H, psi)` |
| Norm | `norm(psi)` (ITensorMPS) | `norm(psi)` |
| Entanglement entropy and spectrum | `entanglement_entropy(psi, b)`, `bond_spectrum(psi, b)` | `entanglement_entropy(psi, link)`, `bond_spectrum(psi, link)` |

## Where to go next

 - **[Tutorial: building networks](tutorial_networks.md)** builds graphs, networks and their
   operators, and draws them.
 - **[Tutorial: DMRG on a binary tree](tutorial_dmrg.md)** finds the ground state of the
   Heisenberg chain on a binary tree tensor network.
 - **[Tutorial: time evolution on a binary tree](tutorial_tdvp.md)** follows a quench with
   single-site TDVP and the Global Subspace Expansion.
 - **[How-to guides](howto.md)** show single tasks: other graphs, excited states, the Global
   Subspace Expansion, gates and Trotter steps, measurements, sums and drawings, and end with
   the Hubbard chain on a binary tree.
 - **[How it works](advanced.md)** explains the environments of the links, the operators, the
   sweep path, the growth of the links and the TDVP sweep, and writes sweeps and local updates
   by hand.
 - The **API reference** has its own section for loop-free networks, from
   [`LFTN` and `BTTN`](lftn_struct.md) to [measurements](measure.md).

## References

 - C. Hubig, I. P. McCulloch, U. Schollwöck and F. A. Wolf, *Strictly single-site DMRG
   algorithm with subspace expansion*,
   [Phys. Rev. B **91**, 155115 (2015)](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.91.155115).
   Single-site DMRG with subspace expansion.
 - P. Silvi, F. Tschirsich, M. Gerster, J. Jünemann, D. Jaschke, M. Rizzi and S. Montangero,
   *The Tensor Networks Anthology: Simulation techniques for many-body quantum lattice
   systems*,
   [SciPost Phys. Lect. Notes **8** (2019)](https://scipost.org/10.21468/SciPostPhysLectNotes.8).
   Tree tensor networks.
 - D. Bauernfeind and M. Aichhorn, *Time dependent variational principle for tree Tensor
   Networks*,
   [SciPost Phys. **8**, 024 (2020)](https://scipost.org/10.21468/SciPostPhys.8.2.024).
   TDVP for tree tensor networks.
 - M. Yang and S. R. White, *Time-dependent variational principle with ancillary Krylov
   subspace*,
   [Phys. Rev. B **102**, 094315 (2020)](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.102.094315).
   The Global Subspace Expansion.

**Next:** [Tutorial: building networks](tutorial_networks.md).
