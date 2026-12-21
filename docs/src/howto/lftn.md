# Tasks with loop-free networks

Short recipes for loop-free networks: inspecting, drawing and changing a network, measuring
it, applying operators and gates, and sweeps written by hand. Each section shows one task. Time
evolution with TDVP, the Global Subspace Expansion in DMRG and changing the Hamiltonian are in
the tutorials [DMRG on loop-free networks](../tutorials/lftn_dmrg.md) and
[Time evolution on loop-free networks](../tutorials/lftn_tdvp.md).

!!! info "Assumes"
    The binary tree tensor network of the tutorial
    [DMRG on loop-free networks](../tutorials/lftn_dmrg.md): `N`, the number of sites;
    `sites`, the site indices; `os`, the `OpStrings` of the Hamiltonian; `H`, the
    Hamiltonian as a `BTTNO`; `psi0`, an initial network; `psi`, a converged ground state;
    `psi1`, the first excited state.

## Inspecting a network

```julia
numsites(psi)                  # number of sites
getgraph(psi)                  # the graph
sitenode(psi, 5)               # the node of site 5
nodesites(psi, (1, 1))         # the sites on node (1, 1)
psi[(2, 1)]                    # the tensor on node (2, 1)
linkind(psi, (2, 1), (3, 1))   # the link index between two neighboring nodes
maxlinkdim(psi)                # the largest bond dimension
orthocenter(psi)               # the orthogonality center
qnnode(psi)                    # the node of the QN index
```

## Moving the orthogonality center

All tensors except the one at the orthogonality center are isometries pointing toward it.
[`orthogonalize!`](@ref ITensorMPS.orthogonalize!(::AbstractLFTN, ::LFTNNode)) moves the
center to another node; with `cutoff = 0.0`, it does not truncate. The norm of the network is
then the norm of the tensor at the center. For the network held by a `StateEnvs`, use
`move_center!` instead (see [Environments](../advanced/environments.md)).

```julia
orthogonalize!(psi, (1, 3); cutoff = 0.0)    # move the center to the node (1, 3)
nrm = norm(psi)
normalize!(psi)
```

## Moving the index that fixes the symmetry sector

The symmetry sector of a network with QNs is fixed by an extra index, tagged `"QN"`, the QN
index, on the node `qnnode(psi)`.
[`move_qnnode!`](@ref move_qnnode!(::AbstractLFTN, ::LFTNNode)) moves it to another node
without changing the state, the bond dimensions or the orthogonality center.
`+` does this by itself when the networks to be added have it on different nodes. For the
network of a `StateEnvs`, `move_qnnode!(sysenv, node)` also discards the environments that
change.

```julia
move_qnnode!(psi, (1, 1))
```

## Drawing a network

[`draw_network`](@ref draw_network(::AbstractLFTN)) draws a network, an operator or a graph.
It returns a `NetworkDrawing`, an SVG image, which Jupyter, Pluto and VS Code show when it is
the value of a cell; inside a loop or a function, show it with `display`. The REPL prints only
a one-line summary. The examples below draw a small fork network with QNs:

```julia
s = siteinds("S=1/2", 12; conserve_qns = true)
phi = random_lftn(s, fork_graph([4, 4, 4])...; linkdims = 8, qn = QN("Sz", 0))

draw_network(phi)
```

![Drawing of a network with QNs](../assets/figures/draw_fork.svg)
*`draw_network(phi)` for a fork network with QNs: the orthogonality center is red, and the
dashed red leg marked QN is the QN index.*

Each node shows its label `(ll, nn)`, each leg the number of its site, and each link its bond
dimension; with QNs, a bond dimension can be smaller than `linkdims`, since a link holds only
the sectors that the sites on its two sides can form. With QNs, an arrowhead on each link and
leg gives the direction of its index: it points away from the tensor in which the index is
`Out` (`ITensors.dir`). Here the site indices point out of their nodes, the links point away
from the orthogonality center, and the QN index points into its node `qnnode(phi)`.

The layout depends only on the graph. Moving the orthogonality center moves the red node and
changes the directions of the links on the way, while the nodes stay in place:

```julia
orthogonalize!(phi, (3, 3); cutoff = 0.0)
draw_network(phi)
```

![The same network after moving its orthogonality center](../assets/figures/draw_fork_moved.svg)
*The same network after `orthogonalize!(phi, (3, 3))`. The links on the path from `(2, 1)` to
`(3, 3)` have reversed direction, and the QN index is still on `(2, 1)`.*

### Checking a graph before building a network

A graph can be drawn before a network is built on it, to check a structure made with
`attach_node!`, `insert_node!` or `attach_chain!`:

```julia
graph, site_to_node = binary_tree_graph(8)
attach_node!(graph, site_to_node, (1, 5), (2, 2); sites = [9, 10])
attach_chain!(graph, site_to_node, (2, 1), [11, 12, 13, 14]; layer = 4)

draw_network(graph, site_to_node)
```

![Drawing of a graph made by hand](../assets/figures/draw_graph.svg)
*A binary tree of 8 sites with a new node and a new chain: no graph function makes this
graph, so it is drawn as a tree with its central node on top.*

The graphs of `binary_tree_graph`, `chain_graph`, `fork_graph` and `star_graph` are recognized,
even when they are built by hand, and drawn with the layouts of the figures in
[Building loop-free networks](../tutorials/lftn_networks.md). Any other graph is drawn as a
tree: its central node ([`find_eccentric_central_node`](@ref)) is on top, each node is one row
below its neighbor toward the top, and the sites go from left to right in increasing order as
far as the graph allows. No two links or legs cross. Another node can be put on top, and any
graph can be drawn as a tree:

```julia
draw_network(graph, site_to_node; root = (2, 1))
draw_network(fork_graph([4, 4, 4])...; layout = :tree)
```

### Operators

An `LFTNO` or a `BTTNO` is drawn with squares and double legs, and the bond dimensions of the
operator on its links:

```julia
draw_network(H)
```

![Drawing of an operator](../assets/figures/draw_bttno.svg)
*The `BTTNO` of the Heisenberg chain of 8 sites: squares for the tensors, a double leg for the
two indices of each site, and the bond dimensions of the operator on its links.*

### Large networks and files

For a large network, the labels can be left out and the drawing made smaller. `write` saves
the drawing as an SVG file:

```julia
draw_network(psi; nodelabels = false, sitelabels = false, linkdims = false, scale = 0.6)
draw_network(psi; arrows = false)          # without the directions of the indices

write("psi.svg", draw_network(psi))
```

## Computing the entanglement across a link

A link is given by its two nodes. To cut the network between two nodes that are not
neighbors, for instance the node of site 5 and the node of site 12, take the first link on the
path between them, found with `nextnode_in_path`:

```julia
node = sitenode(psi, 5)
toward = nextnode_in_path(getgraph(psi), node, sitenode(psi, 12))
S = entropy(psi, LFTNLink(node, toward))
spec = bond_spectrum(psi, LFTNLink(node, toward); by_charge = true)
```

With `by_charge = true`, each eigenvalue is labeled by the QN of the sites on the side of the
first node of the link. `entropy(psi)` and `bond_spectrum(psi)` return a `Dict` with every
link; a link can be looked up with its nodes in either order.

## Computing the energy variance

A `BTTNO` or an `LFTNO` is applied to a network with `apply`. For a normalized state `psi`, the
energy variance $\langle H^2\rangle - \langle H\rangle^2$, which vanishes for an eigenstate,
follows from $\| H|\psi\rangle \|^2 = \langle\psi|H^2|\psi\rangle$ for a Hermitian $H$:

```julia
E = real(inner(psi, H, psi))
Hpsi = apply(H, psi; maxdim = 256, cutoff = 1e-12)
variance = norm(Hpsi)^2 - E^2
```

By default (`alg = "zipup"`), `apply` truncates each node as soon as it has been multiplied.
With `alg = "naive"`, it forms the exact product first and truncates afterwards, which is more
accurate but needs much more memory:

```julia
Hpsi = apply(H, psi; alg = "naive", maxdim = 256, cutoff = 1e-12)
```

[Operators and their application](../advanced/operators.md) explains how the product is
computed. For a `CouplingModel`, [`applyH`](@ref applyH(::CouplingModel, ::AbstractLFTN))
returns $H|\psi\rangle$ directly from the terms:

```julia
Hpsi = applyH(CouplingModel(os, sites), psi; maxdim = 256, cutoff = 1e-12)
```

## Adding networks

Networks with the same graph, the same sites on each node and the same symmetry sector can be
added, subtracted and multiplied by numbers. The tensors are joined into block-diagonal tensors,
which is exact, and every link is then truncated with `maxdim` and `cutoff`. The sum is not
normalized:

```julia
phi = psi + psi1                                       # cutoff = Float64_threshold()
phi = +(psi, 0.5 * psi1; maxdim = 64, cutoff = 1e-12)  # truncated
phi = -(psi, psi1; maxdim = 64, cutoff = 1e-12)
add!(phi, psi1; maxdim = 64, cutoff = 1e-12)           # in place: phi = phi + psi1
normalize!(phi)
```

Without truncation, the bond dimensions of the sum are the sums of those of the terms.
Networks in different sectors raise an error.

## Applying a Trotter step

[`apply`](@ref ITensors.product(::ITensor, ::AbstractLFTN)) applies a gate (an `ITensor` on any
number of sites) or a list of gates to a network, and returns a new network with the same
structure. A gate acts on the nodes on the paths between its sites, so a gate on sites that are
far apart in the tree costs more than one on sites of the same node. (TDVP needs no gates; see
[Time evolution on loop-free networks](../tutorials/lftn_tdvp.md).) One second-order Trotter step
$e^{-i H \delta t}$ of the Heisenberg chain is made of the two-site gates
$e^{-i h_j \delta t / 2}$, with
```math
h_j = \vec{S}_j \cdot \vec{S}_{j+1}
    = S^z_j S^z_{j+1} + \tfrac{1}{2} \left( S^+_j S^-_{j+1} + S^-_j S^+_{j+1} \right) .
```
The gates are built with `op` and `exp` of ITensors:

```julia
dt = 0.05
gates = ITensor[]
for j = 1 : N - 1
    hj = op("Sz", sites, j) * op("Sz", sites, j + 1) +
         0.5 * op("S+", sites, j) * op("S-", sites, j + 1) +
         0.5 * op("S-", sites, j) * op("S+", sites, j + 1)
    push!(gates, exp(-0.5im * dt * hj))
end
append!(gates, reverse(gates))    # forward and backward: second order

psi_t = apply(gates, psi; maxdim = 64, cutoff = 1e-12)
```

## Applying a gate that changes the symmetry sector

A gate with a QN flux, such as $S^+$, moves the network to another symmetry sector. The result
is not normalized unless `normalize = true` is given:

```julia
psi_up = apply(op("S+", sites, 5), psi; normalize = true)
```

## Writing a sweep by hand

`dmrg1`, `dmrg!` and `fullsweep!` run the sweeps by themselves. A sweep written by hand, along
the default path and back and without noise, updates one node at a time.
[`update_position!`](@ref update_position!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any, ::LFTNNode))
first moves the orthogonality center to the node:

```julia
sysenv = StateEnvs(psi0, H)
path = default_sweeppath(psi0)

for node in path                 # first half sweep
    energy, truncerr = update_position!(sysenv, eig_solver, node;
                                        maxdim = 64, cutoff = 1e-12)
end
for node in reverse(path)        # second half sweep
    energy, truncerr = update_position!(sysenv, eig_solver, node;
                                        maxdim = 64, cutoff = 1e-12)
end
```

`update_position!` returns the energy and the largest truncation error of the moves of the
center. It truncates these moves with `maxdim` and `cutoff`; `fullsweep!` without noise
truncates them with `maxdim` only.

## Enlarging one link

Updates of single nodes do not change the bond dimension of the links.
[`subspace_expand!`](@ref) enlarges the link between the orthogonality center `node` and a
neighbor `nextnode`: it adds to the link new basis states, padding the tensors of both nodes
with random tensors whose norm, relative to the tensor, is `noise`. Afterwards,
 - the environments of the link are out of date and must be discarded;
 - the network has no orthogonality center, since neither tensor is an isometry anymore.
   `nextnode` is declared the center, so that the next update, at `node`, moves the center back
   by orthogonalizing only the tensor of `nextnode`, which restores the canonical form;
 - the two nodes are updated alternately. As in
   `fullsweep!`, the link keeps the added states during the first updates and is truncated
   back to `maxdim` by the last one.

This is what [`fullsweep!`](@ref fullsweep!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any, ::SweepData))
does at every node while the noise is on, so that `dmrg1` and `dmrg!` need no such code.
Written by hand, with the `StateEnvs` `sysenv` of the previous section;
[`invalidate_env!`](@ref invalidate_env!(env::LFTNProjCouplingModel, link::LFTNLink)) discards
the environments of a link whose tensors have changed:

```julia
node = (2, 1)
nextnode = (3, 1)                 # a neighbor of node
maxadd = 16                       # at most this many states are added to the link
noiselevel = 1e-4
chi = 64                          # final bond dimension of the link

move_center!(sysenv, node)
subspace_expand!(sysenv.psi, node, nextnode, maxadd, noiselevel)

# the tensors on both sides of the link have changed
invalidate_env!(sysenv.PH, LFTNLink(node, nextnode))
sysenv.psi.orthocenter = nextnode

# alternate updates of the two nodes, starting with node, as in fullsweep!
update_position!(sysenv, eig_solver, node; maxdim = chi + maxadd, cutoff = 1e-12)
update_position!(sysenv, eig_solver, nextnode; maxdim = chi + maxadd ÷ 2, cutoff = 1e-12)
update_position!(sysenv, eig_solver, node; maxdim = chi + maxadd ÷ 2, cutoff = 1e-12)
update_position!(sysenv, eig_solver, nextnode; maxdim = chi, cutoff = 1e-12)
```

## Enlarging every link at once

[`krylov_extend!(psi, H)`](@ref krylov_extend!(::AbstractLFTN, ::Any)), the Global Subspace
Expansion, enlarges every link of a network without environments, with the directions of the
Krylov vectors $H|\psi\rangle$, $H^2|\psi\rangle$ and so on. The state does not change, and
its orthogonality center ends at the first node of the default sweep path. `H` can be a
`BTTNO`, an `LFTNO` or a `CouplingModel`. This prepares, for instance, a network of small bond
dimension for single-site TDVP, which cannot enlarge the links by itself:

```julia
phi = copy(psi)
krylov_extend!(phi, H; extension_applyH_maxdim = 64, extension_maxdim = 16)
```

`krylov_extend!(sysenv)` and `krylov_extend!(engine)` do the same inside a `StateEnvs` and a
`TDVPEngine`, and recompute the environments; see
[DMRG on loop-free networks](../tutorials/lftn_dmrg.md#Global-Subspace-Expansion) and
[Time evolution on loop-free networks](../tutorials/lftn_tdvp.md). Always give
`extension_maxdim` (see [Choosing the parameters](parameters.md#Global-Subspace-Expansion)).
