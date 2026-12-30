# Tutorial: building networks

This tutorial shows how to describe the structure of a loop-free network, which graphs the
library provides, how to make a network and its Hamiltonian, and how to draw them. The next
tutorial, [DMRG on a binary tree](tutorial_dmrg.md), finds a ground state with them.

In a loop-free network, each tensor sits on a node of the graph. Two neighboring nodes are
joined by a link, and their tensors share an index, the link index. Its dimension is the bond
dimension of the link. The physical index of each site is a leg of exactly one tensor. Any
node can carry sites, including an inner one. A node can also carry none:

![A loop-free tensor network](../assets/figures/lftn_example.svg)
*A loop-free tensor network of 9 sites on 5 nodes, labeled `(ll, nn)` (see below). The node
`(2, 1)` carries no site.*

TenNetLib.jl has two types of loop-free networks, both subtypes of [`AbstractLFTN`](@ref):
 - [`LFTN`](@ref), a network on any loop-free graph;
 - [`BTTN`](@ref), a binary tree tensor network.

## The structure of a network

The structure of a network is given by two objects.

The first is an [`LFTNGraph`](@ref) of nodes. A node is a pair of integers `(ll, nn)`, of type
[`LFTNNode`](@ref). The labels can be chosen freely, within the rules listed below.

The second is a `Dict{Int, LFTNNode}`, which we call `site_to_node`. It gives for each site the
node it belongs to: `site_to_node[n] == (ll, nn)` means that the physical index of site `n` is
a leg of the tensor on node `(ll, nn)`.

The network in the figure above has 9 sites on 5 nodes. Its structure is written with
[`addedge!`](@ref):

```julia
graph = LFTNGraph{LFTNNode}()
addedge!(graph, (1, 1), (2, 1))
addedge!(graph, (1, 2), (2, 1))
addedge!(graph, (1, 3), (2, 1))
addedge!(graph, (2, 1), (2, 2))

site_to_node = Dict(1 => (1, 1), 2 => (1, 1),
                    3 => (1, 2), 4 => (1, 2),
                    5 => (1, 3), 6 => (1, 3),
                    7 => (2, 2), 8 => (2, 2), 9 => (2, 2))
```

Here the node `(2, 1)` carries no site. A structure is valid if it
 - is connected and has no loops;
 - puts every site on exactly one node;
 - has at least one site on every leaf, since a leaf without sites would only add a redundant
   tensor;
 - does not use the labels `(0, n)`, which are reserved for the sites.

## Graphs provided by the library

The functions below return a graph together with its `site_to_node`.

### Binary trees

[`binary_tree_graph(N)`](@ref binary_tree_graph) returns the binary tree of a `BTTN` of `N`
sites. The sites are on the nodes of the lowest layer, two on each node. Every layer has half
as many nodes as the layer below, up to the two top nodes, which are joined to each other.
The node `(ll, nn)` is node `nn` of layer `ll`, with the layers counted from the bottom:

```julia
graph, site_to_node = binary_tree_graph(16)
```

![Binary tree of 16 sites](../assets/figures/bttn_16.svg)
*`binary_tree_graph(16)`: the sites hang from the lowest layer, two on each node.*

`N` does not have to be a power of 2. If it is not, some nodes of the lowest layer are left
out, and their sites are attached to their parent nodes in the layer above. The dashed circles
in the figure mark the nodes that are left out:

```julia
graph, site_to_node = binary_tree_graph(12)
```

![Binary tree of 12 sites](../assets/figures/bttn_12.svg)
*`binary_tree_graph(12)`: dashed circles mark the nodes that are left out.*

With `topsites = k`, a new node is put between the two top nodes (blue in the figure). It
carries `k` more sites, numbered `N + 1` to `N + k`. The result is no longer a binary tree, so
it is used with `LFTN` and `LFTNO`:

```julia
graph, site_to_node = binary_tree_graph(8; topsites = 1)
```

![Binary tree of 8 sites with a top node](../assets/figures/bttn_top.svg)
*`binary_tree_graph(8; topsites = 1)`: the new top node (blue) carries site 9.*

### Fork tensor networks

Fork tensor networks are used, for example, for impurity models, with one arm for each
impurity orbital and its bath. [`fork_graph`](@ref) returns the graph of a fork tensor
network. It has a backbone of nodes `(1, 1)`, `(2, 1)`, ..., one for each arm. Each backbone
node carries the first site of its arm. The rest of the arm hangs from it, with one site on
each node and two on the last node.

The node `(a, n)` is node `n` of arm `a`, counted from the backbone. The sites are numbered
arm by arm, starting at the backbone. In the figure, the backbone nodes are blue:

```julia
graph, site_to_node = fork_graph([4, 4, 4])
```

![Fork tensor network](../assets/figures/fork.svg)
*`fork_graph([4, 4, 4])`: three arms of four sites; the backbone is blue.*

### Stars

[`star_graph`](@ref) returns the graph of a star: a center node with arms around it. The
center node (blue in the figure) carries `centersites` sites. For `A` arms, the center is the
node `(A + 1, 1)`, and the node `(a, n)` is node `n` of arm `a`, counted from the center:

```julia
graph, site_to_node = star_graph([3, 3, 3]; centersites = 1)
```

![Star](../assets/figures/star.svg)
*`star_graph([3, 3, 3]; centersites = 1)`: three arms around a center node (blue) with one
site.*

### Chains

[`chain_graph`](@ref) returns the graph of a chain, with one site on each node and two on each
end node. A network on this graph is equivalent to an MPS:

```julia
graph, site_to_node = chain_graph(8)
```

![Chain](../assets/figures/chain.svg)
*`chain_graph(8)`: the graph of a chain; a network on it is equivalent to an MPS.*

### Adding nodes

Three functions change a graph and its `site_to_node` together:
 - [`attach_node!`](@ref) adds a new node joined to an existing one;
 - [`attach_chain!`](@ref) attaches a chain of new nodes to an existing node, with one site on
   each node and the last two sites on the last node;
 - [`insert_node!`](@ref) puts a new node on an existing link.

After such changes, the graph of a binary tree is no longer a binary tree, so it is used with
`LFTN` and `LFTNO`:

```julia
graph, site_to_node = binary_tree_graph(8)

# new node (1, 5) with sites 9 and 10, joined to (2, 2)
attach_node!(graph, site_to_node, (1, 5), (2, 2); sites = [9, 10])

# a chain of new nodes in layer 4 for sites 11 to 14, attached to (2, 1)
attach_chain!(graph, site_to_node, (2, 1), [11, 12, 13, 14]; layer = 4)
```

![A binary tree with a new node and a new chain](../assets/figures/draw_graph.svg)
*The graph made by the code above, drawn by `draw_network(graph, site_to_node)` (see
[Drawing a network](#Drawing-a-network)). It is no longer a binary tree, so it is drawn as a
tree with its central node on top.*

With `insert_node!`, a new node with site 17 goes on the link between the two top nodes of a
binary tree of 16 sites, as `binary_tree_graph(16; topsites = 1)` does:

```julia
graph, site_to_node = binary_tree_graph(16)
insert_node!(graph, site_to_node, (4, 1), (3, 1), (3, 2); sites = [17])
```

## Random networks

[`random_lftn`](@ref) returns a network with random tensors on a given structure.
[`random_bttn`](@ref) returns a `BTTN` with random tensors on the graph of
`binary_tree_graph(N)`. With QN-conserving sites, the named argument `qn` sets the symmetry
sector:

```julia
N = 16
sites = siteinds("S=1/2", N; conserve_qns = true)

graph, site_to_node = fork_graph([8, 8])
psi_fork = random_lftn(sites, graph, site_to_node; linkdims = 32, qn = QN("Sz", 0))

psi_tree = random_bttn(sites; linkdims = 32, qn = QN("Sz", 0))
```

ITensors stores $2S^z$ in the `QN`, so `QN("Sz", 0)` is the sector $S^z = 0$ and
`QN("Sz", 2)` the sector $S^z = 1$. All tensors of a network have zero flux, i.e., none of
them changes the quantum numbers. The sector is fixed instead by an extra index of dimension
one, the QN index. It is tagged `"QN"`, carries `qn` and sits on one of the nodes.

## The Hamiltonian

The Hamiltonian is written as an `OpStrings`, as for an MPS. It is then converted to an
operator with the same structure as the network: an [`LFTNO`](@ref) for an `LFTN` and a
[`BTTNO`](@ref) for a `BTTN`. For the Heisenberg chain,
```math
H = \sum_{j=1}^{N-1} \vec{S}_j \cdot \vec{S}_{j+1}
  = \sum_{j=1}^{N-1} \left[ S^z_j S^z_{j+1} + \tfrac{1}{2} \left( S^+_j S^-_{j+1} + S^-_j S^+_{j+1} \right) \right] ,
```
the operators of the two networks above are:

```julia
os = OpStrings()
for j = 1 : N - 1
    os += 1.0, "Sz" => j, "Sz" => j + 1
    os += 0.5, "S+" => j, "S-" => j + 1
    os += 0.5, "S-" => j, "S+" => j + 1
end

H_fork = LFTNO(os, psi_fork)
H_tree = BTTNO(os, psi_tree)
```

The operator can also be built from the structure alone, before the network exists, with
`LFTNO(os, sites, graph, site_to_node)`.
[Operators on loop-free networks](advanced.md#Operators-on-loop-free-networks) shows drawings
of such operators and explains how they are built.

## Drawing a network

[`draw_network`](@ref draw_network(::AbstractLFTN)) draws a network, an operator or a graph:
the nodes with their labels, the links with their bond dimensions, and a leg with the site
number for each site. Graphs made by the functions above are drawn in the layouts of the
figures on this page. Any other graph is drawn as a tree. Jupyter, Pluto and VS Code show the
drawing as an image:

```julia
draw_network(psi_fork)
draw_network(H_tree)
draw_network(graph, site_to_node)  # a graph, before a network is built on it
```

## Where to go next

The [how-to guides for loop-free networks](howto.md) build on these objects, one task per
section:

 - [drawing a network](howto.md#Drawing-a-network): how to read the marks of the
   orthogonality center and of the QN index, and the options of the drawings;
 - [inspecting a network](howto.md#Inspecting-a-network): the node of a site, the sites of a
   node, the tensors and the bond dimensions;
 - [running DMRG on another graph](howto.md#Running-DMRG-on-another-graph).

**Next:** [Tutorial: DMRG on a binary tree](tutorial_dmrg.md).
