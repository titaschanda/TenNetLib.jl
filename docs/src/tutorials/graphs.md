# Networks on any loop-free graph

An `LFTN` is a tensor network on any graph without loops: a fork tensor network, a star, a
chain, a binary tree with extra nodes, or any tree written by hand. Sites can sit on any node,
including the inner ones. Every algorithm of [Tree tensor networks](trees.md) works for an
`LFTN` in the same way. All the examples on this page can be run one after the other.

```julia
using ITensors, ITensorMPS, TenNetLib
```

## The structure of a network

The structure is given by two objects:
 - `graph::Graph{LFTNNode}`: the nodes and their links. A node is a pair of integers
   `(ll, nn)`, which can be chosen freely (except `(0, n)`, reserved for the sites).
 - `sitenodes::Dict{Int, LFTNNode}`: the node of each site, `sitenodes[n] = node`.

The graph must be connected and have no loops, and every leaf of the graph must hold at least
one site. A node with only two legs (links and sites) is allowed, but it is redundant and can
keep the bonds from growing: a warning is printed.

The functions below build common graphs, or change a graph and its `sitenodes` together. A
graph can also be written by hand, see below.

## Ready-made graphs

### A binary tree with a node on top

`binary_tree_graph(N; topsites = k)` is the binary tree of $N$ sites, with a new top node that
holds $k$ more sites, $N + 1, \ldots, N + k$, between the two top nodes. For example, a central
spin (site 9) coupled to a bath of 8 spins:

![Binary tree with a top node](../assets/figures/bttn_top.svg)

```julia
graph, sitenodes = binary_tree_graph(8; topsites = 1)
sitenodes[9]   # (3, 1)
```

### Fork tensor networks

`fork_graph(armlengths)` builds a fork tensor network: a backbone of nodes `(a, 1)`, each with
one site (e.g., an impurity orbital), and an arm of nodes `(a, 2), (a, 3), ...` hanging from it
(e.g., its bath). The arm `a` holds `armlengths[a]` sites, numbered arm by arm from the
backbone outwards; the last node of an arm holds two sites.

![Fork tensor network](../assets/figures/fork.svg)

```julia
graph, sitenodes = fork_graph([4, 4, 4])
```

### Stars and chains

`star_graph(armlengths; centersites)` builds a center node with arms, and `chain_graph(N)` a
chain of nodes, which is the same network as an MPS:

| `star_graph([3, 3, 3]; centersites = 1)` | `chain_graph(8)` |
|:---:|:---:|
| ![Star](../assets/figures/star.svg) | ![Chain](../assets/figures/chain.svg) |

## Building blocks

Three functions change a graph and its `sitenodes`, so that any tree can be grown from a
simple one:
 - `attach_node!(graph, sitenodes, node, parent; sites)`: a new leaf `node`, joined to
   `parent`, with the given `sites`;
 - `insert_node!(graph, sitenodes, node, node1, node2; sites)`: a new `node` on the link
   between `node1` and `node2`;
 - `attach_chain!(graph, sitenodes, parent, sites; layer)`: a chain of new nodes
   `(layer, ...)` hanging from `parent`, one site per node (the last node holds two).

For example, a binary tree of 8 sites with a chain of 4 more sites hanging from its top:

```julia
graph, sitenodes = binary_tree_graph(8)
newnodes = attach_chain!(graph, sitenodes, (2, 1), [9, 10, 11, 12]; layer = 3)
newnodes                       # [(3, 1), (3, 2), (3, 3)]

# The same as `binary_tree_graph(8; topsites = 1)`
graph2, sitenodes2 = binary_tree_graph(8)
insert_node!(graph2, sitenodes2, (3, 1), (2, 1), (2, 2); sites = [9])
```

## A graph by hand

A graph is made with `addnode!` and `addedge!`, and the node of each site is set in a `Dict`.
Here is a tree with a node that holds no site and has four links, and a site on an inner node:

```julia
graph = Graph{LFTNNode}()
for (a, b) in (((1, 1), (2, 1)), ((1, 2), (2, 1)), ((1, 3), (2, 1)), ((2, 1), (2, 2)))
    addedge!(graph, a, b)
end
sitenodes = Dict(1 => (1, 1), 2 => (1, 1), 3 => (1, 2), 4 => (1, 2), 5 => (1, 3),
                 6 => (1, 3), 7 => (2, 2), 8 => (2, 2), 9 => (2, 2))
```

## Ground states on any graph

`random_lftn` makes a random network on a graph, and `LFTNO` an operator with the same
structure. Everything else is as for a `BTTN`. As an example, the central spin model: the
spin 9 on the top node couples to the 8 spins of the bath, which form a Heisenberg chain:

```julia
graph, sitenodes = binary_tree_graph(8; topsites = 1)
sites = siteinds("S=1/2", 9; conserve_qns = true)

os = OpStrings()
for j = 1 : 7
    os += 1.0, "Sz" => j, "Sz" => j + 1
    os += 0.5, "S+" => j, "S-" => j + 1
    os += 0.5, "S-" => j, "S+" => j + 1
end
for j = 1 : 8   # the central spin
    os += 0.5, "Sz" => 9, "Sz" => j
    os += 0.25, "S+" => 9, "S-" => j
    os += 0.25, "S-" => 9, "S+" => j
end

psi0 = random_lftn(sites, graph, sitenodes; linkdims = 8, qn = QN("Sz", 1))
H = LFTNO(os, sites, graph, sitenodes)       # or LFTNO(os, psi0)

params = DMRGParams(; maxdim = [16, 32], nsweeps = [4, 6], cutoff = 1e-14,
                    noise = [1e-3, 1e-5], noisedecay = 2.0, disable_noise_after = [3, 4])
en, psi = dmrg1(psi0, H, params; outputlevel = 0)
measure(psi, ["Sz" => 9, "Sz" => 1])
```

The fork tensor network works in the same way, here for three Heisenberg chains joined at
their first sites:

```julia
graph, sitenodes = fork_graph([4, 4, 4])
sites = siteinds("S=1/2", 12; conserve_qns = true)
os = OpStrings()
for arm = 0 : 2, j = 1 : 3
    i = 4 * arm + j
    os += 1.0, "Sz" => i, "Sz" => i + 1
    os += 0.5, "S+" => i, "S-" => i + 1
    os += 0.5, "S-" => i, "S+" => i + 1
end
for (a, b) in ((1, 5), (5, 9))   # the backbone
    os += 1.0, "Sz" => a, "Sz" => b
    os += 0.5, "S+" => a, "S-" => b
    os += 0.5, "S-" => a, "S+" => b
end
psi0 = random_lftn(sites, graph, sitenodes; linkdims = 8, qn = QN("Sz", 0))
en, psi = dmrg1(psi0, LFTNO(os, psi0), params; outputlevel = 0)
```

## The sweep path

By default, a sweep visits the nodes in a depth-first order from one end of the graph
(`default_sweeppath`). Any path that visits every node can be given instead, with the option
`sweeppath`:

```julia
path = default_sweeppath(psi0)
en, psi = dmrg1(psi0, LFTNO(os, psi0), params; sweeppath = reverse(path), outputlevel = 0)
```

## `LFTN` and `BTTN`

A `BTTN` is an `LFTN` with the structure of `binary_tree_graph`, and the two convert into each
other with `LFTN(psi)` and `BTTN(psi)`. `BTTN(psi)` checks the structure, so a network built on
`binary_tree_graph(8; topsites = 1)` stays an `LFTN`. A `BTTNO` needs a `BTTN`; an `LFTNO` works
for both.
