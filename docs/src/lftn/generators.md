# Generating networks and graphs

Functions that build the graphs of common shapes (binary tree, chain, fork and star), add
nodes to a graph, and build random networks on a graph (`random_lftn`, `random_bttn`). The
tutorial [building networks](tutorial_networks.md) shows the graphs that they build. The
type of the graphs and its functions are on the page [LFTNGraph](../base/graph.md).

**On this page:** [`binary_tree_graph`](@ref binary_tree_graph(numsites::Int; topsites::Int = 0)), [`chain_graph`](@ref chain_graph(numsites::Int)), [`fork_graph`](@ref fork_graph(armlengths::Vector{Int})), [`star_graph`](@ref star_graph(armlengths::Vector{Int}; centersites::Int = 0)), [`attach_node!`](@ref attach_node!(graph::LFTNGraph{LFTNNode}, site_to_node::Dict{Int, LFTNNode}, node::LFTNNode, parent::LFTNNode; sites::Vector{Int} = Int[])), [`insert_node!`](@ref insert_node!(graph::LFTNGraph{LFTNNode}, site_to_node::Dict{Int, LFTNNode}, node::LFTNNode, node1::LFTNNode, node2::LFTNNode; sites::Vector{Int} = Int[])), [`attach_chain!`](@ref attach_chain!(graph::LFTNGraph{LFTNNode}, site_to_node::Dict{Int, LFTNNode}, parent::LFTNNode, sites::Vector{Int}; layer::Int)), [`random_lftn`](@ref random_lftn), [`random_bttn`](@ref random_bttn).

## Graphs

```@docs
binary_tree_graph(numsites::Int; topsites::Int = 0)
```

```@docs
chain_graph(numsites::Int)
fork_graph(armlengths::Vector{Int})
star_graph(armlengths::Vector{Int}; centersites::Int = 0)
```

## Adding nodes to a graph

```@docs
attach_node!(graph::LFTNGraph{LFTNNode}, site_to_node::Dict{Int, LFTNNode}, node::LFTNNode, parent::LFTNNode; sites::Vector{Int} = Int[])
insert_node!(graph::LFTNGraph{LFTNNode}, site_to_node::Dict{Int, LFTNNode}, node::LFTNNode, node1::LFTNNode, node2::LFTNNode; sites::Vector{Int} = Int[])
attach_chain!(graph::LFTNGraph{LFTNNode}, site_to_node::Dict{Int, LFTNNode}, parent::LFTNNode, sites::Vector{Int}; layer::Int)
```

## Random networks

```@docs
random_lftn
```

```@docs
random_bttn
```
