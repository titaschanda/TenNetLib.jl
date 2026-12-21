# LFTNGraph

An undirected graph with nodes of any type. It holds the structure of a loop-free tensor
network, whose nodes are [`LFTNNode`](@ref)s. The functions that build the graphs of common
networks are listed in [Generating networks and graphs](../lftn/generators.md).

**On this page:** [`LFTNGraph`](@ref LFTNGraph), [`getnodes`](@ref getnodes(graph::LFTNGraph{T}) where T), [`hasnode`](@ref hasnode(graph::LFTNGraph{T}, node::T) where T), [`addnode!`](@ref addnode!(graph::LFTNGraph{T}, node::T) where T), [`addedge!`](@ref addedge!(graph::LFTNGraph{T}, node1::T, node2::T) where T), [`removeedge!`](@ref removeedge!(graph::LFTNGraph{T}, node1::T, node2::T) where T), [`isneighbor`](@ref isneighbor(graph::LFTNGraph{T}, node1::T, node2::T) where T), [`bfs`](@ref bfs(graph::LFTNGraph{T}, source::T, destination::Union{Nothing, T} = nothing) where T), [`nodes_from_bfs`](@ref nodes_from_bfs(graph::LFTNGraph{T}, source::T;reverse::Bool = false) where T), [`shortest_path`](@ref shortest_path(graph::LFTNGraph{T}, source::T, destination::T) where T), [`nextnode_in_path`](@ref nextnode_in_path(graph::LFTNGraph{T}, source::T, destination::T, n=1) where T), [`has_cycle`](@ref has_cycle(graph::LFTNGraph{T}) where T), [`find_sum_central_node`](@ref find_sum_central_node(graph::LFTNGraph{T}, nodes::Union{Nothing, Set{T}} = nothing) where T), [`find_eccentric_central_node`](@ref find_eccentric_central_node(graph::LFTNGraph{T}, nodes::Union{Nothing, Set{T}} = nothing) where T).

## Type and construction

```@docs
LFTNGraph
LFTNGraph{T}() where T
LFTNGraph{T}(nodes::Set{T}) where T
Base.copy(graph::LFTNGraph{T}) where T
Base.:(==)(graph1::LFTNGraph{T}, graph2::LFTNGraph{T}) where T
```

## Nodes and edges

```@docs
getnodes(graph::LFTNGraph{T}) where T
hasnode(graph::LFTNGraph{T}, node::T) where T
addnode!(graph::LFTNGraph{T}, node::T) where T
addedge!(graph::LFTNGraph{T}, node1::T, node2::T) where T
removeedge!(graph::LFTNGraph{T}, node1::T, node2::T) where T
isneighbor(graph::LFTNGraph{T}, node1::T, node2::T) where T
Base.getindex(graph::LFTNGraph{T}, node::T) where T
Base.setindex!(graph::LFTNGraph{T}, neighbors::Set{T}, node::T) where T
```

## Searches and paths

```@docs
bfs(graph::LFTNGraph{T}, source::T, destination::Union{Nothing, T} = nothing) where T
nodes_from_bfs(graph::LFTNGraph{T}, source::T;reverse::Bool = false) where T
shortest_path(graph::LFTNGraph{T}, source::T, destination::T) where T
nextnode_in_path(graph::LFTNGraph{T}, source::T, destination::T, n=1) where T
has_cycle(graph::LFTNGraph{T}) where T
```

## Central nodes

```@docs
find_sum_central_node(graph::LFTNGraph{T}, nodes::Union{Nothing, Set{T}} = nothing) where T
find_eccentric_central_node(graph::LFTNGraph{T}, nodes::Union{Nothing, Set{T}} = nothing) where T
```
