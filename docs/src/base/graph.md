# Graph

An undirected graph with nodes of any type. It holds the structure of a loop-free tensor
network, whose nodes are [`LFTNNode`](@ref)s. The functions that build the graphs of common
networks are listed in [Generating networks and graphs](../lftn/generators.md).

**On this page:** [`Graph`](@ref Graph), [`getnodes`](@ref getnodes(graph::Graph{T}) where T), [`hasnode`](@ref hasnode(graph::Graph{T}, node::T) where T), [`addnode!`](@ref addnode!(graph::Graph{T}, node::T) where T), [`addedge!`](@ref addedge!(graph::Graph{T}, node1::T, node2::T) where T), [`removeedge!`](@ref removeedge!(graph::Graph{T}, node1::T, node2::T) where T), [`isneighbor`](@ref isneighbor(graph::Graph{T}, node1::T, node2::T) where T), [`bfs`](@ref bfs(graph::Graph{T}, source::T, destination::Union{Nothing, T} = nothing) where T), [`nodes_from_bfs`](@ref nodes_from_bfs(graph::Graph{T}, source::T;reverse::Bool = false) where T), [`shortest_path`](@ref shortest_path(graph::Graph{T}, source::T, destination::T) where T), [`nextnode_in_path`](@ref nextnode_in_path(graph::Graph{T}, source::T, destination::T, n=1) where T), [`has_cycle`](@ref has_cycle(graph::Graph{T}) where T), [`find_sum_central_node`](@ref find_sum_central_node(graph::Graph{T}, nodes::Union{Nothing, Set{T}} = nothing) where T), [`find_eccentric_central_node`](@ref find_eccentric_central_node(graph::Graph{T}, nodes::Union{Nothing, Set{T}} = nothing) where T).

## Type and construction

```@docs
Graph
Graph{T}() where T
Graph{T}(nodes::Set{T}) where T
Base.copy(graph::Graph{T}) where T
Base.:(==)(graph1::Graph{T}, graph2::Graph{T}) where T
```

## Nodes and edges

```@docs
getnodes(graph::Graph{T}) where T
hasnode(graph::Graph{T}, node::T) where T
addnode!(graph::Graph{T}, node::T) where T
addedge!(graph::Graph{T}, node1::T, node2::T) where T
removeedge!(graph::Graph{T}, node1::T, node2::T) where T
isneighbor(graph::Graph{T}, node1::T, node2::T) where T
Base.getindex(graph::Graph{T}, node::T) where T
Base.setindex!(graph::Graph{T}, neighbors::Set{T}, node::T) where T
```

## Searches and paths

```@docs
bfs(graph::Graph{T}, source::T, destination::Union{Nothing, T} = nothing) where T
nodes_from_bfs(graph::Graph{T}, source::T;reverse::Bool = false) where T
shortest_path(graph::Graph{T}, source::T, destination::T) where T
nextnode_in_path(graph::Graph{T}, source::T, destination::T, n=1) where T
has_cycle(graph::Graph{T}) where T
```

## Central nodes

```@docs
find_sum_central_node(graph::Graph{T}, nodes::Union{Nothing, Set{T}} = nothing) where T
find_eccentric_central_node(graph::Graph{T}, nodes::Union{Nothing, Set{T}} = nothing) where T
```
