
#################################################################################

"""
    mutable struct Graph{T}
        nodes::Set{T}
        edges::Dict{T, Set{T}}
    end

Undirected graph where nodes are of type `T`.
 - `nodes::Set{T}`: The nodes of the graph.
 - `edges::Dict{T, Set{T}}`: The neighbors of each node.
"""
mutable struct Graph{T}
    nodes::Set{T}
    edges::Dict{T, Set{T}}
end

#################################################################################

"""
    function Graph{T}()

Constructor of an empty `Graph`.
"""
Graph{T}() where T = Graph{T}(Set{T}(), Dict{T, Set{T}}())

#################################################################################

"""
    function Graph{T}(nodes::Set{T}) where T
    function Graph{T}(nodes::Vector{T}) where T

Constructor of a `Graph` with the given `nodes` and no edges.
"""
Graph{T}(nodes::Set{T}) where T =
    Graph{T}(nodes, Dict(key => Set{T}() for key in nodes))

Graph{T}(nodes::Vector{T}) where T = Graph{T}(Set(nodes))

#################################################################################

"""
    function Base.copy(graph::Graph{T}) where T

Shallow copy of `Graph`.
"""
function Base.copy(graph::Graph{T}) where T
    newedges = Dict{T, Set{T}}()
    for (key, value) in graph.edges
        newedges[key] = Base.copy(value)
    end
    return Graph{T}(Base.copy(graph.nodes), newedges)
end

#################################################################################

"""
    function Base.getindex(graph::Graph{T}, node::T) where T

Returns the set of neighbors of `node`.
"""
Base.getindex(graph::Graph{T}, node::T) where T =
    Base.getindex(graph.edges, node)

#################################################################################

"""
    function Base.setindex!(graph::Graph{T}, neighbors::Set{T}, node::T) where T
    function Base.setindex!(graph::Graph{T}, neighbors::Vector{T}, node::T) where T

Sets the neighbors of `node`: its edges are replaced by edges to each node in `neighbors`.
The nodes that are not in the `Graph` are added.
"""
function Base.setindex!(graph::Graph{T}, neighbors::Set{T}, node::T) where T
    if node in neighbors
        error("`setindex!()`: Cannot add an edge between `node=$node` and itself !!")
    end
    if hasnode(graph, node)
        for x in graph.edges[node]
            delete!(graph.edges[x], node)
        end
    end
    addnode!(graph, node)
    empty!(graph.edges[node])
    for x in neighbors
        addedge!(graph, node, x)
    end
    return graph
end

Base.setindex!(graph::Graph{T}, neighbors::Vector{T}, node::T) where T =
    Base.setindex!(graph, Set(neighbors), node)

#################################################################################

"""
    function Base.:(==)(graph1::Graph{T}, graph2::Graph{T}) where T

Returns whether the two graphs have the same nodes and edges.
"""
Base.:(==)(graph1::Graph{T}, graph2::Graph{T}) where T =
    graph1.nodes == graph2.nodes &&
    graph1.edges == graph2.edges

#################################################################################

"""
    function getnodes(graph::Graph{T}) where T

Returns a shallow copy of the set of nodes of the `Graph`.
"""
getnodes(graph::Graph{T}) where T = copy(graph.nodes)

#################################################################################

"""
    function hasnode(graph::Graph{T}, node::T) where T

Checks whether a node is in the `Graph`.
"""
hasnode(graph::Graph{T}, node::T) where T = node in graph.nodes

#################################################################################

"""
    function addnode!(graph::Graph{T}, node::T) where T

Adds a node to the `Graph`.
"""
function addnode!(graph::Graph{T}, node::T)::Nothing where T
    if !hasnode(graph, node)
        push!(graph.nodes, node)
        graph.edges[node] = Set{T}()
    end
    return nothing
end

#################################################################################

"""
    function addedge!(graph::Graph{T}, node1::T, node2::T) where T

Adds an edge between `node1` and `node2`. If `node1` or `node2` is not present in
the `Graph`, it is added. If `node1` and `node2` are the same, raises an error.
"""
function addedge!(graph::Graph{T}, node1::T, node2::T)::Nothing where T
    if node1 == node2
        error("`addedge!()`: Cannot add an edge between `node=$node1` and itself !!")
    end

    addnode!(graph, node1)
    addnode!(graph, node2)
    push!(graph.edges[node1], node2)
    push!(graph.edges[node2], node1)
    return nothing
end

#################################################################################

"""
    function removeedge!(graph::Graph{T}, node1::T, node2::T) where T

Removes the edge between `node1` and `node2`. If `node1` or `node2` is not present in
the `Graph`, raises an error. If the edge does not exist, nothing is changed.
"""
function removeedge!(graph::Graph{T}, node1::T, node2::T)::Nothing where T
    if !hasnode(graph, node1) || !hasnode(graph, node2)
        error("`removeedge!()`: `node1=$node1` and/or `node2=$node2` do not exist in the graph !!")
    end

    delete!(graph[node1], node2)
    delete!(graph[node2], node1)

    return nothing
end

#################################################################################

"""
    function isneighbor(graph::Graph{T}, node1::T, node2::T)::Bool where T

Checks whether `node1` and `node2` are connected by an edge.
"""
function isneighbor(graph::Graph{T}, node1::T, node2::T)::Bool where T
    if !hasnode(graph, node1)
        error("`isneighbor()`: Input `node=$node1` does not exist in the `Graph` !!")
    end
    if !hasnode(graph, node2)
        error("`isneighbor()`: Input `node=$node2` does not exist in the `Graph` !!")
    end
    return node2 in graph[node1] && node1 in graph[node2]
end

#################################################################################

"""
    function bfs(graph::Graph{T},
                 source::T,
                 destination::Union{Nothing, T} = nothing) where T

Performs a breadth-first search from `source`, stopping when `destination` (if given) is
reached.

#### Return values:
 - `::Dict{T, Int}`: Distance of each reached node from `source`.
 - `::Dict{T, T}`: Parent of each reached node in the search tree.
"""
function bfs(graph::Graph{T},
             source::T,
             destination::Union{Nothing, T} = nothing
             )::Tuple{Dict{T, Int}, Dict{T, T}} where T

    q = Deque{T}()
    push!(q, source)
    visited = Set{T}()
    parents = Dict{T, T}()
    distances = Dict{T, Int}()
    distances[source] = 0

    push!(visited, source)

    while !isempty(q)
        node = first(q)
        popfirst!(q)
        for neighbor in graph[node]
            if !(neighbor in visited)
                push!(q, neighbor)
                push!(visited, neighbor)
                distances[neighbor] = distances[node] + 1
                parents[neighbor] = node

                if !isnothing(destination) && neighbor == destination
                    return distances, parents
                end
            end
        end
    end
    return distances, parents
end

#################################################################################

"""
    function nodes_from_bfs(graph::Graph{T}, source::T;
                            reverse::Bool = false) where T
    function nodes_from_bfs(graph::Graph{T}, source::T,
                            destinations::Union{Set{T}, Vector{T}};
                            reverse::Bool = false) where T

Returns the nodes reached from `source` in breadth-first order (with `destinations`, only
the nodes on the paths to them); `reverse = true` reverses the order.
"""
function nodes_from_bfs(graph::Graph{T}, source::T;
                        reverse::Bool = false)::Vector{T} where T
    distances, _ = bfs(graph, source)
    nodes = sort(collect(keys(distances)); by = x -> distances[x], rev = reverse)
    return nodes
end


function nodes_from_bfs(graph::Graph{T}, source::T,
                        destinations::Union{Set{T}, Vector{T}};
                        reverse::Bool = false)::Vector{T} where T

    distances, parents = bfs(graph, source)

    for dest_node in destinations
        if  dest_node !=source && !(dest_node in keys(parents))
            error(string("`nodes_from_bfs()`: `destination=$dest_node` is not reachable ",
                         "from `source=$source` !!"))
        end
    end

    result_nodes = Set{T}()
    for dest_node in destinations
        if dest_node != source
            current_node = dest_node
            push!(result_nodes, current_node)
            while haskey(parents, current_node)
                push!(result_nodes, parents[current_node])
                current_node = parents[current_node]
            end
        else
            push!(result_nodes, source)
        end
    end

    nodevec = collect(result_nodes)
    sort!(nodevec; by = x -> distances[x], rev = reverse)
    return nodevec
end

#################################################################################

"""
    function shortest_path(graph::Graph{T}, source::T, destination::T) where T

Returns the shortest path between `source` and `destination` in a `Graph`.
"""
function shortest_path(graph::Graph{T}, source::T, destination::T)::Vector{T} where T
    if source == destination
        return [source]
    end

    _, parents = bfs(graph, source, destination)

    if  destination !=source && !(destination in keys(parents))
        error(string("`shortest_path()`: `destination=$destination` is not reachable ",
                     "from `source=$source` !!"))
    end

    nodelist = Vector{T}()
    push!(nodelist, destination)
    while haskey(parents, destination)
        push!(nodelist, parents[destination])
        destination = parents[destination]
    end
    return reverse(nodelist)
end


#################################################################################

"""
    function nextnode_in_path(graph::Graph{T}, source::T, destination::T, n=1) where T

Returns the next node after `source` on the shortest path to `destination`; with `n`, the
`n`th node after `source` on the path.
"""
nextnode_in_path(graph::Graph{T}, source::T, destination::T, n=1) where T =
    shortest_path(graph, source, destination)[n+1]

#################################################################################

"""
    function _has_cycle_dfs(graph::Graph{T}, node::T, parents::Union{Nothing, T},
                            visited::Dict{T, Bool})::Bool where T

Internal helper function to check whether a `Graph` has loops.
"""
function _has_cycle_dfs(graph::Graph{T}, node::T, parents::Union{Nothing, T},
                        visited::Dict{T, Bool})::Bool where T
    visited[node] = true
    for neighbor in graph[node]
        if (!haskey(visited, neighbor) || !visited[neighbor]) && (parents !== neighbor)
            if _has_cycle_dfs(graph, neighbor, node, visited)
                return true
            end
        elseif visited[neighbor] && neighbor !== parents
            return true
        end
    end
    return false
end

#################################################################################

"""
    function has_cycle(graph::Graph{T}) where T

Checks whether a `Graph` has loops.
"""
function has_cycle(graph::Graph{T}) where T
    visited = Dict{T, Bool}()
    for node in graph.nodes
        if !haskey(visited, node) || !visited[node]
            if _has_cycle_dfs(graph, node, nothing, visited)
                return true
            end
        end
    end
    return false
end

#################################################################################

# Whether every node of the non-empty `graph` can be reached from every other
_is_connected(graph::Graph{T}) where T =
    length(first(bfs(graph, first(graph.nodes)))) == length(graph.nodes)

#################################################################################

"""
    function find_sum_central_node(graph::Graph{T}) where T
    function find_sum_central_node(graph::Graph{T}, nodes::Set{T}) where T
    function find_sum_central_node(graph::Graph{T}, nodes::Vector{T}) where T

Finds the node with the smallest sum of distances to all nodes of a `Graph`, or to the given
`nodes`. Of several such nodes, the smallest one is returned (if the nodes can be compared with
`isless`, as `LFTNNode` can), so that the result does not depend on the order in which the
nodes are stored. Raises an error if the graph is empty, not connected or has loops, or if
none of the given `nodes` is in the graph.
"""
function find_sum_central_node(graph::Graph{T},
                               nodes::Union{Nothing, Set{T}} = nothing) where T

    if isempty(graph.nodes) || has_cycle(graph) || !_is_connected(graph)
        error("`find_sum_central_node()`: Graph is empty, not connected or contains cycles !!")
    end
    if !isnothing(nodes) && !any(x -> hasnode(graph, x), nodes)
        error("`find_sum_central_node()`: None of the given nodes is in the graph !!")
    end

    center_node::T = first(graph.nodes)
    min_sum_distances::Int = typemax(Int)

    # In increasing order, so that of several central nodes the smallest one is found first
    ordered = hasmethod(isless, Tuple{T, T}) ? sort(collect(graph.nodes)) : collect(graph.nodes)
    for node in ordered
        distances, _ = bfs(graph, node)
        !isnothing(nodes) && (distances = filter(x -> x.first in nodes, distances))
        sum_distances = sum(values(distances))
        if sum_distances < min_sum_distances
            center_node = node
            min_sum_distances = sum_distances
        end
    end
    return center_node
end

find_sum_central_node(graph::Graph{T}, nodes::Vector{T}) where T =
    find_sum_central_node(graph, Set(nodes))

#################################################################################

"""
    function find_eccentric_central_node(graph::Graph{T}) where T
    function find_eccentric_central_node(graph::Graph{T}, nodes::Set{T}) where T
    function find_eccentric_central_node(graph::Graph{T}, nodes::Vector{T}) where T

Finds the node whose largest distance (eccentricity) to all nodes of a `Graph`, or to the
given `nodes`, is smallest. A tree has one or two such nodes; of two, the smaller one is
returned (if the nodes can be compared with `isless`, as `LFTNNode` can), so that the result
does not depend on the order in which the nodes are stored. Raises an error if the graph is
empty, not connected or has loops, or if none of the given `nodes` is in the graph.
"""
function find_eccentric_central_node(graph::Graph{T},
                                     nodes::Union{Nothing, Set{T}} = nothing) where T

    if isempty(graph.nodes) || has_cycle(graph) || !_is_connected(graph)
        error(string("`find_eccentric_central_node()`: Graph is empty, not connected or ",
                     "contains cycles !!"))
    end
    if !isnothing(nodes) && !any(x -> hasnode(graph, x), nodes)
        error("`find_eccentric_central_node()`: None of the given nodes is in the graph !!")
    end

    center_node::T = first(graph.nodes)
    max_distances::Int = typemax(Int)

    # In increasing order, so that of two central nodes the smaller one is found first
    ordered = hasmethod(isless, Tuple{T, T}) ? sort(collect(graph.nodes)) : collect(graph.nodes)
    for node in ordered
        distances, _ = bfs(graph, node)
        !isnothing(nodes) && (distances = filter(x -> x.first in nodes, distances))
        max_dist = maximum(values(distances))
        if max_dist < max_distances
            center_node = node
            max_distances = max_dist
        end
    end
    return center_node
end

find_eccentric_central_node(graph::Graph{T}, nodes::Vector{T}) where T =
    find_eccentric_central_node(graph, Set(nodes))

#################################################################################

"""
    function Base.show(io::IO, graph::Graph)

Prints the number of nodes and links of a `Graph`, and, in the REPL, its links when there
are at most 30 of them.
"""
function Base.show(io::IO, graph::Graph)
    numlinks = sum(length, values(graph.edges); init = 0) ÷ 2
    print(io, "Graph with ", length(graph.nodes), " nodes and ", numlinks, " links")
end

function Base.show(io::IO, ::MIME"text/plain", graph::Graph{T}) where T
    show(io, graph)
    # Sorted if the nodes can be compared; each link is listed once
    ordered = hasmethod(isless, Tuple{T, T})
    nodes = ordered ? sort(collect(graph.nodes)) : collect(graph.nodes)
    links = Tuple{T, T}[]
    seen = Set{Tuple{T, T}}()
    for node in nodes, x in (ordered ? sort(collect(graph[node])) : collect(graph[node]))
        (x, node) in seen && continue
        push!(seen, (node, x))
        push!(links, (node, x))
    end
    if length(links) <= 30
        for (a, b) in links
            print(io, "\n  ", a, " — ", b)
        end
    end
end

#################################################################################
