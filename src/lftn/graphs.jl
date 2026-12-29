
#################################################################################

# Checks that `node` can be added to `graph`, and that the `sites` are not on any node yet
function _check_new_node(fname::String, graph::LFTNGraph{LFTNNode},
                         site_to_node::Dict{Int, LFTNNode}, node::LFTNNode,
                         sites::Vector{Int})::Nothing
    if node == LFTNNode()
        error("`$fname()`: `LFTNNode()` is reserved for an absent node !!")
    end
    if node[1] == 0
        error("`$fname()`: The nodes `(0, n)` are reserved for the sites !!")
    end
    if hasnode(graph, node)
        error("`$fname()`: Node $node is already in the graph !!")
    end
    if !allunique(sites)
        error("`$fname()`: The sites $sites are not unique !!")
    end
    for n in sites
        if n < 1
            error("`$fname()`: Site $n must be a positive integer !!")
        end
        if haskey(site_to_node, n)
            error("`$fname()`: Site $n is already on the node $(site_to_node[n]) !!")
        end
    end
    return nothing
end

#################################################################################

"""
    function attach_node!(graph::LFTNGraph{LFTNNode}, site_to_node::Dict{Int, LFTNNode},
                          node::LFTNNode, parent::LFTNNode;
                          sites::Vector{Int} = Int[])

Adds the new `node` to `graph`, joined by a link to the existing node `parent`, and puts the
`sites` on it, i.e., sets `site_to_node[n] = node` for every `n` in `sites`.

#### Arguments:
 - `graph::LFTNGraph{LFTNNode}`: Graph of the network. Modified.
 - `site_to_node::Dict{Int, LFTNNode}`: Maps each site to its node. Modified.
 - `node::LFTNNode`: The new node. Must not be in `graph`.
 - `parent::LFTNNode`: The node of `graph` to join it to.

#### Named arguments and their default values:
 - `sites::Vector{Int} = Int[]`: Sites on the new node. They must not be on any node yet.

#### Example:
    graph, site_to_node = binary_tree_graph(8)
    # a new leaf (1, 5) below the node (2, 2), holding the sites 9 and 10
    attach_node!(graph, site_to_node, (1, 5), (2, 2); sites = [9, 10])
"""
function attach_node!(graph::LFTNGraph{LFTNNode}, site_to_node::Dict{Int, LFTNNode},
                      node::LFTNNode, parent::LFTNNode;
                      sites::Vector{Int} = Int[])::Nothing
    _check_new_node("attach_node!", graph, site_to_node, node, sites)
    if !hasnode(graph, parent)
        error("`attach_node!()`: Node $parent is not in the graph !!")
    end
    addnode!(graph, node)
    addedge!(graph, node, parent)
    for n in sites
        site_to_node[n] = node
    end
    return nothing
end

#################################################################################

"""
    function insert_node!(graph::LFTNGraph{LFTNNode}, site_to_node::Dict{Int, LFTNNode},
                          node::LFTNNode, node1::LFTNNode, node2::LFTNNode;
                          sites::Vector{Int} = Int[])

Puts the new `node` on the link between the neighboring nodes `node1` and `node2`: the link
`node1`–`node2` is replaced by the links `node1`–`node` and `node`–`node2`. The `sites` are put
on the new node, i.e., `site_to_node[n] = node` for every `n` in `sites`.

#### Arguments:
 - `graph::LFTNGraph{LFTNNode}`: Graph of the network. Modified.
 - `site_to_node::Dict{Int, LFTNNode}`: Maps each site to its node. Modified.
 - `node::LFTNNode`: The new node. Must not be in `graph`.
 - `node1::LFTNNode` and `node2::LFTNNode`: Neighboring nodes of `graph`.

#### Named arguments and their default values:
 - `sites::Vector{Int} = Int[]`: Sites on the new node. They must not be on any node yet.

#### Example:
    graph, site_to_node = binary_tree_graph(8)
    # a new node (3, 1) on the link between the two top nodes, holding the site 9
    insert_node!(graph, site_to_node, (3, 1), (2, 1), (2, 2); sites = [9])
"""
function insert_node!(graph::LFTNGraph{LFTNNode}, site_to_node::Dict{Int, LFTNNode},
                      node::LFTNNode, node1::LFTNNode, node2::LFTNNode;
                      sites::Vector{Int} = Int[])::Nothing
    _check_new_node("insert_node!", graph, site_to_node, node, sites)
    if !hasnode(graph, node1) || !hasnode(graph, node2) || !isneighbor(graph, node1, node2)
        error("`insert_node!()`: Nodes $node1 and $node2 are not neighbors in the graph !!")
    end
    removeedge!(graph, node1, node2)
    addnode!(graph, node)
    addedge!(graph, node1, node)
    addedge!(graph, node, node2)
    for n in sites
        site_to_node[n] = node
    end
    return nothing
end

#################################################################################

"""
    function attach_chain!(graph::LFTNGraph{LFTNNode}, site_to_node::Dict{Int, LFTNNode},
                           parent::LFTNNode, sites::Vector{Int}; layer::Int)

Hangs a chain of new nodes (an "arm") from the existing node `parent`, and puts the `sites`
on it in order: one site on each node, and the last two sites on the last node, which would
otherwise have only two legs. The new nodes are `(layer, nn + 1)`, `(layer, nn + 2)`, ...,
from `parent` outwards, where `nn` is the largest position already used in `layer` (`0` if
none).

A single site gives a single node with two legs, which is redundant: put the site on `parent`
instead.

#### Arguments:
 - `graph::LFTNGraph{LFTNNode}`: Graph of the network. Modified.
 - `site_to_node::Dict{Int, LFTNNode}`: Maps each site to its node. Modified.
 - `parent::LFTNNode`: The node of `graph` to hang the chain from.
 - `sites::Vector{Int}`: Sites on the chain, from `parent` outwards. They must not be on any
   node yet.

#### Named arguments and their default values:
 - `layer::Int` (required): The first entry `ll` of the new nodes `(ll, nn)`. Must not be
   `0`.

#### Return values:
 - `::Vector{LFTNNode}`: The new nodes, from `parent` outwards.

#### Example:
    graph, site_to_node = binary_tree_graph(8)
    # new nodes in layer 4, hanging from (2, 1), holding the sites 9 to 12
    newnodes = attach_chain!(graph, site_to_node, (2, 1), [9, 10, 11, 12]; layer = 4)
"""
function attach_chain!(graph::LFTNGraph{LFTNNode}, site_to_node::Dict{Int, LFTNNode},
                       parent::LFTNNode, sites::Vector{Int};
                       layer::Int)::Vector{LFTNNode}
    if isempty(sites)
        error("`attach_chain!()`: No sites are given !!")
    end
    if !hasnode(graph, parent)
        error("`attach_chain!()`: Node $parent is not in the graph !!")
    end
    numnodes = max(length(sites) - 1, 1)
    start = maximum((node[2] for node in graph.nodes if node[1] == layer); init = 0)
    nodes = LFTNNode[(layer, start + jj) for jj = 1 : numnodes]
    _check_new_node("attach_chain!", graph, site_to_node, nodes[1], sites)

    prev = parent
    for node in nodes
        addnode!(graph, node)
        addedge!(graph, prev, node)
        prev = node
    end
    for jj = 1 : length(sites)
        site_to_node[sites[jj]] = nodes[min(jj, numnodes)]
    end
    return nodes
end

#################################################################################

"""
    function chain_graph(numsites::Int)

Graph of a chain of nodes `(1, 1)`, `(1, 2)`, ..., `(1, numsites - 2)`, each with one site,
except the two end nodes that have two sites each. An `LFTN` on this graph is the same
network as an `MPS`. For 2 or 3 sites, there is a single node that holds all the sites.

#### Return values:
 - `::LFTNGraph{LFTNNode}`: The graph.
 - `::Dict{Int, LFTNNode}`: Maps each site to its node.
"""
function chain_graph(numsites::Int)::Tuple{LFTNGraph{LFTNNode}, Dict{Int, LFTNNode}}
    if numsites < 2
        error("`chain_graph()`: Number of sites must be at least 2 !!")
    end
    numnodes = max(numsites - 2, 1)
    graph = LFTNGraph{LFTNNode}()
    site_to_node = Dict{Int, LFTNNode}()
    addnode!(graph, (1, 1))
    for nn = 2 : numnodes
        addnode!(graph, (1, nn))
        addedge!(graph, (1, nn - 1), (1, nn))
    end
    for n = 1 : numsites
        site_to_node[n] = (1, clamp(n - 1, 1, numnodes))
    end
    return graph, site_to_node
end

#################################################################################

"""
    function fork_graph(armlengths::Vector{Int})

Graph of a fork tensor network: a backbone of nodes `(1, 1)`, `(2, 1)`, ..., `(A, 1)`, with
`A = length(armlengths)`, and an arm hanging from each backbone node. The arm `a` holds
`armlengths[a]` sites: the first on the backbone node `(a, 1)` (e.g., an impurity orbital),
the others on the arm nodes `(a, 2)`, `(a, 3)`, ... (e.g., its bath), one site on each node,
and the last two sites on the last node. The sites are numbered arm by arm, from the backbone
outwards. An arm of one or two sites has no arm nodes: its sites are on the backbone node.

#### Return values:
 - `::LFTNGraph{LFTNNode}`: The graph.
 - `::Dict{Int, LFTNNode}`: Maps each site to its node.

#### Example:
    # three arms (e.g., three impurity orbitals with their baths) of four sites each
    graph, site_to_node = fork_graph([4, 4, 4])
"""
function fork_graph(armlengths::Vector{Int}
                    )::Tuple{LFTNGraph{LFTNNode}, Dict{Int, LFTNNode}}
    if isempty(armlengths) || any(<(1), armlengths)
        error("`fork_graph()`: Every arm must have at least one site !!")
    end
    graph = LFTNGraph{LFTNNode}()
    site_to_node = Dict{Int, LFTNNode}()
    offset = 0
    for aa = 1 : length(armlengths)
        len = armlengths[aa]
        addnode!(graph, (aa, 1))
        aa > 1 && addedge!(graph, (aa - 1, 1), (aa, 1))
        site_to_node[offset + 1] = (aa, 1)
        if len == 2
            site_to_node[offset + 2] = (aa, 1)
        elseif len > 2
            attach_chain!(graph, site_to_node, (aa, 1), collect(offset + 2 : offset + len);
                          layer = aa)
        end
        offset += len
    end
    return graph, site_to_node
end

#################################################################################

"""
    function star_graph(armlengths::Vector{Int}; centersites::Int = 0)

Graph of a star: a center node `(A + 1, 1)`, with `A = length(armlengths)`, and `A` arms
hanging from it. The arm `a` holds `armlengths[a]` sites on the nodes `(a, 1)`, `(a, 2)`, ...,
from the center outwards: one site on each node, and the last two sites on the last node. The
center holds the first `centersites` sites; the arms then hold the next sites, arm by arm.

#### Return values:
 - `::LFTNGraph{LFTNNode}`: The graph.
 - `::Dict{Int, LFTNNode}`: Maps each site to its node.

#### Example:
    # a center node with one site, and three arms of three sites
    graph, site_to_node = star_graph([3, 3, 3]; centersites = 1)
"""
function star_graph(armlengths::Vector{Int};
                    centersites::Int = 0)::Tuple{LFTNGraph{LFTNNode}, Dict{Int, LFTNNode}}
    if isempty(armlengths) || any(<(1), armlengths)
        error("`star_graph()`: Every arm must have at least one site !!")
    end
    if centersites < 0
        error("`star_graph()`: `centersites` must not be negative !!")
    end
    center = (length(armlengths) + 1, 1)
    graph = LFTNGraph{LFTNNode}()
    site_to_node = Dict{Int, LFTNNode}(n => center for n = 1 : centersites)
    addnode!(graph, center)
    offset = centersites
    for aa = 1 : length(armlengths)
        attach_chain!(graph, site_to_node, center,
                      collect(offset + 1 : offset + armlengths[aa]); layer = aa)
        offset += armlengths[aa]
    end
    return graph, site_to_node
end

#################################################################################
