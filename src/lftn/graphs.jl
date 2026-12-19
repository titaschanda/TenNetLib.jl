
#################################################################################

# Checks that `node` can be added to `graph`, and that the `sites` are not on any node yet
function _check_new_node(fname::String, graph::Graph{LFTNNode},
                         sitenodes::Dict{Int, LFTNNode}, node::LFTNNode,
                         sites::Vector{Int})::Nothing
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
        if haskey(sitenodes, n)
            error("`$fname()`: Site $n is already on the node $(sitenodes[n]) !!")
        end
    end
    return nothing
end

#################################################################################

"""
    function attach_node!(graph::Graph{LFTNNode}, sitenodes::Dict{Int, LFTNNode},
                          node::LFTNNode, parent::LFTNNode;
                          sites::Vector{Int} = Int[])

Adds the new `node` to `graph`, joined by a link to the existing node `parent`, and puts the
`sites` on it, i.e., sets `sitenodes[n] = node` for every `n` in `sites`.

#### Arguments:
 - `graph::Graph{LFTNNode}`: Graph of the network. Modified.
 - `sitenodes::Dict{Int, LFTNNode}`: Maps each site to its node. Modified.
 - `node::LFTNNode`: The new node. Must not be in `graph`.
 - `parent::LFTNNode`: The node of `graph` to join it to.

#### Named arguments and their default values:
 - `sites::Vector{Int} = Int[]`: Sites on the new node. They must not be on any node yet.

#### Example:
    graph, sitenodes = binary_tree_graph(8)
    # A ninth site on a new node below (2, 2)
    attach_node!(graph, sitenodes, (1, 5), (2, 2); sites = [9])
"""
function attach_node!(graph::Graph{LFTNNode}, sitenodes::Dict{Int, LFTNNode},
                      node::LFTNNode, parent::LFTNNode;
                      sites::Vector{Int} = Int[])::Nothing
    _check_new_node("attach_node!", graph, sitenodes, node, sites)
    if !hasnode(graph, parent)
        error("`attach_node!()`: Node $parent is not in the graph !!")
    end
    addnode!(graph, node)
    addedge!(graph, node, parent)
    for n in sites
        sitenodes[n] = node
    end
    return nothing
end

#################################################################################

"""
    function insert_node!(graph::Graph{LFTNNode}, sitenodes::Dict{Int, LFTNNode},
                          node::LFTNNode, node1::LFTNNode, node2::LFTNNode;
                          sites::Vector{Int} = Int[])

Puts the new `node` on the link between the neighboring nodes `node1` and `node2`: the link
`node1`–`node2` is replaced by the links `node1`–`node` and `node`–`node2`. The `sites` are put
on the new node, i.e., `sitenodes[n] = node` for every `n` in `sites`.

#### Arguments:
 - `graph::Graph{LFTNNode}`: Graph of the network. Modified.
 - `sitenodes::Dict{Int, LFTNNode}`: Maps each site to its node. Modified.
 - `node::LFTNNode`: The new node. Must not be in `graph`.
 - `node1::LFTNNode` and `node2::LFTNNode`: Neighboring nodes of `graph`.

#### Named arguments and their default values:
 - `sites::Vector{Int} = Int[]`: Sites on the new node. They must not be on any node yet.

#### Example:
    # Binary tree of 8 sites, with a new top node (3, 1) between the two top nodes (2, 1) and
    # (2, 2). The new node holds the ninth site. Same as `binary_tree_graph(8; topsites = 1)`.
    graph, sitenodes = binary_tree_graph(8)
    insert_node!(graph, sitenodes, (3, 1), (2, 1), (2, 2); sites = [9])
"""
function insert_node!(graph::Graph{LFTNNode}, sitenodes::Dict{Int, LFTNNode},
                      node::LFTNNode, node1::LFTNNode, node2::LFTNNode;
                      sites::Vector{Int} = Int[])::Nothing
    _check_new_node("insert_node!", graph, sitenodes, node, sites)
    if !hasnode(graph, node1) || !hasnode(graph, node2) || !isneighbor(graph, node1, node2)
        error("`insert_node!()`: Nodes $node1 and $node2 are not neighbors in the graph !!")
    end
    removeedge!(graph, node1, node2)
    addnode!(graph, node)
    addedge!(graph, node1, node)
    addedge!(graph, node, node2)
    for n in sites
        sitenodes[n] = node
    end
    return nothing
end

#################################################################################

"""
    function attach_chain!(graph::Graph{LFTNNode}, sitenodes::Dict{Int, LFTNNode},
                           parent::LFTNNode, sites::Vector{Int}; layer::Int)

Hangs a chain of new nodes (an "arm") from the existing node `parent`, and puts the `sites`
on it in order: one site on each node, and the last two sites on the last node, which would
otherwise have only two legs. The new nodes are `(layer, nn + 1)`, `(layer, nn + 2)`, ...,
from `parent` outwards, where `nn` is the largest position already used in `layer` (`0` if
none).

A single site gives a single node with two legs, which is redundant: put the site on `parent`
instead.

#### Arguments:
 - `graph::Graph{LFTNNode}`: Graph of the network. Modified.
 - `sitenodes::Dict{Int, LFTNNode}`: Maps each site to its node. Modified.
 - `parent::LFTNNode`: The node of `graph` to hang the chain from.
 - `sites::Vector{Int}`: Sites on the chain, from `parent` outwards. They must not be on any
   node yet.

#### Named arguments and their default values:
 - `layer::Int`: The first entry `ll` of the new nodes `(ll, nn)`. Must not be `0`.

#### Return values:
 - `::Vector{LFTNNode}`: The new nodes, from `parent` outwards.

#### Example:
    graph, sitenodes = binary_tree_graph(8)
    # Sites 9, 10, 11, 12 on the nodes (4, 1), (4, 2), (4, 3), (4, 3), hanging from (2, 1)
    attach_chain!(graph, sitenodes, (2, 1), [9, 10, 11, 12]; layer = 4)
"""
function attach_chain!(graph::Graph{LFTNNode}, sitenodes::Dict{Int, LFTNNode},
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
    _check_new_node("attach_chain!", graph, sitenodes, nodes[1], sites)

    prev = parent
    for node in nodes
        addnode!(graph, node)
        addedge!(graph, prev, node)
        prev = node
    end
    for jj = 1 : length(sites)
        sitenodes[sites[jj]] = nodes[min(jj, numnodes)]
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
 - `::Graph{LFTNNode}`: The graph.
 - `::Dict{Int, LFTNNode}`: Maps each site to its node.

#### Example:
    graph, sitenodes = chain_graph(6)
    # Sites 1, 2 on (1, 1), site 3 on (1, 2), site 4 on (1, 3), sites 5, 6 on (1, 4)
"""
function chain_graph(numsites::Int)::Tuple{Graph{LFTNNode}, Dict{Int, LFTNNode}}
    if numsites < 2
        error("`chain_graph()`: Number of sites must be at least 2 !!")
    end
    numnodes = max(numsites - 2, 1)
    graph = Graph{LFTNNode}()
    sitenodes = Dict{Int, LFTNNode}()
    addnode!(graph, (1, 1))
    for nn = 2 : numnodes
        addnode!(graph, (1, nn))
        addedge!(graph, (1, nn - 1), (1, nn))
    end
    for n = 1 : numsites
        sitenodes[n] = (1, clamp(n - 1, 1, numnodes))
    end
    return graph, sitenodes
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
 - `::Graph{LFTNNode}`: The graph.
 - `::Dict{Int, LFTNNode}`: Maps each site to its node.

#### Example:
    graph, sitenodes = fork_graph([4, 4, 4])
    # Arm 1: site 1 on (1, 1), site 2 on (1, 2), sites 3, 4 on (1, 3)
    # Arm 2: site 5 on (2, 1), site 6 on (2, 2), sites 7, 8 on (2, 3), and so on
    sites = siteinds("Electron", 12; conserve_qns = true)
    psi = random_lftn(sites, graph, sitenodes; linkdims = 16, qn = QN(("Nf", 12, -1), ("Sz", 0)))
"""
function fork_graph(armlengths::Vector{Int})::Tuple{Graph{LFTNNode}, Dict{Int, LFTNNode}}
    if isempty(armlengths) || any(<(1), armlengths)
        error("`fork_graph()`: Every arm must have at least one site !!")
    end
    graph = Graph{LFTNNode}()
    sitenodes = Dict{Int, LFTNNode}()
    offset = 0
    for aa = 1 : length(armlengths)
        len = armlengths[aa]
        addnode!(graph, (aa, 1))
        aa > 1 && addedge!(graph, (aa - 1, 1), (aa, 1))
        sitenodes[offset + 1] = (aa, 1)
        if len == 2
            sitenodes[offset + 2] = (aa, 1)
        elseif len > 2
            attach_chain!(graph, sitenodes, (aa, 1), collect(offset + 2 : offset + len);
                          layer = aa)
        end
        offset += len
    end
    return graph, sitenodes
end

#################################################################################

"""
    function star_graph(armlengths::Vector{Int}; centersites::Int = 0)

Graph of a star: a center node `(A + 1, 1)`, with `A = length(armlengths)`, and `A` arms
hanging from it. The arm `a` holds `armlengths[a]` sites on the nodes `(a, 1)`, `(a, 2)`, ...,
from the center outwards: one site on each node, and the last two sites on the last node. The
center holds the first `centersites` sites; the arms then hold the next sites, arm by arm.

#### Return values:
 - `::Graph{LFTNNode}`: The graph.
 - `::Dict{Int, LFTNNode}`: Maps each site to its node.

#### Example:
    graph, sitenodes = star_graph([3, 3, 3]; centersites = 1)
    # Site 1 on the center (4, 1); arm 1: site 2 on (1, 1), sites 3, 4 on (1, 2), and so on
"""
function star_graph(armlengths::Vector{Int};
                    centersites::Int = 0)::Tuple{Graph{LFTNNode}, Dict{Int, LFTNNode}}
    if isempty(armlengths) || any(<(1), armlengths)
        error("`star_graph()`: Every arm must have at least one site !!")
    end
    if centersites < 0
        error("`star_graph()`: `centersites` must not be negative !!")
    end
    center = (length(armlengths) + 1, 1)
    graph = Graph{LFTNNode}()
    sitenodes = Dict{Int, LFTNNode}(n => center for n = 1 : centersites)
    addnode!(graph, center)
    offset = centersites
    for aa = 1 : length(armlengths)
        attach_chain!(graph, sitenodes, center, collect(offset + 1 : offset + armlengths[aa]);
                      layer = aa)
        offset += armlengths[aa]
    end
    return graph, sitenodes
end

#################################################################################
