#################################################################################

"""
    mutable struct BTTN{T} <: AbstractLFTN{T}
        sites::Vector{Index{T}}
        graph::LFTNGraph{LFTNNode}
        tensors::Dict{LFTNNode, ITensor}
        orthocenter::LFTNNode
        nodesites::Dict{LFTNNode, Vector{Int}}
        numlayers::Int
    end

    function BTTN(sites::Vector{Index{T}}, graph::LFTNGraph{LFTNNode},
                  tensors::Dict{LFTNNode, ITensor}, orthocenter::LFTNNode) where T

Binary tree tensor network (BTTN): a loop-free tensor network with a layered binary tree
structure. The fields are those of `LFTN`, plus the number of layers `numlayers`.

The structure must satisfy:
 - Every node has exactly 3 legs (links and sites). With fewer than 4 sites, a node may have
   fewer legs.
 - Each node `(ll, nn)` has `ll >= 1`. The top nodes `(numlayers, 1)` and `(numlayers, 2)`
   are joined by a link. Every other node has exactly one neighbor in layer `ll + 1`, and
   all its other neighbors are in layer `ll - 1`.

The constructor without `nodesites` and `numlayers` finds them, and checks the structure.
"""
mutable struct BTTN{T} <: AbstractLFTN{T}
    sites::Vector{Index{T}}
    graph::LFTNGraph{LFTNNode}
    tensors::Dict{LFTNNode, ITensor}
    orthocenter::LFTNNode
    nodesites::Dict{LFTNNode, Vector{Int}}
    numlayers::Int
end

BTTN(sites::Vector{Index}, graph::LFTNGraph{LFTNNode}, tensors::Dict{LFTNNode, ITensor},
     orthocenter::LFTNNode)::BTTN =
    BTTN(_concrete_inds("BTTN", sites), graph, tensors, orthocenter)

function BTTN(sites::Vector{Index{T}}, graph::LFTNGraph{LFTNNode},
              tensors::Dict{LFTNNode, ITensor}, orthocenter::LFTNNode) where T
    nodesites = _checked_nodesites("BTTN", sites, graph, tensors, orthocenter)
    numlayers = _bttn_numlayers("BTTN", graph, nodesites, length(sites))
    return BTTN(sites, graph, tensors, orthocenter, nodesites, numlayers)
end

#################################################################################

"""
    function Base.copy(psi::BTTN)

Shallow copy of `BTTN`.
"""
Base.copy(psi::BTTN) = BTTN(Base.copy(psi.sites),
                            Base.copy(psi.graph),
                            Base.copy(psi.tensors),
                            psi.orthocenter,
                            Base.copy(psi.nodesites),
                            psi.numlayers)

#################################################################################

"""
    function LFTN(psi::BTTN)
    function BTTN(psi::LFTN)

Conversions between `LFTN` and `BTTN`. The tensors are shared (shallow copy).
`BTTN(psi::LFTN)` raises an error if the structure of `psi` is not that of a `BTTN`.
"""
LFTN(psi::BTTN) = LFTN(Base.copy(psi.sites),
                       Base.copy(psi.graph),
                       Base.copy(psi.tensors),
                       psi.orthocenter,
                       Base.copy(psi.nodesites))

function BTTN(psi::LFTN)
    numlayers = _bttn_numlayers("BTTN", psi.graph, psi.nodesites, numsites(psi))
    return BTTN(Base.copy(psi.sites),
                Base.copy(psi.graph),
                Base.copy(psi.tensors),
                psi.orthocenter,
                Base.copy(psi.nodesites),
                numlayers)
end

#################################################################################

"""
    function numlayers(psi::BTTN)

Returns the number of layers of the `BTTN`, i.e., the layer of the top nodes.
"""
numlayers(psi::BTTN) = psi.numlayers

#################################################################################

# Checks the structure of a BTTN (see the docstring of `BTTN`), and returns its number of
# layers
function _bttn_numlayers(fname::String, graph::LFTNGraph{LFTNNode},
                         nodesites::Dict{LFTNNode, Vector{Int}}, numsites::Int)::Int

    if sum(length, values(nodesites)) != numsites
        error("`$fname()`: Not every site is on a node !!")
    end
    if any(node -> node[1] < 1, graph.nodes)
        error("`$fname()`: The layer `ll` of every node `(ll, nn)` must be at least 1 !!")
    end

    numlayers = maximum(node[1] for node in graph.nodes)
    top = ((numlayers, 1), (numlayers, 2))
    if !hasnode(graph, top[1]) || !hasnode(graph, top[2]) || !isneighbor(graph, top...)
        error("`$fname()`: The top nodes $(top[1]) and $(top[2]) must be joined by a link !!")
    end

    for node in graph.nodes
        numlegs = length(graph[node]) + length(nodesites[node])
        if numlegs > 3 || (numsites >= 4 && numlegs != 3)
            error("`$fname()`: Node $node has $numlegs legs instead of 3 !!")
        end

        above = count(x -> x[1] == node[1] + 1, graph[node])
        below = count(x -> x[1] == node[1] - 1, graph[node])
        if node in top
            pass = below == length(graph[node]) - 1
        else
            pass = above == 1 && below == length(graph[node]) - 1
        end
        if !pass
            error(string("`$fname()`: Node $node must have one neighbor in the layer above ",
                         "and all others in the layer below !!"))
        end
    end
    return numlayers
end

#################################################################################

function _distribute_site_positions(numsites, loc = Int[])::Vector{Int}

    if length(loc) == 0
        rem = numsites % 2
        push!(loc, numsites÷2)
        push!(loc, numsites÷2 + rem)
        numsites = _minimum_power2_greater_than(numsites)
    else
        newloc = Int[]
        power = trailing_zeros(length(loc))
        for m in loc
            rem = m % 2
            push!(newloc, power % 2 == 1 ? m÷2 + rem : m÷2)
            push!(newloc, power % 2 == 1 ? m÷2 : m÷2 + rem)
        end
        loc = newloc
    end

    numsites ÷= 2
    power = trailing_zeros(numsites)
    if power > 1
        return _distribute_site_positions(numsites, loc)
    else
        pos = Int[]
        for m in loc
            if m == 1
                push!(pos, 1)
                push!(pos, 0)
            elseif m==2
                push!(pos, 1)
                push!(pos, 1)
            else
                error("`_distribute_site_positions()`: A node cannot hold more than two " *
                      "sites !!")
            end
        end
        return pos
    end
end

#################################################################################

"""
    function binary_tree_graph(numsites::Int; topsites::Int = 0)

Given the total number of sites, `numsites::Int`, generates the layered binary tree graph of a
`BTTN` and a `Dict{Int, LFTNNode}` object that maps each site to the corresponding node. The
number of sites need not be a power of 2.

With `topsites > 0`, a new top node `(L + 1, 1)`, where `L` is the number of layers of the
binary tree, is put on the link between the two top nodes `(L, 1)` and `(L, 2)`, and holds
`topsites` more sites, `numsites + 1`, ..., `numsites + topsites`. The graph is then no longer
that of a `BTTN`: use it with `random_lftn` and `LFTNO`.

#### Named arguments and their default values:
 - `topsites::Int = 0`: Number of sites on a new top node.

#### Return values:
 - `::LFTNGraph{LFTNNode}`: Layered binary tree graph to accommodate `numsites` sites.
 - `::Dict{Int, LFTNNode}`: Maps each site to the corresponding node.

#### Example:
    graph, site_to_node = binary_tree_graph(16)
    # a 17th site on a new top node, linked to the two former top nodes
    graph, site_to_node = binary_tree_graph(16; topsites = 1)
"""
function binary_tree_graph(numsites::Int;
                           topsites::Int = 0
                           )::Tuple{LFTNGraph{LFTNNode}, Dict{Int, LFTNNode}}

    if numsites < 2
        error("`binary_tree_graph()`: Number of sites must be at least 2 !!")
    end
    if topsites < 0
        error("`binary_tree_graph()`: `topsites` must not be negative !!")
    end
    graph, site_to_node = _binary_tree_graph(numsites)
    if topsites > 0
        numlayers = maximum(node[1] for node in graph.nodes)
        insert_node!(graph, site_to_node, (numlayers + 1, 1), (numlayers, 1), (numlayers, 2);
                     sites = collect(numsites + 1 : numsites + topsites))
    end
    return graph, site_to_node
end

function _binary_tree_graph(numsites::Int)::Tuple{LFTNGraph{LFTNNode}, Dict{Int, LFTNNode}}

    site_positions = _distribute_site_positions(numsites)
    pow2numsites = length(site_positions)
    numlayers = trailing_zeros(pow2numsites)

    site_to_node = Dict{Int, LFTNNode}()
    graph = LFTNGraph{LFTNNode}()

    sitecount = 1

    # Up to 4 sites: two nodes (1, 1) and (1, 2) that hold all the sites
    if numlayers == 2
        for nn = 1 : 2, jj = 1 : site_positions[2*nn-1] + site_positions[2*nn]
            site_to_node[sitecount] = (1, nn)
            sitecount += 1
        end
        addedge!(graph, (1, 1), (1, 2))
        return graph, site_to_node
    end

    for ll = 1 : numlayers-2, nn = 1 : pow2numsites >> ll
        if ll == 1 && (site_positions[2*nn-1] == 0 || site_positions[2*nn] == 0)
            site_to_node[sitecount] = (ll+1, (nn+1)÷2)
            sitecount += 1
            continue
        elseif ll == 1
            site_to_node[sitecount] = (ll, nn)
            sitecount += 1
            site_to_node[sitecount] = (ll, nn)
            sitecount += 1
        end
        addedge!(graph, (ll, nn), (ll+1, (nn+1)÷2))
    end
    addedge!(graph, (numlayers-1, 1), (numlayers-1, 2))
    return graph, site_to_node
end

#################################################################################

"""
    function random_bttn(sites::Vector{Index{T}}; linkdims::Int, qn::QN = QN(),
                         numclean::Int = 100) where T

Returns a `BTTN` with random elements on the graph given by `binary_tree_graph`, from the site
indices `sites`, the initial bond dimension `linkdims` and (optional) symmetry sector `qn`.
The number of sites need not be a power of 2.

#### Named arguments and their default values:
 - `linkdims::Int` (required): Initial bond dimension.
 - `qn::QN = QN()`: Symmetry sector.
 - `numclean::Int = 100`: Number of passes that bring the bond dimensions of a QN-conserving
   network close to `linkdims`. Not used without QNs.

**Note**: For QN-conserving networks, the bond dimension can be smaller than `linkdims`:
the symmetry sectors of each link are limited to those that the sites can form.

#### Return values:
 - `::BTTN`: The network, normalized, with its orthogonality center on the central node of
   the graph.

#### Example:
    sites = siteinds("S=1/2", 16; conserve_qns = true)
    psi = random_bttn(sites; linkdims = 16, qn = QN("Sz", 0))
"""
function random_bttn(sites::Vector{Index{T}}; linkdims::Int, qn::QN = QN(),
                     numclean::Int = 100)::BTTN{T} where T
    graph, site_to_node = binary_tree_graph(length(sites))
    tensors, center_node = _random_lftn_tensors("random_bttn", sites, graph, site_to_node,
                                                linkdims, qn, numclean)
    psi = BTTN(sites, graph, tensors, LFTNNode())
    orthogonalize!(psi, center_node; full = true, normalize = true, cutoff = 0.0,
                   maxdim = linkdims)
    return psi
end

#################################################################################

function default_sweeppath(psi::BTTN)::Vector{LFTNNode}
    sweeppath = Vector{LFTNNode}()
    _subtree_dfs!(sweeppath, psi.graph, Set(psi.graph.nodes), (psi.numlayers, 1), LFTNNode())
    return sweeppath
end

#################################################################################
