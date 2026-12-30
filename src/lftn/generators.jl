
#################################################################################

# A random index `ii` of `weights`, drawn with a probability proportional to `weights[ii]`
function _random_index(weights::Vector{Float64})::Int
    r = rand() * sum(weights)
    for ii = 1 : length(weights)
        r -= weights[ii]
        r < 0.0 && return ii
    end
    # Only through rounding errors
    return length(weights)
end

#################################################################################

# A reference symmetry sector for every link, consistent at every node. From `center_node`
# to the leaves, each node splits its target charge among its legs (its sites and the links
# to its children), one leg at a time, such that the rest stays reachable. The target charge
# is `qn` at the center, and elsewhere the charge chosen for the link to the parent. The
# link indices, built from the leaves with all their sectors, already hold the charges that
# each subtree can form, and the number of states of each. So only the legs of one node are
# combined at a time, as in the construction of the links. Returns, for each link, its child
# node and the charge of the subtree below the link.
#
# A charge is drawn with the probability that a random state of the legs has it: in
# proportion to the number of states of the leg with this charge, times that of the other
# legs with the rest of the target. Drawn uniformly, it would often be a rare charge with few
# states, e.g., a subtree full of fermions, and the reduced links would keep fewer states.
function _reference_charges(fname::String, graph::LFTNGraph{LFTNNode},
                            inds::Dict{LFTNNode, Vector{Index{QNBlocks}}},
                            center_node::LFTNNode, qn::QN)::Dict{LFTNLink, Tuple{LFTNNode, QN}}
    # The charge that an index puts on its node, for each block
    contrib(i::Index, q::QN) = dir(i) == ITensors.Out ? q : QN() - q
    charges(i::Index) = QN[contrib(i, b.first) for b in space(i)]
    # The number of states of an index for each charge that it puts on its node
    function numstates(i::Index)::Dict{QN, Int}
        counts = Dict{QN, Int}()
        for b in space(i)
            q = contrib(i, b.first)
            counts[q] = get(counts, q, 0) + b.second
        end
        return counts
    end

    target = Dict{LFTNNode, QN}(center_node => qn)
    refs = Dict{LFTNLink, Tuple{LFTNNode, QN}}()
    for node in nodes_from_bfs(graph, center_node; reverse = false)
        T = target[node]
        parent = node == center_node ? nothing : nextnode_in_path(graph, node, center_node)
        legs = isnothing(parent) ? copy(inds[node]) :
                                   filter(x -> !(x in inds[parent]), inds[node])
        for jj = 1 : length(legs)
            leg = legs[jj]
            if jj == length(legs)
                options = filter(==(T), unique(charges(leg)))
                weights = ones(length(options))
            else
                rest = legs[jj + 1 : end]
                # A combiner of the indices `rest` puts on its node, with its combined index,
                # the sums of the charges of `rest`
                reststates = numstates(length(rest) == 1 ? rest[1] :
                                       combinedind(combiner(rest...)))
                legstates = numstates(leg)
                options = filter(x -> haskey(reststates, T - x), unique(charges(leg)))
                # In floating point, as the product may not fit in an `Int`
                weights = Float64[Float64(legstates[x]) * reststates[T - x] for x in options]
            end
            if isempty(options)
                error("`$fname()`: No QN sector of the links fits at node $node !!")
            end
            c = options[_random_index(weights)]
            T = T - c
            for x in graph[node]
                if x != parent && leg in inds[x]
                    target[x] = c
                    refs[LFTNLink(x, node)] = (x, c)
                end
            end
        end
    end
    return refs
end

#################################################################################

# Largest dimension of the link between `node1` and `node2` before the reduction to
# `linkdims`, at most 2^30. A combiner multiplies the dimensions of the blocks of the legs it
# combines: the sites of a node and all its links but one. If the node has sites, all its
# links can be combined instead, with one of the sites left out. The cap of a link is the
# smaller of the caps of its two nodes, i.e., that of the node where these products are
# largest, so that they stay within an `Int` at every node.
_qn_link_cap(sites::Vector{<:Index}, graph::LFTNGraph{LFTNNode},
             site_to_node::Dict{Int, LFTNNode}, node1::LFTNNode, node2::LFTNNode)::Int =
    min(_qn_node_cap(sites, graph, site_to_node, node1),
        _qn_node_cap(sites, graph, site_to_node, node2))

#################################################################################

function _qn_node_cap(sites::Vector{<:Index}, graph::LFTNGraph{LFTNNode},
                      site_to_node::Dict{Int, LFTNNode}, node::LFTNNode)::Int
    sitesofnode = [n for (n, x) in site_to_node if x == node]
    sitebits = sum(n -> log2(dim(sites[n])), sitesofnode; init = 0.0)
    numlinks = isempty(sitesofnode) ? max(1, length(graph[node]) - 1) : length(graph[node])
    return 1 << clamp(floor(Int, (62 - sitebits) / max(1, numlinks)), 0, 30)
end

#################################################################################

function _lftn_ind_reducedim!(graph::LFTNGraph{LFTNNode},
                              inds::Dict{LFTNNode, Vector{Index{QNBlocks}}}, maxdim::Int,
                              refs::Dict{LFTNLink, Tuple{LFTNNode, QN}})::Nothing
    for node in graph.nodes
        indlocs = findall(x -> dim(x) > maxdim && hastags(x, "Link"), inds[node])
        for indloc in indlocs
            ind = inds[node][indloc]
            othernode = only(filter(x -> ind in inds[x], graph[node]))
            otherindloc = findfirst(x -> x == ind, inds[othernode])

            # The QN label of the reference block of this link, on this side: the subtree
            # charge flows into the parent, and out of the child
            child, subq = refs[LFTNLink(node, othernode)]
            s = node == child ? QN() - subq : subq
            keep = dir(ind) == ITensors.Out ? s : QN() - s

            qnblocks = _cap_blockdims(copy(space(ind)), maxdim, keep)
            inds[node][indloc] = Index(qnblocks; dir = dir(ind), tags = tags(ind))
            inds[othernode][otherindloc] = dag(inds[node][indloc])
        end
    end
    return nothing
end

#################################################################################

function _lftn_ind_cleanup_one!(graph::LFTNGraph{LFTNNode},
                                inds::Dict{LFTNNode, Vector{Index{QNBlocks}}}, node::LFTNNode,
                                fixedind::Index{QNBlocks})::Nothing

    indlocs = findall(x -> x != fixedind && hastags(x, "Link"), inds[node])
    for loc in indlocs
        indold = inds[node][loc]
        inds[node][loc] = indexintersection([indold],
                                            dag.(filter(x -> x != indold, inds[node]));
                                            dir = dir(indold),
                                            tags = tags(indold))

        othernode = only(filter(x -> indold in inds[x], graph[node]))
        otherloc = findfirst(x -> x == indold, inds[othernode])
        inds[othernode][otherloc] = dag(inds[node][loc])
    end
    return nothing
end

#################################################################################

_lftn_ind_spaces(inds::Dict{LFTNNode, Vector{Index{QNBlocks}}}) =
    Dict(node => space.(x) for (node, x) in inds)

#################################################################################

function _lftn_ind_cleanup!(graph::LFTNGraph{LFTNNode},
                            inds::Dict{LFTNNode, Vector{Index{QNBlocks}}},
                            center_node::LFTNNode, firstind::Index{QNBlocks})::Nothing

    # Internal invariant: the clean-up starts from an index of the central node
    @assert firstind in inds[center_node]
    bfs_path = nodes_from_bfs(graph, center_node; reverse = false)

    _lftn_ind_cleanup_one!(graph, inds, center_node, firstind)
    for node in bfs_path[2:end]
        prevnode = nextnode_in_path(graph, node, center_node)

        fixedind = commonind(inds[node], inds[prevnode])
        _lftn_ind_cleanup_one!(graph, inds, node, fixedind)
    end
    return nothing
end

#################################################################################

# Checks the sites, the loop-free `graph` and the node `site_to_node[n]` of each site `n`
function _check_lftn_structure(fname::String, sites::Vector{<:Index},
                               graph::LFTNGraph{LFTNNode},
                               site_to_node::Dict{Int, LFTNNode})::Nothing

    numsites = length(sites)
    allunique(sites) || error("`$fname()`: The site indices must be distinct !!")
    for b = 1 : numsites
        if !hastags(sites[b], "Site")
            error("""`$fname()`: Input site `Index` must have `tag="Site" !!""")
        end
    end

    if length(site_to_node) != numsites
        error("""`$fname()`: Size mismatch between `sites` and `site_to_node` !!""")
    end

    for b = 1 : numsites
        if !(b in keys(site_to_node))
            error("""`$fname()`: `site_to_node` does not have site "$b" !!""")
        end
        if !(site_to_node[b] in graph.nodes)
            error("""`$fname()`: `site_to_node["$b"]` does not exist in `graph` !!""")
        end
    end

    if LFTNNode() in graph.nodes
        error("`$fname()`: `LFTNNode()` is reserved for an absent node !!")
    end
    if has_cycle(graph)
        error("""`$fname()`: `graph` has loops in it !!""")
    end

    if any(node -> node[1] == 0, graph.nodes)
        error("`$fname()`: The nodes `(0, n)` are reserved for the sites !!")
    end

    if isempty(graph.nodes) || !_is_connected(graph)
        error("`$fname()`: `graph` is empty or not connected !!")
    end

    # A leaf without sites has nothing to hold
    for node in graph.nodes
        if length(graph[node]) == 1 && !(node in values(site_to_node))
            error("`$fname()`: Node $node is a leaf without sites !!")
        end
    end
    return nothing
end

#################################################################################

function _random_lftn_tensors(fname::String, sites::Vector{Index{T}},
                              graph::LFTNGraph{LFTNNode},
                              site_to_node::Dict{Int, LFTNNode}, linkdims::Int, qn::QN,
                              numclean::Int)::Tuple{Dict{LFTNNode, ITensor}, LFTNNode} where T

    _check_lftn_structure(fname, sites, graph, site_to_node)
    numsites = length(sites)

    # A node with two legs or fewer (sites and links) is redundant, and one without sites
    # can stop the bonds from growing. With fewer than 4 sites such a node cannot be avoided.
    if numsites >= 4
        for node in graph.nodes
            numlegs = length(graph[node]) + count(x -> x == node, values(site_to_node))
            if numlegs <= 2
                @warn "`$fname()`: Node $node has only $numlegs legs. It is redundant " *
                      "and can stop the bonds from growing."
            end
        end
    end

    if hasqns(sites)
        # The sectors that the sites can reach
        reachable = Set([QN()])
        for b = 1 : numsites
            reachable = Set(x + y.first for x in reachable for y in space(sites[b]))
        end
        if !any(x -> x == qn, reachable)
            error("`$fname()`: The sites cannot form the sector `$qn` !!")
        end
    end

    inds = Dict{LFTNNode, Vector{Index{T}}}()
    for node in graph.nodes
        inds[node] = Index{T}[]
    end
    for b = 1 : numsites
        node = site_to_node[b]
        push!(inds[node], sites[b])
    end

    center_node = find_eccentric_central_node(graph, collect(values(site_to_node)))
    bfs_path = nodes_from_bfs(graph, center_node; reverse = true)

    for node in bfs_path[begin:end-1]
        nextnode = nextnode_in_path(graph, node, center_node)
        # With QNs, the links start with all the sectors, and are reduced to `linkdims` below
        nextind = combineinds(inds[node];
                              maxdim = hasqns(sites) ?
                                  _qn_link_cap(sites, graph, site_to_node, node, nextnode) :
                                  linkdims,
                              tags = "Link,n=$(node[1])_$(node[2])")
        push!(inds[node], dag(nextind))
        push!(inds[nextnode], nextind)
    end

    if hasqns(sites)
        # One sector on each link that fits at every node: kept by every reduction below
        refs = _reference_charges(fname, graph, inds, center_node, qn)
        qnindex = Index(qn => 1; tags = "QN", dir = ITensors.In)
        push!(inds[center_node], qnindex)
        # Once a pass changes no `Index`, the clean-up changes nothing either, so it is
        # skipped until `_lftn_ind_reducedim!` changes some `Index` again
        stable = false
        for dummy = 1 : numclean
            oldspaces = _lftn_ind_spaces(inds)
            !stable && _lftn_ind_cleanup!(graph, inds, center_node, qnindex)
            _lftn_ind_reducedim!(graph, inds, (numclean * linkdims) ÷ dummy, refs)
            stable = _lftn_ind_spaces(inds) == oldspaces
        end
    end

    tensors = Dict{LFTNNode, ITensor}()
    for node in graph.nodes
        tensors[node] = random_itensor(inds[node])
        normalize!(tensors[node])
    end

    return tensors, center_node
end

#################################################################################

# Warns about the nodes without sites whose links all have dimension 1. No sweep can enlarge
# these links: a link cannot be larger than the product of the dimensions of the other legs
# of either of its two tensors.
function _warn_frozen_nodes(fname::String, psi::AbstractLFTN)::Nothing
    frozen = sort([node for node in psi.graph.nodes
                   if isempty(get(psi.nodesites, node, Int[])) &&
                      all(x -> dim(linkind(psi, node, x)) == 1, psi.graph[node])])
    if !isempty(frozen)
        @warn "`$fname()`: Nodes $frozen have no sites and only links of dimension 1, which " *
              "the sweeps cannot enlarge."
    end
    return nothing
end

#################################################################################

"""
    function random_lftn(sites::Vector{Index{T}}, graph::LFTNGraph{LFTNNode},
                         site_to_node::Dict{Int, LFTNNode};
                         linkdims::Int, qn::QN = QN(), numclean::Int = 100) where T

Returns a random loop-free tensor network (`LFTN`) on the site indices `sites` and any
loop-free `graph`, with bond dimension `linkdims`. With QNs, the network is in the symmetry
sector `qn`. The graph and the map `site_to_node` come from a graph function, such as
[`fork_graph`](@ref) or [`binary_tree_graph`](@ref), or are built by hand.

#### Arguments:
 - `sites::Vector{Index{T}}`: The site indices.
 - `graph::LFTNGraph{LFTNNode}`: The graph, e.g., from `fork_graph` or `binary_tree_graph`.
 - `site_to_node::Dict{Int, LFTNNode}`: Maps each site to its node.

#### Named arguments and their default values:
 - `linkdims::Int` (required): Initial bond dimension, the largest one. A link has fewer
   states if the sites on its side away from the orthogonality center form fewer. With QNs,
   the sites on both sides limit it, and it keeps only the symmetry sectors that they can
   form. A warning is given if a node without sites has only links of dimension 1, which
   the sweeps cannot enlarge. With QNs, start from a large value, such as 32 or 64.
 - `qn::QN = QN()`: The symmetry sector of the network (only with QNs).
 - `numclean::Int = 100`: Number of passes that bring the bond dimensions of a QN-conserving
   network close to `linkdims`. Not used without QNs.

#### Return values:
 - `::LFTN`: The network, normalized, with its orthogonality center on the central node of
   the graph.

#### Example:
    graph, site_to_node = fork_graph([4, 4, 4])
    sites = siteinds("Electron", 12; conserve_qns = true)

    qn = QN(("Nf", 12, -1), ("Sz", 0))
    psi = random_lftn(sites, graph, site_to_node; linkdims = 16, qn = qn)
"""
function random_lftn(sites::Vector{Index{T}}, graph::LFTNGraph{LFTNNode},
                     site_to_node::Dict{Int, LFTNNode};
                     linkdims::Int, qn::QN = QN(), numclean::Int = 100)::LFTN{T} where T
    tensors, center_node = _random_lftn_tensors("random_lftn", sites, graph, site_to_node,
                                                linkdims, qn, numclean)
    psi = LFTN(sites, graph, tensors, LFTNNode())
    orthogonalize!(psi, center_node; full = true, normalize = true, cutoff = 0.0,
                   maxdim = linkdims)
    _warn_frozen_nodes("random_lftn", psi)
    return psi
end

#################################################################################
