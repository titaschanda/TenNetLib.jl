
#################################################################################

function _lftn_ind_reducedim!(graph::Graph{LFTNNode}, inds::Dict{LFTNNode, Vector{Index{QNBlocks}}},
                             maxdim::Int)

    for node in graph.nodes
        indlocs = findall(x -> dim(x) > maxdim && hastags(x, "Link"), inds[node])

        for indloc in indlocs
            ind = inds[node][indloc]

            othernode = only(filter(x -> ind in inds[x], graph[node]))
            otherindloc = findfirst(x -> x == ind, inds[othernode])

            qnblocks = space(ind)
            blockdims::Vector{Int} = Int[x.second for x in qnblocks]

            if sum(blockdims) > maxdim
                blockdims = Int.(round.(maxdim * (blockdims / sum(blockdims))))
                blockdims = max.(1, blockdims)
                diff = sum(blockdims) - maxdim
                if diff > 0
                   ord = sortperm(blockdims; rev=true)
                    for ii = 1 : diff
                        if blockdims[ord[ii]] > 1
                            blockdims[ord[ii]] -= 1
                        end
                    end
                end

                for ii = 1 : length(qnblocks)
                    qnblocks[ii] = qnblocks[ii].first => blockdims[ii]
                end
                qnblocks = filter(x -> x.second > 0, qnblocks)
            end

            inds[node][indloc] = Index(qnblocks; dir = dir(ind), tags = tags(ind))
            inds[othernode][otherindloc] = dag(inds[node][indloc])

        end
    end
end

#################################################################################

function _lftn_ind_cleanup_one!(graph::Graph{LFTNNode}, inds::Dict{LFTNNode, Vector{Index{QNBlocks}}},
                               node::LFTNNode, fixedind::Index{QNBlocks})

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
end

#################################################################################

_lftn_ind_spaces(inds::Dict{LFTNNode, Vector{Index{QNBlocks}}}) =
    Dict(node => space.(x) for (node, x) in inds)

#################################################################################

function _lftn_ind_cleanup!(graph::Graph{LFTNNode}, inds::Dict{LFTNNode, Vector{Index{QNBlocks}}},
                           center_node::LFTNNode, firstind::Index{QNBlocks})

    @assert firstind in inds[center_node]
    bfs_path = nodes_from_bfs(graph, center_node; reverse=false)

    _lftn_ind_cleanup_one!(graph, inds, center_node, firstind)
    for node in bfs_path[2:end]
        prevnode = nextnode_in_path(graph, node, center_node)

        fixedind = commonind(inds[node], inds[prevnode])
        _lftn_ind_cleanup_one!(graph, inds, node, fixedind)
    end
end


#################################################################################

# Checks the sites, the loop-free `graph` and the node `site_to_node[n]` of each site `n`
function _check_lftn_structure(fname::String, sites::Vector{<:Index}, graph::Graph{LFTNNode},
                               site_to_node::Dict{Int, LFTNNode})::Nothing

    numsites = length(sites)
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

function _random_lftn_tensors(fname::String, sites::Vector{Index{T}}, graph::Graph{LFTNNode},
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
                @warn "`$fname()`: Node $node has only $numlegs legs. It is redundant and can stop the bonds from growing !!"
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
    bfs_path = nodes_from_bfs(graph, center_node; reverse=true)

    for node in bfs_path[begin:end-1]
        nextnode = nextnode_in_path(graph, node, center_node)
        # for QN give initial linkdims 2^30
        nextind = combineinds(inds[node];
                              maxdim = hasqns(sites) ? (1 << 30) : linkdims,
                              tags = "Link,n=$(node[1])_$(node[2])")
        push!(inds[node], dag(nextind))
        push!(inds[nextnode], nextind)
    end

    if hasqns(sites)
        qnindex = Index(qn => 1; tags = "QN", dir = ITensors.In)
        push!(inds[center_node], qnindex)
        # Once a pass changes no `Index`, the clean-up changes nothing either, so it is
        # skipped until `_lftn_ind_reducedim!` changes some `Index` again
        stable = false
        for dummy in 1:numclean
            oldspaces = _lftn_ind_spaces(inds)
            !stable && _lftn_ind_cleanup!(graph, inds, center_node, qnindex)
            _lftn_ind_reducedim!(graph, inds, (numclean*linkdims)÷dummy)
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

"""
    function random_lftn(sites::Vector{Index{T}}, graph::Graph{LFTNNode},
                         site_to_node::Dict{Int, LFTNNode};
                         linkdims::Int, qn::QN = QN(), numclean::Int = 100) where T

Returns an `LFTN` with random elements on any loop-free `graph`, from the site indices
`sites`, `site_to_node::Dict{Int, LFTNNode}` that maps each site to its node, the initial bond
dimension `linkdims` and (optional) global QN sector `qn`.

#### Named arguments and their default values:
 - `linkdims::Int` (required): Initial bond dimension.
 - `qn::QN = QN()`: Global QN sector.
 - `numclean::Int = 100`: Number of passes that bring the link dimensions of a QN-conserving
   network close to `linkdims`. Not used without QNs.

**Note**: For QN conserving networks, the bond dimension might be off by one or two from
`linkdims`.

#### Example:
    graph, site_to_node = fork_graph([4, 4, 4])
    sites = siteinds("Electron", 12; conserve_qns = true)
    psi = random_lftn(sites, graph, site_to_node; linkdims = 16,
                      qn = QN(("Nf", 12, -1), ("Sz", 0)))
"""
function random_lftn(sites::Vector{Index{T}}, graph::Graph{LFTNNode},
                     site_to_node::Dict{Int, LFTNNode};
                     linkdims::Int, qn::QN = QN(), numclean::Int = 100)::LFTN{T} where T
    tensors, center_node = _random_lftn_tensors("random_lftn", sites, graph, site_to_node,
                                                linkdims, qn, numclean)
    psi = LFTN(sites, graph, tensors, LFTNNode())
    orthogonalize!(psi, center_node; full = true, normalize = true, cutoff = 0.0,
                   maxdim = linkdims)
    return psi
end

#################################################################################
