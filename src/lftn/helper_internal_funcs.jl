
#################################################################################

"""
    _minimum_power2_greater_than(n::Int)

Internal function to find the minimum number that is a power of 2 and greater than
the input number.
"""
function _minimum_power2_greater_than(n::Int)
    if n <= 0
        error("`_minimum_power2_greater_than()`: Input must be a positive integer !!")
    end    
    n -= 1
    n |= (n >>> 1)    
    while n & (n + 1) != 0
        n |= n >>> 1
    end    
    return n + 1
end

#################################################################################

"""
    _setdir_keep_flux(ind::Index, d::ITensors.Arrow)

Internal function that returns an `Index` with the arrow `d` and the same flux as `ind`
(the QNs are negated when the arrow is flipped). Dense indices are returned unchanged.
"""
function _setdir_keep_flux(ind::Index{QNBlocks}, d::ITensors.Arrow)::Index{QNBlocks}
    dir(ind) == d && return ind
    return Index([(-x.first) => x.second for x in space(ind)]; dir = d, tags = tags(ind))
end

_setdir_keep_flux(ind::Index{Int}, d::ITensors.Arrow)::Index{Int} = ind

#################################################################################

function _get_links(psi::AbstractLFTN, node::LFTNNode,
                    nextnode::LFTNNode)::Tuple{LFTNLink,
                                           Vector{LFTNLink}}
    next_link = LFTNLink(node, nextnode)
    prev_nodes = collect(filter(x -> x != nextnode, psi.graph[node]))
    site_poses = psi.nodesites[node]
    if length(site_poses) > 0
        append!(prev_nodes, LFTNNode[(0, x) for x in site_poses])
    end
    prev_links = LFTNLink[LFTNLink(node, x) for x in prev_nodes]
    return next_link, prev_links
end

function _get_links(psi::AbstractLFTN, node::LFTNNode)::Vector{LFTNLink}    

    nodes = collect(psi.graph[node])
    site_poses = psi.nodesites[node]
    if length(site_poses) > 0
        append!(nodes, LFTNNode[(0, x) for x in site_poses])
    end
    links = LFTNLink[LFTNLink(node, x) for x in nodes]
    return links
end

#################################################################################

#################################################################################

# Returns the parent of every node except `root`, and the nodes ordered such that every
# node comes before its parent
function _rooted_tree(graph::Graph{LFTNNode},
                      root::LFTNNode)::Tuple{Dict{LFTNNode, LFTNNode}, Vector{LFTNNode}}
    parent = Dict{LFTNNode, LFTNNode}()
    order = LFTNNode[root]
    ii = 1
    while ii <= length(order)
        node = order[ii]
        for x in graph[node]
            if x != root && !haskey(parent, x)
                parent[x] = node
                push!(order, x)
            end
        end
        ii += 1
    end
    return parent, reverse(order)
end

#################################################################################

# Returns the cheapest order to contract a few tensors, as a nested sequence for
# `ITensors.contract(tensors; sequence)`. The cost of a pairwise contraction is the product
# of the dimensions of all the indices involved. Exhaustive search over subsets.
function _contraction_sequence(tensors::Vector{ITensor})
    nt = length(tensors)
    nt == 1 && return 1
    nt == 2 && return Any[1, 2]

    # Indices of each tensor, as (key, dimension)
    indkey(i::Index) = (id(i), plev(i), tags(i))
    tinds = [Dict(indkey(i) => dim(i) for i in inds(T)) for T in tensors]

    numsubsets = (1 << nt) - 1
    openinds = Vector{Dict{Any, Int}}(undef, numsubsets)
    for mask = 1 : numsubsets
        counts = Dict{Any, Int}()
        dims = Dict{Any, Int}()
        for jj = 1 : nt
            if (mask >> (jj - 1)) & 1 == 1
                for (k, d) in tinds[jj]
                    counts[k] = get(counts, k, 0) + 1
                    dims[k] = d
                end
            end
        end
        openinds[mask] = Dict(k => dims[k] for k in keys(counts) if counts[k] == 1)
    end

    cost = fill(Inf, numsubsets)
    best = zeros(Int, numsubsets)
    for jj = 1 : nt
        cost[1 << (jj - 1)] = 0.0
    end
    for mask = 1 : numsubsets
        count_ones(mask) < 2 && continue
        sub = (mask - 1) & mask
        while sub > 0
            other = mask ⊻ sub
            if sub < other
                allinds = merge(openinds[sub], openinds[other])
                c = cost[sub] + cost[other] + prod(Float64, values(allinds); init = 1.0)
                if c < cost[mask]
                    cost[mask] = c
                    best[mask] = sub
                end
            end
            sub = (sub - 1) & mask
        end
    end

    function sequence(mask::Int)
        count_ones(mask) == 1 && return trailing_zeros(mask) + 1
        return Any[sequence(best[mask]), sequence(mask ⊻ best[mask])]
    end
    return sequence(numsubsets)
end
