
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
