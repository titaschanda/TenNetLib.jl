#################################################################################

# Internal supertype of the link environments `_LinkTensors` and `_LinkProj`.
#
# A subtype has the fields `tensors::Dict{LFTNLink, V}` and `center::LFTNNode`, and defines
# `_compute_link!(env, psi, node, nextnode)` and `_reset_cache!(env)`.
#
# The tensor of a link is the contraction of everything on the side of the link away from
# `center`. A link without an entry is not valid, and it is computed only when `product`
# needs it. Moving `center` invalidates the links on the way. The links `(0, n)` of the
# sites never change.
abstract type _AbstractLinkEnv end

#################################################################################

_issitelink(link::LFTNLink)::Bool = link.first[1] == 0 || link.second[1] == 0

#################################################################################

# Moves the center of the environment to `node`
function _position!(env::_AbstractLinkEnv, psi::AbstractLFTN, node::LFTNNode)::Nothing
    if !hasnode(psi, node)
        error("`position!()`: Node $node is not in the network !!")
    end
    node == env.center && return nothing
    # A center outside of the network: the environment held only the sites (see `_fresh_env`)
    if !hasnode(psi, env.center)
        env.center = node
        _reset_cache!(env)
        return nothing
    end

    path = shortest_path(psi.graph, env.center, node)
    for ii = 1 : length(path) - 1
        delete!(env.tensors, LFTNLink(path[ii], path[ii+1]))
    end
    env.center = node
    _reset_cache!(env)
    return nothing
end

#################################################################################

# Invalidates the link `link`, or every link except those of the sites
function _invalidate!(env::_AbstractLinkEnv, link::LFTNLink)::Nothing
    delete!(env.tensors, link)
    _reset_cache!(env)
    return nothing
end

function _invalidate!(env::_AbstractLinkEnv)::Nothing
    filter!(x -> _issitelink(x.first), env.tensors)
    _reset_cache!(env)
    return nothing
end

#################################################################################

# Computes the link from `node` toward `nextnode` if it is not valid, and first the links
# that it needs
function _ensure_link!(env::_AbstractLinkEnv, psi::AbstractLFTN,
                       node::LFTNNode, nextnode::LFTNNode)::Nothing
    haskey(env.tensors, LFTNLink(node, nextnode)) && return nothing
    for x in psi.graph[node]
        x != nextnode && _ensure_link!(env, psi, x, node)
    end
    _compute_link!(env, psi, node, nextnode)
    return nothing
end

# Checks that the environment is at the orthogonality center of `psi`
function _check_center(env::_AbstractLinkEnv, psi::AbstractLFTN)::Nothing
    if env.center != orthocenter(psi)
        error(string("`product()`: The environment is at $(env.center), but the orthogonality ",
                     "center is at $(orthocenter(psi)) !!"))
    end
    return nothing
end

# Computes every link at the center that is not valid
function _ensure_center!(env::_AbstractLinkEnv, psi::AbstractLFTN)::Nothing
    _check_center(env, psi)
    for x in psi.graph[env.center]
        _ensure_link!(env, psi, x, env.center)
    end
    return nothing
end

#################################################################################
