
#################################################################################
"""
    mutable struct _LinkProj{T}
        tensors::Dict{LFTNLink, ITensor}
        M::AbstractLFTN{T}
    end

Holds projectors at different links of the network. Required to calculate excited state or
overlap with another state.

 - `tensors::Dict{LFTNLink, ITensor}`: Tensors are each link.
 - `M::AbstractLFTN`: The network to project.
"""
mutable struct _LinkProj{T}
    tensors::Dict{LFTNLink, ITensor}    
    M::AbstractLFTN{T}
end

#################################################################################

"""
    Base.copy(env::_LinkProj)

Shallow copy of `_LinkProj`. The projected network `M` is shared.
"""
Base.copy(env::_LinkProj) = _LinkProj(Base.copy(env.tensors), env.M)

#################################################################################

"""
    Base.getindex(env::_LinkProj, node1::LFTNNode, node2::LFTNNode)
    Base.getindex(env::_LinkProj, link::LFTNLink)

Returns the projector tensor at a link.
"""
Base.getindex(env::_LinkProj, node1::LFTNNode, node2::LFTNNode) =
    Base.getindex(env.tensors, LFTNLink(node1, node2))

Base.getindex(env::_LinkProj, link::LFTNLink) =
    Base.getindex(env.tensors, link)

#################################################################################

"""
    Base.setindex!(env::_LinkProj, tensors::ITensor, node1::LFTNNode, node2::LFTNNode)
    Base.setindex!(env::_LinkProj, tensors::ITensor, link::LFTNLink)

Sets the projector tensor at a link.
"""
Base.setindex!(env::_LinkProj, tensors::ITensor, node1::LFTNNode, node2::LFTNNode) =
    Base.setindex!(env.tensors, tensors, LFTNLink(node1, node2))

Base.setindex!(env::_LinkProj, tensors::ITensor, link::LFTNLink) =
    Base.setindex!(env.tensors, tensors, link)

#################################################################################

"""
    function _move_linkproj_to_next!(env::_LinkProj, psi::AbstractLFTN,
                                    node::LFTNNode, nextnode::LFTNNode)::Nothing

Moves the projectors to a neighboring node.
"""
function _move_linkproj_to_next!(env::_LinkProj, psi::AbstractLFTN,
                                node::LFTNNode, nextnode::LFTNNode)::Nothing
    
    if !hasnode(psi, node) || !hasnode(psi, nextnode)
        error("`_move_linkproj_to_next!()`: Input position is ill-defined !!")
    end
    if !isneighbor(psi, node, nextnode)
        error("`_move_linkproj_to_next!()`: Input nodes are not neighbors !!")
    end

    next_link, prev_links  = _get_links(psi, node, nextnode)    
    tens = ITensor[env[x] for x in prev_links if haskey(env.tensors, x)]
    
    phiA = psi[node]    
    env[next_link] = dag(prime(env.M[node]; tags = "Link"))

    if length(tens) > 0
        env[next_link] = ITensors.contract(env[next_link],
                                           tens...;
                                           sequence = ITensors.default_sequence())
    end
    env[next_link] *= phiA

    return nothing
end

#################################################################################

"""
    function _move_linkproj!(env::_LinkProj, psi::AbstractLFTN,
                            source_node::LFTNNode,
                            destination_node::LFTNNode;
                            kwargs...)::Nothing

Moves the projectors from `source_node` to `destination_node`.
"""
function _move_linkproj!(env::_LinkProj, psi::AbstractLFTN,
                        source_node::LFTNNode,
                        destination_node::LFTNNode;
                        kwargs...)::Nothing

    if !hasnode(psi, source_node) || !hasnode(psi, destination_node)
        error("`_move_linkproj!()`: Input position is ill-defined !!")
    end

    if source_node == destination_node
        return nothing
    end

    to_omit::Union{LFTNNode, Nothing} = get(kwargs, :node_to_skip, nothing)    
    path = shortest_path(psi.graph, source_node, destination_node)    
    for dummy = 1 : length(path) - 1
        node1 = path[dummy]
        node2 = path[dummy+1]        
        if node1 == to_omit
            continue
        end
        _move_linkproj_to_next!(env, psi, node1, node2)
    end
    return nothing
end

#################################################################################

"""
    function Base.eltype(env::_LinkProj, psi::AbstractLFTN)

Element type (i.e., `Float64` or `ComplexF64`).
"""
function Base.eltype(env::_LinkProj, psi::AbstractLFTN)
    oc = orthocenter(psi)
    links = _get_links(psi, oc)
    elt = Bool
    for ll in links
        if haskey(env.tensors, ll)
            elt = promote_type(elt, eltype(env[ll]))
        end
    end
    return elt
end
    
#################################################################################

"""
    function contract(env::_LinkProj, psi::AbstractLFTN, v::ITensor)::ITensor

Returns the contraction of the projector with input `v`. The contraction is performed at
the orthogonality center of `psi`.
"""
function contract(env::_LinkProj, psi::AbstractLFTN, v::ITensor)::ITensor
    
    oc = orthocenter(psi)
    links = _get_links(psi, oc)
    tens = ITensor[env[x] for x in links if haskey(env.tensors, x)]

    Hv = ITensors.contract(dag(prime(env.M[oc]; tags = "Link")),
                           tens...;
                           sequence = ITensors.default_sequence())
    Hv *= v
    return Hv
end

#################################################################################

"""
    function product(env::_LinkProj, psi::AbstractLFTN, v::ITensor)::ITensor

Returns the product of the projector with input `v`. The contraction is performed at
the orthogonality center of `psi`.
"""
function product(env::_LinkProj, psi::AbstractLFTN, v::ITensor)::ITensor
    Pv = contract(env, psi, v) * dag(contract(env, psi, ITensor(true)))
    if order(Pv) != order(v)
        error(
            string(
                "The order of the _LinkProj-ITensor product P*v ", 
                "is not equal to the order of the ITensor v, ",
                "this is probably due to an index mismatch."
            ),
        )
    end
    
    return noprime(Pv)
end

#################################################################################

"""
    function _LinkProj(psi::AbstractLFTN{T}, M::AbstractLFTN{T})::_LinkProj where T

Constructor for the `_LinkProj`.
"""
function _LinkProj(psi::AbstractLFTN{T}, M::AbstractLFTN{T})::_LinkProj where T

    if siteinds(psi) != siteinds(M)
        error("`_LinkProj()`: The networks have different site indices !!")
    end
    if psi.graph != M.graph
        error("`_LinkProj()`: The networks have different graphs !!")
    end
        
    if !hasnode(psi, orthocenter(psi))
        error("`_LinkProj()`: The network does not have an orthogonality center !!")
    end

    if hasqns(psi)
        qnnode_psi = qnnode(psi)
        qnind_psi = only(filter(hastags("QN"), inds(psi[qnnode_psi])))

        qnnode_M = qnnode(M)
        qnind_M = only(filter(hastags("QN"), inds(M[qnnode_M])))

        if (space(qnind_psi) != space(qnind_M))
            error("`_LinkProj()`: The networks do not have the same global QN !!")
        end

        # Give M the dummy QN index of psi, without changing psi or the input M
        M = copy(M)
        M.tensors[qnnode_M] = replaceind(M[qnnode_M], qnind_M, qnind_psi)
    end
        
    env = _LinkProj(Dict{LFTNLink, ITensor}(), M)
    
    oc = orthocenter(psi)
    path = nodes_from_bfs(psi.graph, oc; reverse=true)
    for dummy = 1 : length(path) - 1
        node1 = path[dummy]
        node2 = nextnode_in_path(psi.graph, node1, oc)
        _move_linkproj_to_next!(env, psi, node1, node2)
    end

    return env
end

#################################################################################
