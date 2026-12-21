#################################################################################

# Internal environment of the projector onto the state `M`, used for excited states.
#
# Each link holds the overlap of `M` and `psi` on the side of the link away from `center`.
# `centervec` caches, for the current center, the projection of `M` onto the local basis
# of `psi` at the center: the projector acts as `|centervec><centervec|`.
mutable struct _LinkProj{S <: AbstractLFTN} <: _AbstractLinkEnv
    tensors::Dict{LFTNLink, ITensor}
    center::LFTNNode
    M::S
    centervec::Union{Nothing, ITensor}
end

Base.copy(env::_LinkProj) = _LinkProj(Base.copy(env.tensors), env.center, env.M, env.centervec)

_reset_cache!(env::_LinkProj) = (env.centervec = nothing)

#################################################################################

# Computes the link from `node` toward the neighboring `nextnode`
function _compute_link!(env::_LinkProj, psi::AbstractLFTN,
                        node::LFTNNode, nextnode::LFTNNode)::Nothing
    env.tensors[LFTNLink(node, nextnode)] = _link_tensor(env, psi, node, nextnode, psi[node])
    return nothing
end

#################################################################################

# The environment of the link from `node` to `nextnode`, with the tensor `phi` at `node`
function _link_tensor(env::_LinkProj, psi::AbstractLFTN, node::LFTNNode, nextnode::LFTNNode,
                      phi::ITensor)::ITensor
    _, prev_links = _get_links(psi, node, nextnode)
    tens = ITensor[env.tensors[x] for x in prev_links if haskey(env.tensors, x)]

    linktensor = dag(prime(env.M[node]; tags = "Link"))
    if length(tens) > 0
        linktensor = ITensors.contract(linktensor,
                                       tens...;
                                       sequence = ITensors.default_sequence())
    end
    return linktensor * phi
end

#################################################################################

# Returns the product of the projector with `v` at the orthogonality center of `psi`
function product(env::_LinkProj, psi::AbstractLFTN, v::ITensor)::ITensor

    _check_center(env, psi)
    if isnothing(env.centervec)
        _ensure_center!(env, psi)
        oc = env.center
        tens = ITensor[env.tensors[x] for x in _get_links(psi, oc) if haskey(env.tensors, x)]
        centervec = dag(prime(env.M[oc]; tags = "Link"))
        if length(tens) > 0
            centervec = ITensors.contract(centervec,
                                          tens...;
                                          sequence = ITensors.default_sequence())
        end
        env.centervec = centervec
    end

    Pv = (env.centervec * v) * dag(env.centervec)
    if order(Pv) != order(v)
        error(
            string(
                "`product()`: The order of the projector-ITensor product P*v ",
                "is not equal to the order of the ITensor v, ",
                "this is probably due to an index mismatch !!"
            ),
        )
    end

    return noprime(Pv)
end

#################################################################################

# Projector onto `M` for the network `psi`. A penalty state with QNs is made dense for a
# dense network.
function _LinkProj(psi::AbstractLFTN, M::AbstractLFTN)::_LinkProj

    if siteinds(psi) != siteinds(M)
        error("`LFTNProjPenalty()`: The networks have different site indices !!")
    end
    if psi.graph != M.graph || psi.nodesites != M.nodesites
        error("`LFTNProjPenalty()`: The networks have different structures !!")
    end
    if !hasnode(psi, orthocenter(psi))
        error("`LFTNProjPenalty()`: The network does not have an orthogonality center !!")
    end

    if hasqns(psi)
        !hasqns(M) &&
            error("`LFTNProjPenalty()`: The network has QNs, but a penalty state does not !!")
        # Give M the dummy QN index of psi, on the same node, without changing the input M
        M = copy(M)
        _match_qnind!(M, psi, "LFTNProjPenalty")
    elseif hasqns(M)
        # Dense, without the dummy QN index, which a dense network does not have
        qn_node = qnnode(M)
        M = _dense(M)
        qind = only(filter(hastags("QN"), inds(M[qn_node])))
        M.tensors[qn_node] = M[qn_node] * onehot(qind => 1)
    end

    return _LinkProj(Dict{LFTNLink, ITensor}(), orthocenter(psi), M, nothing)
end

#################################################################################
