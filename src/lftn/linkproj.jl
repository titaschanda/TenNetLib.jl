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

# The tensor of `M` at `node` with its links primed. The links are found by their connections,
# not by their tags: every index but the sites and the QN index is primed, as in `inner`.
function _primed_links(M::AbstractLFTN, node::LFTNNode)::ITensor
    T = M[node]
    links = filter(i -> !hastags(i, "QN") && !(i in M.sites), inds(T))
    return isempty(links) ? T : prime(T, links)
end

#################################################################################

# The environment of the link from `node` to `nextnode`, with the tensor `phi` at `node`
function _link_tensor(env::_LinkProj, psi::AbstractLFTN, node::LFTNNode, nextnode::LFTNNode,
                      phi::ITensor)::ITensor
    _, prev_links = _get_links(psi, node, nextnode)
    tens = ITensor[env.tensors[x] for x in prev_links if haskey(env.tensors, x)]

    linktensor = dag(_primed_links(env.M, node))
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
        centervec = dag(_primed_links(env.M, oc))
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

# Projector onto `M` for the network `psi`. The network and `M` must both have QNs or both
# not.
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

    _check_qns("LFTNProjPenalty", hasqns(psi), hasqns(M), "the network and a penalty state")
    # A copy, so that later changes of the state given by the user (e.g., a move of its
    # orthogonality center) do not change the projector. Kept as an `LFTN`, so that the
    # projectors of penalty states of any type have one type.
    M = M isa BTTN ? LFTN(M) : copy(M)
    # Give M the QN index of psi, on the same node
    hasqns(psi) && _match_qnind!(M, psi, "LFTNProjPenalty")
    return _LinkProj(Dict{LFTNLink, ITensor}(), orthocenter(psi), M, nothing)
end

#################################################################################
