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

    next_link, prev_links = _get_links(psi, node, nextnode)
    tens = ITensor[env.tensors[x] for x in prev_links if haskey(env.tensors, x)]

    linktensor = dag(prime(env.M[node]; tags = "Link"))
    if length(tens) > 0
        linktensor = ITensors.contract(linktensor,
                                       tens...;
                                       sequence = ITensors.default_sequence())
    end
    env.tensors[next_link] = linktensor * psi[node]
    return nothing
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

# Projector onto `M` for the network `psi`
function _LinkProj(psi::AbstractLFTN{T}, M::AbstractLFTN{T})::_LinkProj where T

    if siteinds(psi) != siteinds(M)
        error("`LFTNProjPenalty()`: The networks have different site indices !!")
    end
    if psi.graph != M.graph
        error("`LFTNProjPenalty()`: The networks have different graphs !!")
    end
    if !hasnode(psi, orthocenter(psi))
        error("`LFTNProjPenalty()`: The network does not have an orthogonality center !!")
    end

    if hasqns(psi)
        qnnode_psi = qnnode(psi)
        qnind_psi = only(filter(hastags("QN"), inds(psi[qnnode_psi])))

        qnnode_M = qnnode(M)
        qnind_M = only(filter(hastags("QN"), inds(M[qnnode_M])))

        if (space(qnind_psi) != space(qnind_M))
            error("`LFTNProjPenalty()`: The networks do not have the same global QN !!")
        end

        # Give M the dummy QN index of psi, without changing psi or the input M
        M = copy(M)
        M.tensors[qnnode_M] = replaceind(M[qnnode_M], qnind_M, qnind_psi)
    end

    return _LinkProj(Dict{LFTNLink, ITensor}(), orthocenter(psi), M, nothing)
end

#################################################################################
