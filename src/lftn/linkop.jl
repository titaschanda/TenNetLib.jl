#################################################################################

# Internal environment of an `AbstractLFTNO`.
#
# Each link holds `<psi|H|psi>` contracted on the side of the link away from `center`, with
# the link indices of the bra primed. `centertensors` caches, for the current center, the
# tensors that multiply `v` in `product`, and `centerseq` the order of the contraction.
mutable struct _LinkOp{T} <: _AbstractLinkEnv
    tensors::Dict{LFTNLink, ITensor}
    center::LFTNNode
    H::AbstractLFTNO{T}
    centertensors::Union{Nothing, Vector{ITensor}}
    centerseq::Any
end

Base.copy(env::_LinkOp) = _LinkOp(Base.copy(env.tensors), env.center, env.H,
                                  env.centertensors, env.centerseq)

_reset_cache!(env::_LinkOp) = (env.centertensors = nothing)

#################################################################################

# Bra tensor of `psi` at `node`: all indices primed except the dummy QN index
function _bra(psi::AbstractLFTN, node::LFTNNode)::ITensor
    T = psi[node]
    return dag(prime(T, filter(!hastags("QN"), inds(T))...))
end

#################################################################################

# Computes the link from `node` toward the neighboring `nextnode`
function _compute_link!(env::_LinkOp, psi::AbstractLFTN,
                        node::LFTNNode, nextnode::LFTNNode)::Nothing
    tens = ITensor[psi[node], env.H[node], _bra(psi, node)]
    for x in psi.graph[node]
        x != nextnode && push!(tens, env.tensors[LFTNLink(x, node)])
    end
    env.tensors[LFTNLink(node, nextnode)] =
        ITensors.contract(tens; sequence = _contraction_sequence(tens))
    return nothing
end

#################################################################################

# Returns the product of the operator with `v` at the orthogonality center of `psi`
function product(env::_LinkOp, psi::AbstractLFTN, v::ITensor)::ITensor

    _check_center(env, psi)
    if isnothing(env.centertensors)
        _ensure_center!(env, psi)
        oc = env.center
        tens = ITensor[env.H[oc]]
        for x in psi.graph[oc]
            push!(tens, env.tensors[LFTNLink(x, oc)])
        end
        env.centertensors = tens
        env.centerseq = _contraction_sequence(ITensor[v; tens])
    end

    Hv = ITensors.contract(ITensor[v; env.centertensors]; sequence = env.centerseq)
    if order(Hv) != order(v)
        error(
            string(
                "`product()`: The order of the product H*v ",
                "is not equal to the order of the ITensor v, ",
                "this is probably due to an index mismatch !!"
            ),
        )
    end

    return noprime(Hv)
end

#################################################################################

function _LinkOp(psi::AbstractLFTN, H::AbstractLFTNO{T})::_LinkOp{T} where T

    if siteinds(psi) != siteinds(H)
        error("`ProjLFTNO()`: The network and the operator have different site indices !!")
    end
    if psi.graph != H.graph || psi.nodesites != H.nodesites
        error("`ProjLFTNO()`: The network and the operator have different structures !!")
    end
    if !hasnode(psi, orthocenter(psi))
        error("`ProjLFTNO()`: The network does not have an orthogonality center !!")
    end

    return _LinkOp(Dict{LFTNLink, ITensor}(), orthocenter(psi), H, nothing, nothing)
end

#################################################################################
