
#################################################################################

"""
    mutable struct ProjMPS2 <: AbstractProjMPO
        lpos::Int
        rpos::Int
        nsite::Int
        M::MPS
        LR::Vector{ITensor}
        proj::Union{ITensor, Nothing}
    end


Environment of the projector onto a fixed MPS `M`, used for the penalty states of excited
states. `LR` holds the overlaps of `M` with the MPS `psi` being optimized, contracted on the
left and on the right of the sites being updated, and `proj` the projector at the current
position. A subtype of `AbstractProjMPO` of ITensorMPS.
"""
mutable struct ProjMPS2 <: AbstractProjMPO
    lpos::Int
    rpos::Int
    nsite::Int
    M::MPS
    LR::Vector{ITensor}
    proj::Union{ITensor, Nothing}
end

#################################################################################

"""
    function ProjMPS2(M::MPS)::ProjMPS2

Constructor of `ProjMPS2`.
"""
function ProjMPS2(M::MPS)::ProjMPS2
    return ProjMPS2(0, length(M) + 1, 2, M, Vector{ITensor}(undef, length(M)), nothing)
end

#################################################################################

"""
    function Base.length(P::ProjMPS2)

Returns the length of the underlying MPS/Environment.
"""
Base.length(P::ProjMPS2) = Base.length(P.M)

#################################################################################

"""
    function Base.copy(P::ProjMPS2)

Shallow copy `ProjMPS2`.
"""
Base.copy(P::ProjMPS2) = ProjMPS2(P.lpos, P.rpos, P.nsite, Base.copy(P.M), Base.copy(P.LR),
                                  P.proj)

#################################################################################

"""
    function set_nsite!(P::ProjMPS2, nsite::Int)::ProjMPS2

Sets `nsite` of the `ProjMPS2`.
"""
function set_nsite!(P::ProjMPS2, nsite::Int)::ProjMPS2
    P.nsite = nsite
    P.proj = nothing
    return P
end

#################################################################################

"""
    function Base.eltype(P::ProjMPS2)

Returns the element type (e.g., `Float64` or `ComplexF64`) of `ProjMPS2`.
"""
function Base.eltype(P::ProjMPS2)
    elt = eltype(lproj(P))
    for j in site_range(P)
        elt = promote_type(elt, eltype(P.M[j]))
    end
    return promote_type(elt, eltype(rproj(P)))
end

#################################################################################

function _makeL!(P::ProjMPS2, psi::MPS, k::Int)::Union{ITensor, Nothing}
    P.proj = nothing
    ll = P.lpos
    if ll ≥ k
        P.lpos = k
        return nothing
    end
    ll = max(ll, 0)
    L = lproj(P)
    while ll < k
        L = L * psi[ll + 1] * dag(_prime_links(P.M, ll + 1))
        P.LR[ll + 1] = L
        ll += 1
    end
    P.lpos = k
    return L
end

#################################################################################

"""
    function makeL!(P::ProjMPS2, psi::MPS, k::Int)::ProjMPS2

Computes the left environments of `psi` up to position `k`.
"""
function makeL!(P::ProjMPS2, psi::MPS, k::Int)::ProjMPS2
    _makeL!(P, psi, k)
    return P
end

#################################################################################

function _makeR!(P::ProjMPS2, psi::MPS, k::Int)::Union{ITensor, Nothing}
    P.proj = nothing
    rl = P.rpos
    if rl ≤ k
        P.rpos = k
        return nothing
    end
    N = length(P.M)
    rl = min(rl, N + 1)
    R = rproj(P)
    while rl > k
        R = R * psi[rl - 1] * dag(_prime_links(P.M, rl - 1))
        P.LR[rl - 1] = R
        rl -= 1
    end
    P.rpos = k
    return R
end

#################################################################################

"""
    function makeR!(P::ProjMPS2, psi::MPS, k::Int)::ProjMPS2

Computes the right environments of `psi` down to position `k`.
"""
function makeR!(P::ProjMPS2, psi::MPS, k::Int)::ProjMPS2
    _makeR!(P, psi, k)
    return P
end

#################################################################################

"""
    function position!(P::ProjMPS2, psi::MPS, k::Int)::ProjMPS2

Computes the left and right environments of `psi` at position `k`.
"""
function position!(P::ProjMPS2, psi::MPS, pos::Int)::ProjMPS2
    makeL!(P, psi, pos - 1)
    makeR!(P, psi, pos + nsite(P))
    return P
end

#################################################################################

"""
    function contract(P::ProjMPS2, v::ITensor)::ITensor

Returns `v * proj_mps(P)`, the overlap of `v` with the penalty state ``|M\\rangle`` at the
current position. `product` returns ``|M\\rangle\\langle M|v\\rangle`` instead, a tensor with
the indices of `v`.
"""
contract(P::ProjMPS2, v::ITensor)::ITensor = v * proj_mps(P)

#################################################################################

"""
    function proj_mps(P::ProjMPS2)::ITensor

Returns the projector of the `ProjMPS2` at the current position, computed once and stored.
"""
function proj_mps(P::ProjMPS2)::ITensor
    isnothing(P.proj) && (P.proj = _proj_mps(P))
    return P.proj
end

#################################################################################

function _proj_mps(P::ProjMPS2)::ITensor
    itensor_map = Union{ITensor,OneITensor}[lproj(P)]
    append!(itensor_map, [dag(_prime_links(P.M, n)) for n in site_range(P)])
    push!(itensor_map, rproj(P))

    if dim(first(itensor_map)) == 1
        reverse!(itensor_map)
    end

    m = ITensor(true)
    for it in itensor_map
        m *= it
    end
    return m
end

#################################################################################

"""
    function product(P::ProjMPS2, v::ITensor)::ITensor

Returns the projector onto the penalty state, at the current position, applied to `v`.
"""
function product(P::ProjMPS2, v::ITensor)::ITensor

    proj = proj_mps(P)
    Pv = (v * proj) * dag(proj)
    if order(Pv) != order(v)
        error(
            string(
                "The order of the ProjMPS2-ITensor product P*v is not equal to the ",
                "order of the ITensor v, this is probably due to an index mismatch.\n",
                "Common reasons for this error: \n",
                "(1) You are trying to multiply the ProjMPS2 with the $(nsite(P))-site ",
                "wave-function at the wrong position.\n",
                "(2) `orthogonalize!` was called, changing the MPS without updating ",
                "the ProjMPS.\n\n",
                "P*v inds: $(inds(Pv)) \n\n",
                "v inds: $(inds(v))",
            ),
        )
    end
    return Pv
end

#################################################################################

"""
    function (P::ProjMPS2)(v::ITensor)

Returns the projector onto the penalty state, at the current position, applied to `v`.
"""
(P::ProjMPS2)(v::ITensor) = product(P, v)

#################################################################################
