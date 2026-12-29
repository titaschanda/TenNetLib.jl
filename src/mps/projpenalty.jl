
#################################################################################

"""
    mutable struct ProjPenalty{T <: ProjEnv}
        PH::T
        pm::Vector{ProjMPS2}
        weight::Float64
    end

The environment of an excited-state search: the environment of the Hamiltonian, plus
`weight` times the projector onto each penalty state.
 - `PH::T`: The environment of the Hamiltonian, of any kind.
 - `pm::Vector{ProjMPS2}`: The projectors onto the penalty states.
 - `weight::Float64`: Their weight.
"""
mutable struct ProjPenalty{T <: ProjEnv} <: AbstractProjEnv
    PH::T
    pm::Vector{ProjMPS2}
    weight::Float64
end

#################################################################################

"""
    function ProjPenalty(H, mpsv::Vector{MPS}; weight::Real)

Returns the `ProjPenalty` of the Hamiltonian `H` and the penalty states `mpsv`. `H` can be
an `MPO`, a `Vector{MPO}`, a `CouplingModel`, or any environment.

#### Named arguments and their default values:
 - `weight::Real` (required, `> 0`): Weight of the projectors onto the states `mpsv`. It
   must be larger than the energy differences between the state sought and the states
   `mpsv`.
"""
function ProjPenalty(H, mpsv::Vector{MPS}; weight::Real)::ProjPenalty
    _check_weight("ProjPenalty", weight)
    P = _projenv(H)
    _check_penalty_qns(P, mpsv)
    return ProjPenalty(P, ProjMPS2[ProjMPS2(m) for m in mpsv], Float64(weight))
end

function ProjPenalty{T}(H, mpsv::Vector{MPS}; weight::Real)::ProjPenalty{T} where T <: ProjEnv
    _check_weight("ProjPenalty", weight)
    P = _projenv(H)
    _check_penalty_qns(P, mpsv)
    return ProjPenalty{T}(P, ProjMPS2[ProjMPS2(m) for m in mpsv], Float64(weight))
end

# The penalty states must have QNs if and only if the Hamiltonian has (not checked for an
# environment of the user)
function _check_penalty_qns(P::ProjEnv, mpsv::Vector{MPS})::Nothing
    qns = _env_qns(P)
    isnothing(qns) && return nothing
    for m in mpsv
        _check_qns("ProjPenalty", qns, hasqns(m), "the Hamiltonian and a penalty state")
    end
    return nothing
end

_projenv(H::MPO) = ProjMPO(H)
_projenv(Hs::Vector{MPO}) = ProjMPOSum2(Hs)
_projenv(H::CouplingModel) = ProjCouplingModel(H)
_projenv(P::ProjEnv) = P

#################################################################################

Base.length(P::ProjPenalty) = Base.length(P.PH)

Base.copy(P::ProjPenalty) = ProjPenalty(Base.copy(P.PH), Base.copy.(P.pm), P.weight)

Base.eltype(P::ProjPenalty) = promote_type(eltype(P.PH), eltype.(P.pm)...)

nsite(P::ProjPenalty) = nsite(P.PH)

#################################################################################

function set_nsite!(Ps::ProjPenalty, nsite::Int)
    set_nsite!(Ps.PH, nsite)
    for P in Ps.pm
        set_nsite!(P, nsite)
    end
    return Ps
end

#################################################################################

"""
    function product(P::ProjPenalty, v::ITensor)::ITensor

Returns the effective Hamiltonian at the current position, with the penalty terms, applied
to `v`.
"""
function product(P::ProjPenalty, v::ITensor)::ITensor
    Pv = P.PH(v)
    for p in P.pm
        Pv += P.weight * product(p, v)
    end
    return Pv
end

#################################################################################

"""
    function position!(P::ProjPenalty, psi::MPS, pos::Int)

Computes the left and right environments of `psi` at position `pos`.
"""
function position!(P::ProjPenalty, psi::MPS, pos::Int)
    position!(P.PH, psi, pos)
    for p in P.pm
        position!(p, psi, pos)
    end
    return P
end

#################################################################################

function invalidate_env!(P::ProjPenalty, first::Int, last::Int)
    invalidate_env!(P.PH, first, last)
    for p in P.pm
        invalidate_env!(p, first, last)
    end
    return P
end

#################################################################################

ITensorMPS.noiseterm(P::ProjPenalty, phi::ITensor, ortho::String) =
    noiseterm(P.PH, phi, ortho)

#################################################################################
