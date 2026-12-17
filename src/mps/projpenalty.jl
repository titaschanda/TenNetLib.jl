
#################################################################################

"""
    mutable struct ProjPenalty{T <: ProjEnv}
        PH::T
        pm::Vector{ProjMPS2}
        weight::Float64
    end

Holds Environments `PH` of any kind, plus `weight` times the projectors onto given MPS.
Used for excited states.
"""
mutable struct ProjPenalty{T <: ProjEnv} <: AbstractProjEnv
    PH::T
    pm::Vector{ProjMPS2}
    weight::Float64
end

const ProjMPO_MPS2 = ProjPenalty{ProjMPO}
const ProjMPOSum_MPS = ProjPenalty{ProjMPOSum2}
const ProjCouplingModel_MPS = ProjPenalty{ProjCouplingModel}

#################################################################################

"""
    ProjPenalty(H, mpsv::Vector{MPS}; weight=1.0)

Constructor of the `ProjPenalty`. `H` can be `MPO`, `Vector{MPO}`, `CouplingModel`, or
any environment.
"""
ProjPenalty(H, mpsv::Vector{MPS}; weight=1.0) =
    ProjPenalty(_projenv(H), ProjMPS2[ProjMPS2(m) for m in mpsv], Float64(weight))

ProjPenalty{T}(H, mpsv::Vector{MPS}; weight=1.0) where T <: ProjEnv =
    ProjPenalty{T}(_projenv(H), ProjMPS2[ProjMPS2(m) for m in mpsv], Float64(weight))

_projenv(H::MPO) = ProjMPO(H)
_projenv(Hs::Vector{MPO}) = ProjMPOSum2(Hs)
_projenv(H::CouplingModel) = ProjCouplingModel(H)
_projenv(P::ProjEnv) = P

#################################################################################

Base.length(P::ProjPenalty) = Base.length(P.PH)

Base.size(P::ProjPenalty) = Base.size(P.PH)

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
    product(P::ProjPenalty, v::ITensor)::ITensor

Compute the `Matrix-Vector` product between ProjPenalty and input ITensor `v`.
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
    position!(P::ProjPenalty, psi::MPS, pos::Int)

Compute Left and Right Environments for the MPS `psi` at position `pos`.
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
