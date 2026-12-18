#################################################################################

"""
    mutable struct LFTNProjCouplingModel
        M::CouplingModel
        tensors::Dict{LFTNLink, IDTensors}
    end

    function LFTNProjCouplingModel(psi::AbstractLFTN, M::CouplingModel)

Environment of a loop-free tensor network for a Hamiltonian given as `CouplingModel`. For each
link, `tensors` holds the terms of the Hamiltonian contracted on the side of the link away
from the orthogonality center.
"""
mutable struct LFTNProjCouplingModel
    M::CouplingModel
    tensors::_LinkTensors
end

LFTNProjCouplingModel(psi::AbstractLFTN, M::CouplingModel) =
    LFTNProjCouplingModel(M, _LinkTensors(psi, M))

#################################################################################

"""
    Base.copy(env::LFTNProjCouplingModel)

Shallow copy of `LFTNProjCouplingModel`.
"""
Base.copy(env::LFTNProjCouplingModel) = LFTNProjCouplingModel(env.M, Base.copy(env.tensors))

#################################################################################

"""
    function position!(env::LFTNProjCouplingModel, psi::AbstractLFTN,
                       source_node::LFTNNode, destination_node::LFTNNode; kwargs...)

Moves the environment from `source_node` to `destination_node`. `psi` must already have its
orthogonality center at `destination_node`.
"""
position!(env::LFTNProjCouplingModel, psi::AbstractLFTN,
          source_node::LFTNNode, destination_node::LFTNNode; kwargs...) =
              _move_linktensors!(env.tensors, psi, source_node, destination_node; kwargs...)

#################################################################################

Base.eltype(env::LFTNProjCouplingModel, psi::AbstractLFTN) = Base.eltype(env.tensors, psi)

#################################################################################

"""
    function product(env::LFTNProjCouplingModel, psi::AbstractLFTN, v::ITensor)

Returns the product of the environment with `v` at the orthogonality center of `psi`.
"""
product(env::LFTNProjCouplingModel, psi::AbstractLFTN, v::ITensor) =
    product(env.tensors, psi, v)

#################################################################################

_rebuild_env(env::LFTNProjCouplingModel, psi::AbstractLFTN) = LFTNProjCouplingModel(psi, env.M)

#################################################################################

"""
    mutable struct LFTNProjPenalty{T <: LFTNProjCouplingModel}
        PH::T
        projs::Vector{_LinkProj}
        weight::Float64
    end

    function LFTNProjPenalty(psi::AbstractLFTN, PH::LFTNProjCouplingModel,
                             Ms::Vector{<:AbstractLFTN}; weight::Float64 = 1.0)

Adds `weight` times the projectors onto the states `Ms` to the environment `PH`. Used for
excited states.
"""
mutable struct LFTNProjPenalty{T <: LFTNProjCouplingModel}
    PH::T
    projs::Vector{_LinkProj}
    weight::Float64
end

LFTNProjPenalty(psi::AbstractLFTN, PH::LFTNProjCouplingModel, Ms::Vector{<:AbstractLFTN};
                weight::Float64 = 1.0) =
                    LFTNProjPenalty(PH, _LinkProj[_LinkProj(psi, x) for x in Ms], weight)

#################################################################################

"""
    Base.copy(env::LFTNProjPenalty)

Shallow copy of `LFTNProjPenalty`.
"""
Base.copy(env::LFTNProjPenalty) = LFTNProjPenalty(Base.copy(env.PH),
                                                  _LinkProj[Base.copy(x) for x in env.projs],
                                                  env.weight)

#################################################################################

"""
    function position!(env::LFTNProjPenalty, psi::AbstractLFTN,
                       source_node::LFTNNode, destination_node::LFTNNode; kwargs...)

Moves the environment and the projectors from `source_node` to `destination_node`. `psi` must
already have its orthogonality center at `destination_node`.
"""
function position!(env::LFTNProjPenalty, psi::AbstractLFTN,
                   source_node::LFTNNode, destination_node::LFTNNode; kwargs...)::Nothing
    position!(env.PH, psi, source_node, destination_node; kwargs...)
    for proj in env.projs
        _move_linkproj!(proj, psi, source_node, destination_node; kwargs...)
    end
    return nothing
end

#################################################################################

function Base.eltype(env::LFTNProjPenalty, psi::AbstractLFTN)
    elt = eltype(env.PH, psi)
    for proj in env.projs
        elt = promote_type(elt, eltype(proj, psi))
    end
    return elt
end

#################################################################################

"""
    function product(env::LFTNProjPenalty, psi::AbstractLFTN, v::ITensor)

Returns the product of the environment, with the penalty projectors, with `v` at the
orthogonality center of `psi`.
"""
function product(env::LFTNProjPenalty, psi::AbstractLFTN, v::ITensor)::ITensor
    Pv = product(env.PH, psi, v)
    for proj in env.projs
        Pv += env.weight * product(proj, psi, v)
    end
    return Pv
end

#################################################################################

_rebuild_env(env::LFTNProjPenalty, psi::AbstractLFTN) =
    LFTNProjPenalty(_rebuild_env(env.PH, psi),
                    _LinkProj[_LinkProj(psi, x.M) for x in env.projs],
                    env.weight)

#################################################################################

"""
    const LFTNProjEnv = Union{LFTNProjCouplingModel, LFTNProjPenalty}

The environments of loop-free tensor networks.
"""
const LFTNProjEnv = Union{LFTNProjCouplingModel, LFTNProjPenalty}

#################################################################################
