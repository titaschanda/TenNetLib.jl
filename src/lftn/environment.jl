#################################################################################

"""
    abstract type AbstractLFTNProjEnv end

Parent type of the environments of loop-free tensor networks that can be used in
`StateEnvs`. An environment has a center, the node where it acts. The tensors of the network
change only at the center, or after `invalidate_env!` is called.

A new environment `P::MyEnv`, where `MyEnv <: AbstractLFTNProjEnv`, must define the
following methods:
 - `Base.copy(P)`.
 - `position!(P, psi::AbstractLFTN, node::LFTNNode)`: Move the center to `node`. `psi`
   already has its orthogonality center at `node`.
 - `product(P, psi::AbstractLFTN, v::ITensor)`: matrix-vector product at the center.
 - `invalidate_env!(P, link::LFTNLink)`: Discard the environment of `link`, whose tensors
   have changed.
 - `invalidate_env!(P)`: Discard all the environments.
 - `applyH(P, phi::AbstractLFTN; kwargs...)`: Optional, only for Global Subspace Expansion
   (`krylov_extend!`); returns ``H|\\phi\\rangle`` as a network.

#### Example:
    import ITensorMPS: position!
    import ITensors: product
    import TenNetLib: invalidate_env!

    # an environment that adds a constant `shift` to another one
    struct ShiftedTreeEnv{T} <: AbstractLFTNProjEnv
        PH::T
        shift::Float64
    end
    Base.copy(P::ShiftedTreeEnv) = ShiftedTreeEnv(copy(P.PH), P.shift)
    position!(P::ShiftedTreeEnv, psi::AbstractLFTN, node::LFTNNode) =
        (position!(P.PH, psi, node); P)
    product(P::ShiftedTreeEnv, psi::AbstractLFTN, v::ITensor) =
        product(P.PH, psi, v) + P.shift * v
    invalidate_env!(P::ShiftedTreeEnv, link::LFTNLink) = (invalidate_env!(P.PH, link); P)
    invalidate_env!(P::ShiftedTreeEnv) = (invalidate_env!(P.PH); P)

    sysenv = StateEnvs(psi0, ShiftedTreeEnv(ProjLFTNO(psi0, H), 1.0))
"""
abstract type AbstractLFTNProjEnv end

#################################################################################

"""
    mutable struct LFTNProjCouplingModel <: AbstractLFTNProjEnv
        tensors::_LinkTensors
        opcache::Union{Nothing, Tuple{Float64, LFTNO}}
    end

    function LFTNProjCouplingModel(psi::AbstractLFTN, M::CouplingModel)

Environment of a loop-free tensor network for a Hamiltonian given as `CouplingModel`. For each
link, it holds the terms of the Hamiltonian contracted on the side of the link away from the
center. The environments are computed when `product` needs them.

A network with QNs needs a `CouplingModel` with QNs. For a dense network, the QNs of the
`CouplingModel` are removed.

`opcache` keeps the operator network built from the terms by `applyH` (used by Global Subspace
Expansion), with the cutoff of its compression, unless `applyH` is called with
`cache_operator = false`.
"""
mutable struct LFTNProjCouplingModel <: AbstractLFTNProjEnv
    tensors::_LinkTensors
    opcache::Union{Nothing, Tuple{Float64, LFTNO}}
end

LFTNProjCouplingModel(psi::AbstractLFTN, M::CouplingModel) =
    LFTNProjCouplingModel(_LinkTensors(psi, M), nothing)

#################################################################################

"""
    function Base.copy(env::LFTNProjCouplingModel)

Shallow copy of `LFTNProjCouplingModel`. The copy shares the kept operator network.
"""
Base.copy(env::LFTNProjCouplingModel) = LFTNProjCouplingModel(Base.copy(env.tensors),
                                                              env.opcache)

#################################################################################

"""
    function position!(env::LFTNProjCouplingModel, psi::AbstractLFTN, node::LFTNNode)

Moves the center of the environment to `node`.
"""
function position!(env::LFTNProjCouplingModel, psi::AbstractLFTN, node::LFTNNode)
    _position!(env.tensors, psi, node)
    return env
end

#################################################################################

"""
    function invalidate_env!(env::LFTNProjCouplingModel, link::LFTNLink)
    function invalidate_env!(env::LFTNProjCouplingModel)

Discards the environment of `link`, or all the environments.
"""
function invalidate_env!(env::LFTNProjCouplingModel, link::LFTNLink)
    _invalidate!(env.tensors, link)
    return env
end

function invalidate_env!(env::LFTNProjCouplingModel)
    _invalidate!(env.tensors)
    return env
end

#################################################################################

"""
    function product(env::LFTNProjCouplingModel, psi::AbstractLFTN, v::ITensor)

Returns the product of the environment with `v` at the orthogonality center of `psi`.
"""
product(env::LFTNProjCouplingModel, psi::AbstractLFTN, v::ITensor) =
    product(env.tensors, psi, v)

#################################################################################

# Whether two networks (or a network and an operator) have the same graph, sites and nodes of
# the sites
_same_structure(x, y)::Bool =
    x.graph == y.graph && x.nodesites == y.nodesites && siteinds(x) == siteinds(y)

#################################################################################

# Checks that the environment `P` was built for a network with the structure of `psi`. A
# user-defined environment is not checked.
_check_env_structure(fname::String, P::AbstractLFTNProjEnv, psi::AbstractLFTN)::Nothing =
    nothing

# The terms of a `CouplingModel` are kept on the links of the sites of the network that built
# the environment
function _check_env_structure(fname::String, P::LFTNProjCouplingModel,
                              psi::AbstractLFTN)::Nothing
    numfound = 0
    for n = 1 : numsites(psi)
        terms = get(P.tensors.tensors, LFTNLink((0, n), sitenode(psi, n)), nothing)
        isnothing(terms) && continue
        numfound += 1
        if !all(t -> hasind(t, siteind(psi, n)), values(terms))
            error("`$fname()`: The network and the environment have different sites !!")
        end
    end
    if numfound != count(_issitelink, keys(P.tensors.tensors))
        error("`$fname()`: The network does not have the structure of the environment !!")
    end
    return nothing
end

#################################################################################

"""
    mutable struct ProjLFTNO <: AbstractLFTNProjEnv
        tensors::_LinkOp
    end

    function ProjLFTNO(psi::AbstractLFTN, H::AbstractLFTNO)

Environment of a network for a Hamiltonian given as `LFTNO` or `BTTNO`. The network must have
the structure and the sites of `H`. For each link, it holds ``\\langle\\psi|H|\\psi\\rangle`` contracted on the
side of the link away from the center. The environments are computed when `product` needs
them.
"""
mutable struct ProjLFTNO <: AbstractLFTNProjEnv
    tensors::_LinkOp
end

ProjLFTNO(psi::AbstractLFTN, H::AbstractLFTNO) =
    ProjLFTNO(_LinkOp(psi, _operator_for("ProjLFTNO", psi, H)))

#################################################################################

"""
    function Base.copy(env::ProjLFTNO)

Shallow copy of `ProjLFTNO`.
"""
Base.copy(env::ProjLFTNO) = ProjLFTNO(Base.copy(env.tensors))

#################################################################################

function _check_env_structure(fname::String, P::ProjLFTNO, psi::AbstractLFTN)::Nothing
    if !_same_structure(P.tensors.H, psi)
        error("`$fname()`: The network does not have the structure of the operator !!")
    end
    return nothing
end

#################################################################################

"""
    function position!(env::ProjLFTNO, psi::AbstractLFTN, node::LFTNNode)

Moves the center of the environment to `node`.
"""
function position!(env::ProjLFTNO, psi::AbstractLFTN, node::LFTNNode)
    _position!(env.tensors, psi, node)
    return env
end

#################################################################################

"""
    function invalidate_env!(env::ProjLFTNO, link::LFTNLink)
    function invalidate_env!(env::ProjLFTNO)

Discards the environment of `link`, or all the environments.
"""
function invalidate_env!(env::ProjLFTNO, link::LFTNLink)
    _invalidate!(env.tensors, link)
    return env
end

function invalidate_env!(env::ProjLFTNO)
    _invalidate!(env.tensors)
    return env
end

#################################################################################

"""
    function product(env::ProjLFTNO, psi::AbstractLFTN, v::ITensor)

Returns the product of the environment with `v` at the orthogonality center of `psi`.
"""
product(env::ProjLFTNO, psi::AbstractLFTN, v::ITensor) = product(env.tensors, psi, v)

#################################################################################

"""
    mutable struct LFTNProjPenalty{T <: AbstractLFTNProjEnv} <: AbstractLFTNProjEnv
        PH::T
        projs::Vector{_LinkProj}
        weight::Float64
    end

    function LFTNProjPenalty(psi::AbstractLFTN, PH::AbstractLFTNProjEnv,
                             Ms::Vector{<:AbstractLFTN}; weight::Float64 = 1.0)

Adds `weight` times the projectors onto the states `Ms` to any environment `PH`. Used for
excited states.
"""
mutable struct LFTNProjPenalty{T <: AbstractLFTNProjEnv} <: AbstractLFTNProjEnv
    PH::T
    projs::Vector{_LinkProj}
    weight::Float64
end

LFTNProjPenalty(psi::AbstractLFTN, PH::AbstractLFTNProjEnv, Ms::Vector{<:AbstractLFTN};
                weight::Float64 = 1.0) =
                    LFTNProjPenalty(PH, _LinkProj[_LinkProj(psi, x) for x in Ms], weight)

#################################################################################

function _check_env_structure(fname::String, P::LFTNProjPenalty, psi::AbstractLFTN)::Nothing
    _check_env_structure(fname, P.PH, psi)
    for proj in P.projs
        if !_same_structure(proj.M, psi)
            error("`$fname()`: The network does not have the structure of the penalty states !!")
        end
    end
    return nothing
end

#################################################################################

"""
    function Base.copy(env::LFTNProjPenalty)

Shallow copy of `LFTNProjPenalty`.
"""
Base.copy(env::LFTNProjPenalty) = LFTNProjPenalty(Base.copy(env.PH),
                                                  _LinkProj[Base.copy(x) for x in env.projs],
                                                  env.weight)

#################################################################################

"""
    function position!(env::LFTNProjPenalty, psi::AbstractLFTN, node::LFTNNode)

Moves the center of the environment and of the projectors to `node`.
"""
function position!(env::LFTNProjPenalty, psi::AbstractLFTN, node::LFTNNode)
    position!(env.PH, psi, node)
    for proj in env.projs
        _position!(proj, psi, node)
    end
    return env
end

#################################################################################

"""
    function invalidate_env!(env::LFTNProjPenalty, link::LFTNLink)
    function invalidate_env!(env::LFTNProjPenalty)

Discards the environment and the projectors of `link`, or all of them.
"""
function invalidate_env!(env::LFTNProjPenalty, link::LFTNLink)
    invalidate_env!(env.PH, link)
    for proj in env.projs
        _invalidate!(proj, link)
    end
    return env
end

function invalidate_env!(env::LFTNProjPenalty)
    invalidate_env!(env.PH)
    for proj in env.projs
        _invalidate!(proj)
    end
    return env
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
