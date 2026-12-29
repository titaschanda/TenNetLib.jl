#################################################################################

"""
    abstract type AbstractLFTNProjEnv end

The parent type of the environments of loop-free networks, built-in and user-defined.
`StateEnvs`, and so DMRG and TDVP, accept its subtypes. An environment has a center, the
node where it acts. It assumes that the tensors of the network change only at the center.
After any other change, `invalidate_env!` must be called.

A new environment `P::MyEnv`, where `MyEnv <: AbstractLFTNProjEnv`, must define these
methods:
 - `Base.copy(P)`.
 - `position!(P, psi::AbstractLFTN, node::LFTNNode)`: Moves the center to `node`. `psi`
   already has its orthogonality center at `node`.
 - `product(P, psi::AbstractLFTN, v::ITensor)`: Returns the effective Hamiltonian at the
   center applied to `v`.
 - `invalidate_env!(P, link::LFTNLink)`: Discards the environment of `link`, whose tensors
   have changed.
 - `invalidate_env!(P)`: Discards all the environments.

One more method is optional:
 - `applyH(P, phi::AbstractLFTN; kwargs...)`: Needed only for Global Subspace Expansion
   (`krylov_extend!`). Returns ``H|\\phi\\rangle`` as a network.

#### Example:
    import ITensorMPS: position!
    import ITensors: product
    import TenNetLib: invalidate_env!

    # an environment that adds a constant shift to another one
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

    PH = ProjLFTNO(psi0, H)
    P = ShiftedTreeEnv(PH, 1.0)
    sysenv = StateEnvs(psi0, P)
"""
abstract type AbstractLFTNProjEnv end

#################################################################################

"""
    mutable struct LFTNProjCouplingModel{T} <: AbstractLFTNProjEnv
        tensors::_LinkTensors
        opcache::Union{Nothing, Tuple{Float64, LFTNO{T}}}
    end

    function LFTNProjCouplingModel(psi::AbstractLFTN, M::CouplingModel)

The environments of a loop-free network for a Hamiltonian given as a `CouplingModel`, which
`StateEnvs` builds for it. For each link, it holds the terms of the Hamiltonian
contracted on the side of the link away from the center. The environments are computed when
`product` needs them.

`opcache` keeps the operator that `applyH` builds from the terms for Global Subspace
Expansion, together with the cutoff of its compression. `applyH` with
`cache_operator = false` does not keep it. `T` is the storage type of the site indices of the
network and of this operator: `Int` without QNs.
"""
mutable struct LFTNProjCouplingModel{T} <: AbstractLFTNProjEnv
    tensors::_LinkTensors
    opcache::Union{Nothing, Tuple{Float64, LFTNO{T}}}
end

# `T` is the storage type of the site indices of the network (with or without QNs), which the
# operator network kept in `opcache` has too
LFTNProjCouplingModel(psi::AbstractLFTN{T}, M::CouplingModel) where T =
    LFTNProjCouplingModel{T}(_LinkTensors(psi, M), nothing)

#################################################################################

"""
    function Base.copy(env::LFTNProjCouplingModel)

Returns a shallow copy of the `LFTNProjCouplingModel`. The copy shares the kept operator.
"""
Base.copy(env::LFTNProjCouplingModel{T}) where T =
    LFTNProjCouplingModel{T}(Base.copy(env.tensors), env.opcache)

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

Returns the effective Hamiltonian at the orthogonality center of `psi` applied to `v`.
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
# user-defined environment is not checked, except the environment it wraps (a field `PH`)
function _check_env_structure(fname::String, P::AbstractLFTNProjEnv,
                              psi::AbstractLFTN)::Nothing
    if hasfield(typeof(P), :PH) && getfield(P, :PH) isa AbstractLFTNProjEnv
        _check_env_structure(fname, getfield(P, :PH), psi)
    end
    return nothing
end

# Whether a storage type of site indices (`Int` or `QNBlocks`) has QNs
_hasqns_storage(::Type{Int})::Bool = false
_hasqns_storage(::Type)::Bool = true

# An environment and a network with the same sites, of which only one has QNs, pass the checks
# of the site indices (`==` of `Index` ignores the QNs)
_check_same_qns(fname::String, envqns::Bool, psi::AbstractLFTN)::Nothing =
    _check_qns(fname, hasqns(psi), envqns, "the network and the environment")

#################################################################################

# The terms of a `CouplingModel` are kept on the links of the sites of the network that built
# the environment
function _check_env_structure(fname::String, P::LFTNProjCouplingModel{T},
                              psi::AbstractLFTN)::Nothing where T
    _check_same_qns(fname, _hasqns_storage(T), psi)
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
    mutable struct ProjLFTNO{T} <: AbstractLFTNProjEnv
        tensors::_LinkOp{LFTNO{T}}
    end

    function ProjLFTNO(psi::AbstractLFTN, H::AbstractLFTNO)

The environments of a loop-free network for a Hamiltonian given as an `LFTNO` or a `BTTNO`,
which `StateEnvs` builds for it. The network must have the structure and the sites of `H`.
For each link, it holds ``\\langle\\psi|H|\\psi\\rangle`` contracted on the side of the link
away from the center. The environments are computed when `product` needs them.

`T` is the storage type of the site indices of the network (`Int` without QNs). The operator
is kept as an `LFTNO` that shares its tensors, so the type of the environment depends only on
the network.
"""
mutable struct ProjLFTNO{T} <: AbstractLFTNProjEnv
    tensors::_LinkOp{LFTNO{T}}
end

ProjLFTNO(psi::AbstractLFTN, H::AbstractLFTNO) =
    ProjLFTNO(_LinkOp(psi, _as_lftno(_operator_for("ProjLFTNO", psi, H))))

#################################################################################

# A `BTTNO` as an `LFTNO` with the same fields, sharing the tensors
_as_lftno(H::LFTNO)::LFTNO = H
_as_lftno(H::BTTNO)::LFTNO = LFTNO(H.sites, H.graph, H.tensors, H.nodesites, H.root)

#################################################################################

"""
    function Base.copy(env::ProjLFTNO)

Returns a shallow copy of the `ProjLFTNO`.
"""
Base.copy(env::ProjLFTNO) = ProjLFTNO(Base.copy(env.tensors))

#################################################################################

function _check_env_structure(fname::String, P::ProjLFTNO, psi::AbstractLFTN)::Nothing
    _check_same_qns(fname, hasqns(P.tensors.H), psi)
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

Returns the effective Hamiltonian at the orthogonality center of `psi` applied to `v`.
"""
product(env::ProjLFTNO, psi::AbstractLFTN, v::ITensor) = product(env.tensors, psi, v)

#################################################################################

"""
    mutable struct LFTNProjPenalty{T <: AbstractLFTNProjEnv, S} <: AbstractLFTNProjEnv
        PH::T
        projs::Vector{_LinkProj{LFTN{S}}}
        weight::Float64
    end

    function LFTNProjPenalty(psi::AbstractLFTN, PH::AbstractLFTNProjEnv,
                             Ms::Vector{<:AbstractLFTN}; weight::Real)

The environment of an excited-state search: any environment `PH` of the Hamiltonian, plus
`weight` times the projector onto each penalty state of `Ms`. With QNs, the states `Ms` must
be in the symmetry sector of `psi`.

`T` is the type of the environment `PH`, and `S` the storage type of the site indices of the
network (`Int` without QNs). The penalty states are kept as shallow copies of type `LFTN`, so
the type of the environment does not depend on their types.

#### Named arguments and their default values:
 - `weight::Real` (required, `> 0`): Weight of the projectors onto the states `Ms`. It must
   be larger than the energy differences between the state sought and the states `Ms`.
"""
mutable struct LFTNProjPenalty{T <: AbstractLFTNProjEnv, S} <: AbstractLFTNProjEnv
    PH::T
    projs::Vector{_LinkProj{LFTN{S}}}
    weight::Float64
end

function LFTNProjPenalty(psi::AbstractLFTN{S}, PH::AbstractLFTNProjEnv,
                         Ms::Vector{<:AbstractLFTN}; weight::Real)::LFTNProjPenalty where S
    _check_weight("LFTNProjPenalty", weight)
    projs = _LinkProj{LFTN{S}}[_LinkProj(psi, x) for x in Ms]
    return LFTNProjPenalty(PH, projs, Float64(weight))
end

#################################################################################

function _check_env_structure(fname::String, P::LFTNProjPenalty{T, S},
                              psi::AbstractLFTN)::Nothing where {T, S}
    _check_same_qns(fname, _hasqns_storage(S), psi)
    _check_env_structure(fname, P.PH, psi)
    for proj in P.projs
        if !_same_structure(proj.M, psi)
            error("`$fname()`: The network does not have the structure of the penalty " *
                  "states !!")
        end
    end
    return nothing
end

#################################################################################

"""
    function Base.copy(env::LFTNProjPenalty)

Returns a shallow copy of the `LFTNProjPenalty`.
"""
Base.copy(env::LFTNProjPenalty{T, S}) where {T, S} =
    LFTNProjPenalty(Base.copy(env.PH), _LinkProj{LFTN{S}}[Base.copy(x) for x in env.projs],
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

Returns the effective Hamiltonian at the orthogonality center of `psi`, with the penalty
terms, applied to `v`.
"""
function product(env::LFTNProjPenalty, psi::AbstractLFTN, v::ITensor)::ITensor
    Pv = product(env.PH, psi, v)
    for proj in env.projs
        Pv += env.weight * product(proj, psi, v)
    end
    return Pv
end

#################################################################################
