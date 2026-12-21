
#################################################################################

"""
    mutable struct StateEnvs{T, S}
        psi::S
        PH::T
    end

Holds the state `psi` and its environments `PH`. The state is an `MPS`, with an environment
of type `ProjEnv`, or an `AbstractLFTN`, with an environment of type `AbstractLFTNProjEnv`. The
constructors store a (shallow) copy of `psi`, so the sweeps do not modify the state given by
the user. They also store a copy of the environment, without the environments it may hold of
another state, so an environment given by the user can be used in several `StateEnvs`.
"""
mutable struct StateEnvs{T, S}
    psi::S
    PH::T
    StateEnvs(psi::S, PH::T) where {T, S} =
        new{T, S}(copy(psi), _fresh_env("StateEnvs", PH, psi))
    # For `copy`: `PH` holds the environments of `psi`
    StateEnvs(psi::S, PH::T, ::Val{:keep}) where {T, S} = new{T, S}(copy(psi), PH)
end

#################################################################################

# A copy of the environment `P`, without the environments that it may hold of another state
function _fresh_env(fname::String, P::ProjEnv, psi::MPS)::ProjEnv
    if length(P) != length(psi)
        error("`$fname()`: The environment and the MPS have different numbers of sites !!")
    end
    P = copy(P)
    invalidate_env!(P, 1, length(psi))
    return P
end

#################################################################################

"""
    function getpsi(sysenv::StateEnvs)

Returns a shallow copy of the state `psi`.
"""
getpsi(sysenv::StateEnvs) = Base.copy(sysenv.psi)

#################################################################################

"""
    function getenv(sysenv::StateEnvs)

Returns a shallow copy of the environment `PH`.
"""
getenv(sysenv::StateEnvs) = Base.copy(sysenv.PH)

#################################################################################

function _build_env(psi::MPS, H::MPO, fname::String = "StateEnvs")::ProjMPO
    ITensorMPS.check_hascommoninds(siteinds, H, psi)
    ITensorMPS.check_hascommoninds(siteinds, H, psi')
    return ProjMPO(permute(H, (linkind, siteinds, linkind)))
end

_build_env(psi::MPS, Hs::Vector{MPO}, fname::String = "StateEnvs")::ProjMPOSum2 =
    ProjMPOSum2(ProjMPO[_build_env(psi, H, fname) for H in Hs])

function _build_env(psi::MPS, H::CouplingModel,
                    fname::String = "StateEnvs")::ProjCouplingModel
    if siteinds(psi) != siteinds(H)
        error("`$fname()`: The MPS and the `CouplingModel` have different site indices !!")
    end
    return ProjCouplingModel(H)
end

_build_env(psi::MPS, P::ProjEnv, fname::String = "StateEnvs") = P

function _build_env(psi::MPS, H, Ms::Vector{MPS}, weight::Float64,
                    fname::String = "StateEnvs")::ProjPenalty
    for M in Ms
        ITensorMPS.check_hascommoninds(siteinds, M, psi)
    end
    if weight <= 0.0
        error(string("`$fname()`: `weight` parameter should be > 0.0",
                     " (value passed was `weight=$weight`) !!"))
    end
    Ms = permute.(Ms, Ref((linkind, siteinds, linkind)))
    return ProjPenalty(_build_env(psi, H, fname), Ms; weight=weight)
end

#################################################################################

"""
    function StateEnvs(psi::MPS, H)
    function StateEnvs(psi::MPS, H, Ms::Vector{MPS}; weight::Float64)

Constructor of the `StateEnvs`. `H` can be `MPO`, `Vector{MPO}`, `CouplingModel`, or any
environment. `Ms` are the penalty states used for excited states.

#### Named arguments:
 - `weight::Float64` (required with `Ms`, `> 0`): Weight of the penalty projectors.

#### Example:
    sysenv = StateEnvs(psi0, H)        # H: an MPO, a Vector{MPO} or a CouplingModel
    sysenv = StateEnvs(psi0, H, [psi_gs]; weight = 10.0)   # with a penalty state
"""
StateEnvs(psi::MPS, H::T) where T <: Union{MPO, Vector{MPO}, CouplingModel} =
    StateEnvs(psi, _build_env(psi, H))

StateEnvs(psi::MPS, H::T, Ms::Vector{MPS};
          weight::Float64) where T <: Union{MPO, Vector{MPO}, CouplingModel, ProjEnv} =
              StateEnvs(psi, _build_env(psi, H, Ms, weight))

#################################################################################

"""
    function move_center!(sysenv::StateEnvs{<:ProjEnv}, pos::Int;
                          recalcEnv::Bool = false)

Move the orthogonality center of the state to `pos`, and discard the environments that are
not valid anymore. If the state was modified in any other way, use `recalcEnv = true` to
discard all the environments.
"""
function move_center!(sysenv::StateEnvs{<:ProjEnv}, pos::Int; recalcEnv::Bool = false)
    N = length(sysenv)
    if pos < 1 || pos > N
        error("`move_center!()`: Position $pos is outside of the system of size $N !!")
    end
    first = recalcEnv ? 1 : min(ITensorMPS.leftlim(sysenv.psi) + 1, pos)
    last = recalcEnv ? N : max(ITensorMPS.rightlim(sysenv.psi) - 1, pos)
    orthogonalize!(sysenv.psi, pos)
    invalidate_env!(sysenv.PH, first, last)
    return sysenv
end

_has_center(sysenv::StateEnvs{<:ProjEnv}, pos::Int)::Bool =
    ITensorMPS.leftlim(sysenv.psi) == pos - 1 && ITensorMPS.rightlim(sysenv.psi) == pos + 1

#################################################################################

"""
    function updateH!(sysenv::StateEnvs{<:ProjEnv}, H)
    function updateH!(sysenv::StateEnvs{<:ProjEnv}, H, Ms::Vector{MPS};
                      weight::Float64)

Updates the Hamiltonian `H` in `sysenv::StateEnvs`, and the penalty states `Ms` if given.
All the environments are recalculated. With `Ms`, the named argument `weight::Float64`
(`> 0`) is required: the weight of the penalty projectors.

#### Example:
    sysenv = StateEnvs(psi0, H(0.0))
    for h in 0.1 : 0.1 : 1.0    # follow the ground state while a parameter changes
        updateH!(sysenv, H(h))
        dmrg!(sysenv, params, 2)
    end
"""
updateH!(sysenv::StateEnvs{<:ProjEnv}, H) =
    _replace_env!(sysenv, _build_env(sysenv.psi, H, "updateH!"))

updateH!(sysenv::StateEnvs{<:ProjEnv}, H, Ms::Vector{MPS}; weight::Float64) =
    _replace_env!(sysenv, _build_env(sysenv.psi, H, Ms, weight, "updateH!"))

function _replace_env!(sysenv::StateEnvs{<:ProjEnv}, PH::ProjEnv)
    if typeof(PH) != typeof(sysenv.PH)
        error("`updateH!()`: `StateEnvs` was created with `$(typeof(sysenv.PH))`, not with `$(typeof(PH))` !!")
    end
    sysenv.PH = _fresh_env("updateH!", PH, sysenv.psi)
    return sysenv
end

#################################################################################

"""
    function nsite(sysenv::StateEnvs{<:ProjEnv})

Returns the `nsite` of the environment: `1` for a single-site environment and `2` for a
two-site environment.
"""
nsite(sysenv::StateEnvs{<:ProjEnv}) = nsite(sysenv.PH)

#################################################################################

"""
    function set_nsite!(sysenv::StateEnvs{<:ProjEnv}, nsite::Int)

Sets the `nsite` of the environment: `1` for a single-site environment and `2` for a
two-site environment.
"""
function set_nsite!(sysenv::StateEnvs{<:ProjEnv}, nsite::Int)
    set_nsite!(sysenv.PH, nsite)
    return sysenv
end

#################################################################################

"""
    function position!(sysenv::StateEnvs{<:ProjEnv}, pos::Int)

Computes the left and right environments at position `pos`. Does not move the
orthogonality center; use `move_center!` for that.
"""
function position!(sysenv::StateEnvs{<:ProjEnv}, pos::Int)
    position!(sysenv.PH, sysenv.psi, pos)
    return sysenv
end

#################################################################################

"""
    function product(sysenv::StateEnvs{<:ProjEnv}, v::ITensor)

Returns the matrix-vector product between the environment and input ITensor `v`.
"""
product(sysenv::StateEnvs{<:ProjEnv}, v::ITensor)::ITensor = sysenv.PH(v)

(sysenv::StateEnvs)(v::ITensor) = product(sysenv, v)

#################################################################################

"""
    function Base.copy(sysenv::StateEnvs)

Shallow copy of `StateEnvs`.
"""
Base.copy(sysenv::StateEnvs) = StateEnvs(sysenv.psi, Base.copy(sysenv.PH), Val(:keep))

#################################################################################

"""
    function Base.length(sysenv::StateEnvs)

Returns the length of the underlying MPS/Environment.
"""
Base.length(sysenv::StateEnvs) = Base.length(sysenv.psi)

#################################################################################

