
#################################################################################

"""
    mutable struct StateEnvs{T, S}
        psi::S
        PH::T
    end

A state together with its environments, which the sweeps update in place.
 - `psi::S`: The state: an `MPS` or an `AbstractLFTN`.
 - `PH::T`: The environments: a `ProjEnv` for an MPS, an `AbstractLFTNProjEnv` for a
   loop-free network.

The constructors store a shallow copy of `psi`, so the sweeps do not modify the state given
by the user. They also store a copy of the environment, without the environments it may hold
of another state, so one environment can be given to several `StateEnvs`.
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
    _check_env_qns(fname, P, psi)
    P = copy(P)
    invalidate_env!(P, 1, length(psi))
    return P
end

#################################################################################

# Whether a built-in environment has QNs; `nothing` for an environment of the user, which is
# not checked
_env_qns(P::ProjEnv)::Union{Bool, Nothing} = nothing
_env_qns(P::ProjMPO)::Bool = hasqns(P.H)
_env_qns(P::ProjCouplingModel)::Bool = hasqns(siteinds(P.M))
_env_qns(P::ProjPenalty)::Union{Bool, Nothing} = _env_qns(P.PH)

function _env_qns(P::ProjMPOSum2)::Bool
    qns = Bool[hasqns(PH.H) for PH in P.PHs]
    all(==(qns[begin]), qns) || error("`ProjMPOSum2()`: Only some of the MPOs have QNs !!")
    return qns[begin]
end

# The environment `P` must have QNs if and only if the MPS has
function _check_env_qns(fname::String, P::ProjEnv, psi::MPS)::Nothing
    qns = _env_qns(P)
    isnothing(qns) || _check_qns(fname, hasqns(psi), qns, "the MPS and the environment")
    return nothing
end

#################################################################################

"""
    function getpsi(sysenv::StateEnvs)

Returns a shallow copy of the state of `sysenv`, an `MPS` or a loop-free network. Measure
this copy rather than `sysenv.psi` if the sweeps will continue: the measurements move the
orthogonality center of the state they are given.

#### Example:
    swdata = dmrg!(sysenv, params, 2)

    psi = getpsi(sysenv)
    sz = measure(Float64, psi, "Sz")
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
    _check_qns(fname, hasqns(psi), hasqns(H), "the MPS and the `MPO`")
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
    _check_qns(fname, hasqns(psi), hasqns(siteinds(H)), "the MPS and the `CouplingModel`")
    return ProjCouplingModel(H)
end

_build_env(psi::MPS, P::ProjEnv, fname::String = "StateEnvs") = P

function _build_env(psi::MPS, H, Ms::Vector{MPS}, weight::Real,
                    fname::String = "StateEnvs")::ProjPenalty
    for M in Ms
        ITensorMPS.check_hascommoninds(siteinds, M, psi)
        _check_qns(fname, hasqns(psi), hasqns(M), "the MPS and a penalty state")
    end
    _check_weight(fname, weight)
    Ms = permute.(Ms, Ref((linkind, siteinds, linkind)))
    return ProjPenalty(_build_env(psi, H, fname), Ms; weight = weight)
end

#################################################################################

"""
    function StateEnvs(psi::MPS, H)
    function StateEnvs(psi::MPS, P::ProjEnv)
    function StateEnvs(psi::MPS, H, Ms::Vector{MPS}; weight::Real)

Returns the `StateEnvs` of an MPS: a copy of the state `psi` together with the environments
of the Hamiltonian `H`, which the sweeps of
[`dmrg!`](@ref dmrg!(::StateEnvs{<:ProjEnv}, ::DMRGParams, ::Int)) and of TDVP update in
place. With the penalty states `Ms`, `weight` times the projector onto each of them is added
to `H`, for an excited state.

#### Arguments:
 - `psi::MPS`: The state, of which a copy is stored.
 - `H`: The Hamiltonian: an `MPO`, a `Vector{MPO}` (their sum) or a `CouplingModel`.
 - `P::ProjEnv`: Any environment, in place of `H`. A copy is used, without the environments
   it may hold of another state.
 - `Ms::Vector{MPS}`: The penalty states, for an excited state.

#### Named arguments and their default values:
 - `weight::Real` (required with `Ms`, `> 0`): Weight of the penalty projectors.

#### Example:
    # H: an MPO, a Vector{MPO} or a CouplingModel
    sysenv = StateEnvs(psi0, H)

    params = DMRGParams(; maxdim = [32, 64], nsweeps = [5, 5], cutoff = 1e-12)
    swdata = dmrg!(sysenv, params, 2)

    psi = getpsi(sysenv)

    # with the ground state psi as a penalty state, for the first excited state
    sysenv1 = StateEnvs(psi0, H, [psi]; weight = 10.0)
"""
StateEnvs(psi::MPS, H::T) where T <: Union{MPO, Vector{MPO}, CouplingModel} =
    StateEnvs(psi, _build_env(psi, H))

StateEnvs(psi::MPS, H::T, Ms::Vector{MPS};
          weight::Real) where T <: Union{MPO, Vector{MPO}, CouplingModel, ProjEnv} =
              StateEnvs(psi, _build_env(psi, H, Ms, weight))

#################################################################################

"""
    function move_center!(sysenv::StateEnvs{<:ProjEnv}, pos::Int;
                          recalc_env::Bool = false)

Moves the orthogonality center of the MPS to `pos`, without truncation, and discards the
environments that are not valid anymore. They are computed again when needed. Use it in
place of `orthogonalize!(sysenv.psi, pos)`, which does not discard them. After any other
change of `sysenv.psi`, use `recalc_env = true` to discard all the environments.
"""
function move_center!(sysenv::StateEnvs{<:ProjEnv}, pos::Int; recalc_env::Bool = false)
    N = length(sysenv)
    if pos < 1 || pos > N
        error("`move_center!()`: Position $pos is outside of the system of size $N !!")
    end
    first = recalc_env ? 1 : min(ITensorMPS.leftlim(sysenv.psi) + 1, pos)
    last = recalc_env ? N : max(ITensorMPS.rightlim(sysenv.psi) - 1, pos)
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
                      weight::Real)

Replaces the Hamiltonian of `sysenv` by `H`, and its penalty states by `Ms` if given. The
state is kept, and all the environments are recalculated. `H` can be an `MPO`, a
`Vector{MPO}` (their sum), a `CouplingModel`, or any environment of type `ProjEnv`.

`H` must be of the same kind as the Hamiltonian that `sysenv` was created with, e.g., a
`CouplingModel` again for a `StateEnvs` created with a `CouplingModel`. `Ms` must be given
if and only if `sysenv` has penalty states.

#### Named arguments and their default values:
 - `weight::Real` (required with `Ms`, `> 0`): Weight of the penalty projectors.

#### Example:
    # hamiltonian(h): a function that returns the Hamiltonian for the parameter h
    H0 = hamiltonian(0.0)
    sysenv = StateEnvs(psi0, H0)

    # follow the ground state while the parameter changes
    for h = 0.1 : 0.1 : 1.0
        Hh = hamiltonian(h)
        updateH!(sysenv, Hh)
        dmrg!(sysenv, params, 2)
    end
"""
updateH!(sysenv::StateEnvs{<:ProjEnv}, H) =
    _replace_env!(sysenv, _build_env(sysenv.psi, H, "updateH!"))

updateH!(sysenv::StateEnvs{<:ProjEnv}, H, Ms::Vector{MPS}; weight::Real) =
    _replace_env!(sysenv, _build_env(sysenv.psi, H, Ms, weight, "updateH!"))

function _replace_env!(sysenv::StateEnvs{<:ProjEnv}, PH::ProjEnv)
    _check_env_qns("updateH!", PH, sysenv.psi)
    if typeof(PH) != typeof(sysenv.PH)
        error("`updateH!()`: `StateEnvs` was created with `$(typeof(sysenv.PH))`, not " *
              "with `$(typeof(PH))` !!")
    end
    sysenv.PH = _fresh_env("updateH!", PH, sysenv.psi)
    return sysenv
end

#################################################################################

"""
    function nsite(sysenv::StateEnvs{<:ProjEnv})

Returns the number of sites of the effective Hamiltonian: `1` for single-site updates, `2`
for two-site updates, and `0` in the backward steps of single-site and dynamic TDVP, which
act on the bond between two sites.
"""
nsite(sysenv::StateEnvs{<:ProjEnv}) = nsite(sysenv.PH)

#################################################################################

"""
    function set_nsite!(sysenv::StateEnvs{<:ProjEnv}, nsite::Int)

Sets the number of sites of the effective Hamiltonian: `1` for single-site updates, `2` for
two-site updates, and `0` for the backward steps of single-site and dynamic TDVP, which act
on the bond between two sites.
"""
function set_nsite!(sysenv::StateEnvs{<:ProjEnv}, nsite::Int)
    set_nsite!(sysenv.PH, nsite)
    return sysenv
end

#################################################################################

"""
    function position!(sysenv::StateEnvs{<:ProjEnv}, pos::Int)

Computes the environments to the left and to the right of position `pos`, so that `product`
applies the effective Hamiltonian at `pos`. It does not move the orthogonality center:
`move_center!` moves it.
"""
function position!(sysenv::StateEnvs{<:ProjEnv}, pos::Int)
    position!(sysenv.PH, sysenv.psi, pos)
    return sysenv
end

#################################################################################

"""
    function product(sysenv::StateEnvs{<:ProjEnv}, v::ITensor)

Returns the effective Hamiltonian applied to `v`, at the position set by `position!`.
`sysenv(v)` does the same.
"""
product(sysenv::StateEnvs{<:ProjEnv}, v::ITensor)::ITensor = sysenv.PH(v)

(sysenv::StateEnvs)(v::ITensor) = product(sysenv, v)

#################################################################################

"""
    function Base.copy(sysenv::StateEnvs)

Returns a copy of the `StateEnvs`, with a shallow copy of the state and a copy of the
environments.
"""
Base.copy(sysenv::StateEnvs) = StateEnvs(sysenv.psi, Base.copy(sysenv.PH), Val(:keep))

#################################################################################

"""
    function Base.length(sysenv::StateEnvs)

Returns the number of sites of the state.
"""
Base.length(sysenv::StateEnvs) = Base.length(sysenv.psi)

#################################################################################

