
#################################################################################

"""
    abstract type AbstractProjEnv end

Parent type of the environments that can be used in `StateEnvs`, in addition to the
subtypes of `AbstractProjMPO` from ITensorMPS.

A new environment `P::MyEnv`, where `MyEnv <: AbstractProjEnv`, must define the following
methods:
 - `Base.length(P)`, `Base.copy(P)`.
 - `nsite(P)`, `set_nsite!(P, nsite::Int)`: for `nsite = 1` and `2`, and also `0` for
   single-site and dynamic TDVP, whose backward step acts on the bond between two sites.
 - `position!(P, psi::MPS, pos::Int)`: Computes the environments at `pos`.
 - `product(P, v::ITensor)`: Returns the effective Hamiltonian applied to `v`.
 - `invalidate_env!(P, first::Int, last::Int)`: Discards the environments that contain any of
   the sites `first:last`.
 - `ITensorMPS.noiseterm(P, phi::ITensor, ortho::String)`: Optional, only to use `noise`.
 - `applyH(P, phi::MPS; kwargs...)`: Optional, only for Global Subspace Expansion
   (`krylov_extend!`); returns ``H|\\phi\\rangle`` as an MPS.

#### Example:
    import ITensorMPS: nsite, set_nsite!, position!
    import ITensors: product
    import TenNetLib: invalidate_env!

    # an environment that adds a constant shift to another one
    struct ShiftedEnv{T} <: AbstractProjEnv
        PH::T
        shift::Float64
    end
    Base.length(P::ShiftedEnv) = length(P.PH)
    Base.copy(P::ShiftedEnv) = ShiftedEnv(copy(P.PH), P.shift)
    nsite(P::ShiftedEnv) = nsite(P.PH)
    set_nsite!(P::ShiftedEnv, n::Int) = (set_nsite!(P.PH, n); P)
    position!(P::ShiftedEnv, psi::MPS, pos::Int) = (position!(P.PH, psi, pos); P)
    invalidate_env!(P::ShiftedEnv, first::Int, last::Int) =
        (invalidate_env!(P.PH, first, last); P)
    product(P::ShiftedEnv, v::ITensor) = product(P.PH, v) + P.shift * v

    sysenv = StateEnvs(psi0, ShiftedEnv(ProjMPO(H), 1.0))
"""
abstract type AbstractProjEnv end

"""
    const ProjEnv = Union{AbstractProjMPO, AbstractProjEnv}

Any environment of an MPS: those of ITensorMPS (`ProjMPO`, ...) and those of TenNetLib.jl
(subtypes of `AbstractProjEnv`).
"""
const ProjEnv = Union{AbstractProjMPO, AbstractProjEnv}

(P::AbstractProjEnv)(v::ITensor) = product(P, v)

#################################################################################

"""
    function invalidate_env!(P, first::Int, last::Int)

Discards the environments in `P` that contain any of the sites `first:last`, such that
the next `position!` recomputes them.
"""
function invalidate_env!(P::AbstractProjMPO, first::Int, last::Int)
    P.lpos = min(P.lpos, first - 1)
    P.rpos = max(P.rpos, last + 1)
    return P
end

#################################################################################

# Virtual link indices of `M[n]`, irrespective of their tags
function _mps_links(M::MPS, n::Int)::Vector{Index}
    links = Index[]
    n > 1 && push!(links, commonind(M[n], M[n-1]))
    n < length(M) && push!(links, commonind(M[n], M[n+1]))
    return links
end

function _prime_links(M::MPS, n::Int)::ITensor
    links = _mps_links(M, n)
    return length(links) == 0 ? M[n] : prime(M[n], links)
end

#################################################################################
