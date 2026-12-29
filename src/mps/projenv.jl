
#################################################################################

"""
    abstract type AbstractProjEnv end

The parent type of user-defined MPS environments, and of some built-in ones such as
`ProjCouplingModel`. `StateEnvs`, and so DMRG and TDVP, accept its subtypes as well as the
subtypes of `AbstractProjMPO` of ITensorMPS.

A new environment `P::MyEnv`, where `MyEnv <: AbstractProjEnv`, must define these methods:
 - `Base.length(P)`, `Base.copy(P)`.
 - `nsite(P)`, `set_nsite!(P, nsite::Int)`: The number of sites of the effective
   Hamiltonian: `1` and `2`, and also `0` for single-site and dynamic TDVP, whose backward
   step acts on the bond between two sites.
 - `position!(P, psi::MPS, pos::Int)`: Computes the environments at `pos`.
 - `product(P, v::ITensor)`: Returns the effective Hamiltonian applied to `v`.
 - `invalidate_env!(P, first::Int, last::Int)`: Discards the environments that contain any of
   the sites `first:last`.

Two more methods are optional:
 - `ITensorMPS.noiseterm(P, phi::ITensor, ortho::String)`: Needed only for `noise`.
 - `applyH(P, phi::MPS; kwargs...)`: Needed only for Global Subspace Expansion
   (`krylov_extend!`). Returns ``H|\\phi\\rangle`` as an MPS.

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

    # the environment of the MPO H, shifted by 1
    PH = ProjMPO(H)
    P = ShiftedEnv(PH, 1.0)
    sysenv = StateEnvs(psi0, P)
"""
abstract type AbstractProjEnv end

"""
    const ProjEnv = Union{AbstractProjMPO, AbstractProjEnv}

Any environment of an MPS: those of ITensorMPS (subtypes of `AbstractProjMPO`, such as
`ProjMPO`) and the others (subtypes of `AbstractProjEnv`), user-defined ones included.
"""
const ProjEnv = Union{AbstractProjMPO, AbstractProjEnv}

(P::AbstractProjEnv)(v::ITensor) = product(P, v)

#################################################################################

"""
    function invalidate_env!(P, first::Int, last::Int)

Discards the environments in `P` that contain any of the sites `first:last`, so that the
next `position!` recomputes them.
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
