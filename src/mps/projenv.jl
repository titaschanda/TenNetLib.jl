
#################################################################################

"""
    abstract type AbstractProjEnv end

Parent type of the environments that can be used in `StateEnvs`, in addition to the
subtypes of `AbstractProjMPO` from ITensorMPS.jl.

#### A new environment `P::MyEnv`, where `MyEnv <: AbstractProjEnv`, must define:
 - `Base.length(P)`, `Base.copy(P)`.
 - `nsite(P)`, `set_nsite!(P, nsite::Int)`.
 - `position!(P, psi::MPS, pos::Int)`: Compute the environments at `pos`.
 - `product(P, v::ITensor)`: `Matrix-Vector` product.
 - `invalidate_env!(P, first::Int, last::Int)`: Discard the environments that contain any of
   the sites `first:last`.
 - `ITensorMPS.noiseterm(P, phi::ITensor, ortho::String)`: Only to use `noise`.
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

Discard the environments in `P` that contain any of the sites `first:last`, such that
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
