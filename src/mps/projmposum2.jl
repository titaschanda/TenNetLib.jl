
#################################################################################

"""
    mutable struct ProjMPOSum2
        PHs::Vector{ProjMPO}
    end

The environment of a sum of MPOs, which `StateEnvs` builds for a `Vector{MPO}`.
 - `PHs::Vector{ProjMPO}`: The environment of each MPO.
"""
mutable struct ProjMPOSum2 <: AbstractProjEnv
    PHs::Vector{ProjMPO}
end

#################################################################################

"""
    function ProjMPOSum2(Hs::Vector{MPO})

Returns the `ProjMPOSum2` of the sum of the MPOs `Hs`. Either all of them or none must have
QNs.
"""
function ProjMPOSum2(Hs::Vector{MPO})
    if !all(H -> hasqns(H) == hasqns(first(Hs)), Hs)
        error("`ProjMPOSum2()`: Only some of the MPOs have QNs !!")
    end
    return ProjMPOSum2(ProjMPO[ProjMPO(ph) for ph in Hs])
end

#################################################################################

"""
    function Base.length(P::ProjMPOSum2)

Returns the number of sites.
"""
Base.length(P::ProjMPOSum2) = Base.length(P.PHs[begin])

#################################################################################

"""
    function Base.copy(P::ProjMPOSum2)

Returns a shallow copy of the `ProjMPOSum2`.
"""
Base.copy(P::ProjMPOSum2) = ProjMPOSum2(Base.copy.(P.PHs))

#################################################################################

"""
    function nsite(P::ProjMPOSum2)

Returns the number of sites of the effective Hamiltonian (`nsite`).
"""
nsite(P::ProjMPOSum2) = nsite(P.PHs[begin])

#################################################################################

"""
    function set_nsite!(P::ProjMPOSum2, nsite::Int)::ProjMPOSum2

Sets the number of sites of the effective Hamiltonian (`nsite`) in the environment of
every MPO.
"""
function set_nsite!(Ps::ProjMPOSum2, nsite::Int)::ProjMPOSum2
    for P in Ps.PHs
        set_nsite!(P, nsite)
    end
    return Ps
end

#################################################################################

"""
    function Base.eltype(Ps::ProjMPOSum2)

Returns the element type (e.g., `Float64` or `ComplexF64`) of the `ProjMPOSum2`.
"""
function Base.eltype(Ps::ProjMPOSum2)
    elts = eltype.(Ps.PHs)
    return promote_type(elts...)
end

#################################################################################

"""
    function product(P::ProjMPOSum2, v::ITensor)::ITensor

Returns the sum of the effective Hamiltonians of the MPOs, at the current position, applied
to `v`. With `using_threaded_loop(true)`, the MPOs are applied in parallel threads.
"""
function product(P::ProjMPOSum2, v::ITensor)::ITensor

    Pv = ITensor()
    using_threaded_loop() && (mutex = Threads.SpinLock())
    @threaded_loop for p in P.PHs
        temp_pv = p(v)
        if using_threaded_loop()
            lock(mutex) do
                Pv += temp_pv
            end
        else
            Pv += temp_pv
        end
    end
    return Pv
end

#################################################################################

function invalidate_env!(P::ProjMPOSum2, first::Int, last::Int)
    for p in P.PHs
        invalidate_env!(p, first, last)
    end
    return P
end

#################################################################################

"""
    function position!(P::ProjMPOSum2, psi::MPS, pos::Int)::ProjMPOSum2

Computes the left and right environments of `psi` at position `pos`, for every MPO.
"""
function position!(P::ProjMPOSum2, psi::MPS, pos::Int)::ProjMPOSum2
    @threaded_loop for p in P.PHs
        position!(p, psi, pos)
    end
    return P
end

#################################################################################

function ITensorMPS.noiseterm(P::ProjMPOSum2, phi::ITensor, ortho::String)
    nt = ITensor()
    using_threaded_loop() && (mutex = Threads.SpinLock())
    @threaded_loop for p in P.PHs
        temp_nt = noiseterm(p, phi, ortho)

        if using_threaded_loop()
            lock(mutex) do
                nt += temp_nt
            end
        else
            nt += temp_nt
        end
    end
    return nt
end

#################################################################################
