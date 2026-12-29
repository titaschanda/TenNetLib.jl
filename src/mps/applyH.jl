
#################################################################################

# Random MPS (bra) made of orthonormal tensors, whose links cover all the symmetry sectors.
# At most `sketchdim` states are kept in each sector.
function _random_bra(sites::Vector{<:Index}, sketchdim::Int)::Vector{ITensor}
    N = length(sites)
    bra = Vector{ITensor}(undef, N-1)
    link = nothing
    for ii = 1 : N-1
        C = isnothing(link) ? combiner(sites[ii]) : combiner(link, sites[ii])
        cind = combinedind(C)
        small = hasqns(cind) ?
            Index([q => min(d, sketchdim) for (q, d) in space(cind)], "Link";
                  dir = dir(cind)) :
            Index(min(dim(cind), sketchdim), "Link")
        Q, _ = qr(random_itensor(dag(cind), small), dag(cind))
        bra[ii] = C * Q
        link = uniqueind(Q, dag(cind))
    end
    return bra
end

#################################################################################

# Moves the environments `env` of the terms, and the overlap `ov`, through one site.
# The terms are between two different states: `bra` (already conjugated), and the ket `phi`.
function _move_env(env::IDTensors, ov::ITensor, terms::IDTensors,
                   phi::ITensor, bra::ITensor)::Tuple{IDTensors, ITensor}

    newenv = IDTensors()
    ovphi = ov * phi
    braprime = prime(bra, "Site")
    local_tensor = ITensor()
    idkeys = collect(union(keys(env), keys(terms)))

    using_threaded_loop() && (mutex = Threads.SpinLock())
    @threaded_loop for id in idkeys
        temp = haskey(env, id) ? env[id] * phi : ovphi
        temp = haskey(terms, id) ? (temp * terms[id]) * braprime : temp * bra
        if using_threaded_loop()
            lock(mutex) do
                order(temp) > 2 ? (newenv[id] = temp) : (local_tensor += temp)
            end
        else
            order(temp) > 2 ? (newenv[id] = temp) : (local_tensor += temp)
        end
    end

    order(local_tensor) != 0 && (newenv[gen_rand_id()] = local_tensor)
    return newenv, ovphi * bra
end

#################################################################################

# Site tensor of `H|phi>` between the left and right environments
function _site_tensor(lenv::IDTensors, lov::ITensor, terms::IDTensors, phi::ITensor,
                      renv::IDTensors, rov::ITensor)::ITensor

    sum_tensor = ITensor()
    idkeys = collect(union(keys(lenv), keys(terms), keys(renv)))

    using_threaded_loop() && (mutex = Threads.SpinLock())
    @threaded_loop for id in idkeys
        temp = (haskey(lenv, id) ? lenv[id] : lov) * phi
        haskey(terms, id) && (temp *= terms[id])
        temp *= haskey(renv, id) ? renv[id] : rov
        if using_threaded_loop()
            lock(mutex) do
                sum_tensor += noprime(temp)
            end
        else
            sum_tensor += noprime(temp)
        end
    end
    return sum_tensor
end

#################################################################################

"""
    function applyH(H::CouplingModel, phi::MPS; kwargs...)::MPS

Returns ``H|\\phi\\rangle`` as an MPS, computed from the terms of the `CouplingModel`
without building an MPO. The result is projected onto a basis found from the environments
between a random MPS and `phi` (randomize-then-orthogonalize), then truncated.

#### Named arguments and their default values:
 - `maxdim::Int = maxlinkdim(phi) + 2`: Maximum bond dimension of the resulting MPS.
 - `cutoff::Float64 = Float64_threshold()`: Cutoff of the final truncation.
 - `oversample::Int = 10`: Number of extra random states in each symmetry sector. Larger
   values give a more accurate result at a higher cost. With `oversample` close to `maxdim`,
   the result is as accurate as applying an MPO.
 - `sketch_cutoff::Float64 = Float64_threshold()`: Cutoff of the SVDs that build the basis
   from the random MPS, before the final truncation.
"""
function applyH(H::CouplingModel, phi::MPS; kwargs...)::MPS

    maxdim::Int = get(kwargs, :maxdim, maxlinkdim(phi) + 2)
    cutoff::Float64 = get(kwargs, :cutoff, Float64_threshold())
    oversample::Int = get(kwargs, :oversample, 10)
    sketch_cutoff::Float64 = get(kwargs, :sketch_cutoff, Float64_threshold())

    N = length(phi)
    if siteinds(phi) != siteinds(H)
        error("`applyH()`: The MPS and the `CouplingModel` have different sites !!")
    end
    _check_qns("applyH", hasqns(phi), hasqns(siteinds(H)), "the MPS and the `CouplingModel`")
    sketchdim = maxdim > typemax(Int) - oversample ? typemax(Int) : maxdim + oversample
    bra = _random_bra(siteinds(H), sketchdim)

    # lenvs[ii], lovs[ii]: everything on the left of site `ii`
    lenvs = Vector{IDTensors}(undef, N)
    lovs = Vector{ITensor}(undef, N)
    lenvs[1], lovs[1] = IDTensors(), ITensor(1.0)
    for ii = 1 : N-1
        lenvs[ii+1], lovs[ii+1] = _move_env(lenvs[ii], lovs[ii], H[ii], phi[ii], bra[ii])
    end

    Hphi = Vector{ITensor}(undef, N)
    renv, rov = IDTensors(), ITensor(1.0)
    for ii = reverse(2 : N)
        Y = _site_tensor(lenvs[ii], lovs[ii], H[ii], phi[ii], renv, rov)
        norm(Y) == 0.0 && return 0.0 * phi
        _, _, Hphi[ii] = svd(Y, uniqueinds(Y, siteinds(H)[ii],
                                           ii < N ? Hphi[ii+1] : ITensor(1.0));
                             maxdim = sketchdim, cutoff = sketch_cutoff,
                             righttags = "Link,l=$(ii-1)")
        renv, rov = _move_env(renv, rov, H[ii], phi[ii], dag(Hphi[ii]))
    end
    Hphi[1] = _site_tensor(IDTensors(), ITensor(1.0), H[1], phi[1], renv, rov)

    res = MPS(Hphi)
    ITensorMPS.setleftlim!(res, 0)
    ITensorMPS.setrightlim!(res, 2)
    truncate!(res; maxdim = maxdim, cutoff = cutoff)
    return res
end

#################################################################################

"""
    function applyH(P, phi::MPS; kwargs...)::MPS

Returns ``H|\\phi\\rangle`` as an MPS, where ``H`` is the Hamiltonian of the environment `P`.
For a `ProjPenalty`, ``H`` includes the penalty terms.

`P` can be a `ProjMPO`, a `ProjMPOSum2`, a `ProjCouplingModel`, a `ProjPenalty`, or a
user-defined environment that defines `applyH`. Only Global Subspace Expansion (GSE) needs
`applyH`, so it is optional for a user-defined environment. GSE calls a user-defined method
with `maxdim` and `cutoff` only.

#### Named arguments and their default values:
 - `maxdim::Int = maxlinkdim(phi) + 2`: Maximum bond dimension of the resulting MPS.
 - `cutoff::Float64 = Float64_threshold()`: Cutoff of the final truncation.
 - `oversample::Int = 10`, `sketch_cutoff::Float64 = Float64_threshold()`: Only for a
   `ProjCouplingModel` or a `ProjMPOSum2`, also inside a `ProjPenalty`. See
   [`applyH(H::CouplingModel, phi::MPS; kwargs...)`](@ref).
"""
function applyH(P::ProjMPO, phi::MPS; kwargs...)::MPS
    _check_env_qns("applyH", P, phi)
    maxdim::Int = get(kwargs, :maxdim, maxlinkdim(phi) + 2)
    cutoff::Float64 = get(kwargs, :cutoff, Float64_threshold())
    return apply(P.H, phi; maxdim = maxdim, cutoff = cutoff)
end

function applyH(P::ProjMPOSum2, phi::MPS; kwargs...)::MPS
    _check_env_qns("applyH", P, phi)
    return applyH(CouplingModel([PH.H for PH in P.PHs]...), phi; kwargs...)
end

applyH(P::ProjCouplingModel, phi::MPS; kwargs...)::MPS = applyH(P.M, phi; kwargs...)

function applyH(P::ProjPenalty, phi::MPS; kwargs...)::MPS
    _check_env_qns("applyH", P, phi)
    for p in P.pm
        _check_qns("applyH", hasqns(phi), hasqns(p.M), "the MPS and a penalty state")
    end
    maxdim::Int = get(kwargs, :maxdim, maxlinkdim(phi) + 2)
    cutoff::Float64 = get(kwargs, :cutoff, Float64_threshold())

    states = MPS[_applyH(P.PH, phi; kwargs...)]
    for p in P.pm
        overlap = inner(p.M, phi)
        abs(overlap) > Float64_threshold() && push!(states, P.weight * overlap * p.M)
    end
    return length(states) == 1 ? states[1] : +(states...; maxdim = maxdim, cutoff = cutoff)
end

# Passes `oversample` and `sketch_cutoff` only to the built-in environments. A user-defined
# `applyH` gets `maxdim` and `cutoff` only, so it can pass them on to, e.g., `apply`.
_applyH(P::ProjEnv, phi::MPS; kwargs...)::MPS =
    applyH(P, phi; maxdim = get(kwargs, :maxdim, maxlinkdim(phi) + 2),
           cutoff = get(kwargs, :cutoff, Float64_threshold()))

_applyH(P::Union{ProjMPO, ProjMPOSum2, ProjCouplingModel, ProjPenalty}, phi::MPS;
        kwargs...)::MPS = applyH(P, phi; kwargs...)

#################################################################################

_has_applyH(P::ProjEnv)::Bool = hasmethod(applyH, Tuple{typeof(P), MPS})

_has_applyH(P::ProjPenalty)::Bool = _has_applyH(P.PH)

#################################################################################
