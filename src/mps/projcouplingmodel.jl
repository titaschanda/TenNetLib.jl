
#################################################################################

"""
    mutable struct ProjCouplingModel{T}
        lpos::Int
        rpos::Int
        nsite::Int
        M::CouplingModel{T}
        LR::Vector{IDTensors}
        local_terms::Union{Vector{Vector{ITensor}}, Nothing}
    end

The environments of an MPS for a Hamiltonian given as a `CouplingModel`, which `StateEnvs`
builds for it. `T` is the storage type of the site indices of the `CouplingModel` (`Int`
without QNs). `local_terms` stores the terms at the current position, ready to be applied by
`product`.

The environments are correct only if the orthogonality center of the MPS is at the current
position, as it is in `StateEnvs` and the sweeps. So, unlike a `ProjMPO`, a
`ProjCouplingModel` used directly needs `orthogonalize!(psi, pos)` before
`position!(P, psi, pos)`.

The reason is that a left environment does not contract the sites before the first site of
a term for that term. Their part of its environment is taken as the identity, which is
exact only if the MPS is left-orthogonal there. In a right environment, the same holds for
the sites after the last site of a term, where the MPS must be right-orthogonal.
"""
mutable struct ProjCouplingModel{T} <: AbstractProjEnv
    lpos::Int
    rpos::Int
    nsite::Int
    M::CouplingModel{T}
    LR::Vector{IDTensors}
    local_terms::Union{Vector{Vector{ITensor}}, Nothing}
end

#################################################################################

"""
    function ProjCouplingModel(M::CouplingModel)

Returns the `ProjCouplingModel` of `M`, with no environments computed yet.
"""
ProjCouplingModel(M::CouplingModel) = ProjCouplingModel(0, length(M) + 1, 2, M,
                                                        Vector{IDTensors}(undef, length(M)),
                                                        nothing)

#################################################################################

"""
    function Base.copy(P::ProjCouplingModel)

Returns a shallow copy of the `ProjCouplingModel`.
"""
Base.copy(P::ProjCouplingModel) = ProjCouplingModel(P.lpos, P.rpos, P.nsite,
                                                    Base.copy(P.M), Base.copy(P.LR),
                                                    P.local_terms)

#################################################################################

"""
    function set_nsite!(P::ProjCouplingModel, nsite::Int)::ProjCouplingModel

Sets the number of sites of the effective Hamiltonian (`nsite`).
"""
function set_nsite!(P::ProjCouplingModel, nsite::Int)::ProjCouplingModel
    P.nsite = nsite
    P.local_terms = nothing
    return P
end

#################################################################################

"""
    function nsite(P::ProjCouplingModel)

Returns the number of sites of the effective Hamiltonian (`nsite`).
"""
nsite(P::ProjCouplingModel) = P.nsite

#################################################################################

"""
    function site_range(P::ProjCouplingModel)

Returns the range of the sites between the left and the right environments.
"""
site_range(P::ProjCouplingModel) = (P.lpos + 1):(P.rpos - 1)

#################################################################################

"""
    function Base.length(P::ProjCouplingModel)

Returns the number of sites.
"""
Base.length(P::ProjCouplingModel) = length(P.M)

#################################################################################

"""
    function lproj(P::ProjCouplingModel)::IDTensors

Returns the left environment, as an `IDTensors`.
"""
function lproj(P::ProjCouplingModel)::IDTensors
    (P.lpos <= 0) && return IDTensors()
    return P.LR[P.lpos]
end

#################################################################################

"""
    function rproj(P::ProjCouplingModel)::IDTensors

Returns the right environment, as an `IDTensors`.
"""
function rproj(P::ProjCouplingModel)::IDTensors
    (P.rpos >= length(P) + 1) && return IDTensors()
    return P.LR[P.rpos]
end

#################################################################################

"""
    function Base.eltype(P::ProjCouplingModel)

Returns the element type (e.g., `Float64` or `ComplexF64`) of the `ProjCouplingModel`.
"""
function Base.eltype(P::ProjCouplingModel)
    elt = _scalartype(lproj(P))
    for j in site_range(P)
        elt = promote_type(elt, _scalartype(P.M[j]))
    end
    return promote_type(elt, _scalartype(rproj(P)))
end

#################################################################################

function _makeL!(P::ProjCouplingModel, psi::MPS, k::Int)::Union{IDTensors, Nothing}
    P.local_terms = nothing
    ll = P.lpos
    if ll ≥ k
        P.lpos = k
        return nothing
    end

    ll = max(ll, 0)
    L = lproj(P)
    while ll < k

        P.LR[ll + 1] = IDTensors()
        idkeys = collect(union(keys(L), keys(P.M[ll+1])))

        local_tensor = ITensor()

        using_threaded_loop() && (mutex = Threads.SpinLock())
        @threaded_loop for id in idkeys

            if haskey(L, id) && haskey(P.M[ll+1], id)
                phi = psi[ll+1]
                phidag = dag(prime(phi))
                phidag *= L[id]
                phidag *= P.M[ll+1][id]
                phidag *= phi

            elseif haskey(L, id) || haskey(P.M[ll+1], id)
                phi = psi[ll+1]
                uncommon_tensor = haskey(L, id) ? L[id] : P.M[ll+1][id]
                ind1 = commonind(phi, uncommon_tensor)
                ind2 = commonind(phi, psi[ll+2])

                # Zero-site environment of single-site TDVP: `psi[ll+1]` already holds
                # the new left factor, and `psi[ll+2]` does not yet share its link index
                if isnothing(ind2)
                    ind2 = ll == 0 ? uniqueind(phi, uncommon_tensor, siteinds(P.M)) :
                        uniqueind(phi, psi[ll], siteinds(P.M))
                end
                phidag = dag(prime(phi, [ind1, ind2]))
                phidag *= uncommon_tensor;
                phidag *= phi;
            else
                error("`position!()`: The environment has neither the left nor the right " *
                      "term !!")
            end

            if using_threaded_loop()
                lock(mutex) do
                    if order(phidag) > 2
                        P.LR[ll+1][id] = phidag
                    else
                        local_tensor += phidag
                    end
                end
            else
                if order(phidag) > 2
                    P.LR[ll+1][id] = phidag
                else
                    local_tensor += phidag
                end
            end

        end

        if order(local_tensor) != 0
            newid = gen_rand_id()
            P.LR[ll + 1][newid] = local_tensor
        end
        L = P.LR[ll + 1]
        ll += 1
    end

    P.lpos = k
    return L
end

#################################################################################

"""
    function makeL!(P::ProjCouplingModel, psi::MPS, k::Int)::ProjCouplingModel

Computes the left environments of `psi` up to position `k`.
"""
function makeL!(P::ProjCouplingModel, psi::MPS, k::Int)::ProjCouplingModel
    _makeL!(P, psi, k)
    return P
end

#################################################################################

function _makeR!(P::ProjCouplingModel, psi::MPS, k::Int)::Union{IDTensors, Nothing}
    P.local_terms = nothing
    rl = P.rpos
    if rl ≤ k
        P.rpos = k
        return nothing
    end

    N = length(P)
    rl = min(rl, N + 1)
    R = rproj(P)
    while rl > k

        P.LR[rl - 1] = IDTensors()
        idkeys = collect(union(keys(R), keys(P.M[rl-1])))

        local_tensor = ITensor()

        using_threaded_loop() && (mutex = Threads.SpinLock())
        @threaded_loop for id in idkeys

            if haskey(R, id) && haskey(P.M[rl-1], id)
                phi = psi[rl-1]
                phidag = dag(prime(phi))
                phidag *= R[id]
                phidag *= P.M[rl-1][id]
                phidag *= phi

            elseif haskey(R, id) || haskey(P.M[rl-1], id)
                phi = psi[rl-1]
                uncommon_tensor = haskey(R, id) ? R[id] : P.M[rl-1][id]
                ind1 = commonind(phi, uncommon_tensor)
                ind2 = commonind(phi, psi[rl-2])

                # Zero-site environment of single-site TDVP: `psi[rl-1]` already holds
                # the new right factor, and `psi[rl-2]` does not yet share its link index
                if isnothing(ind2)
                    ind2 = rl == N+1 ? uniqueind(phi, uncommon_tensor, siteinds(P.M)) :
                        uniqueind(phi, psi[rl], siteinds(P.M))
                end
                phidag = dag(prime(phi, [ind1, ind2]))
                phidag *= uncommon_tensor;
                phidag *= phi;

            else
                error("`position!()`: The environment has neither the left nor the right " *
                      "term !!")
            end

            if using_threaded_loop()
                lock(mutex) do
                    if order(phidag) > 2
                        P.LR[rl-1][id] = phidag
                    else
                        local_tensor += phidag
                    end
                end
            else
                if order(phidag) > 2
                    P.LR[rl-1][id] = phidag
                else
                    local_tensor += phidag
                end
            end
        end


        if order(local_tensor) != 0
            newid = gen_rand_id()
            P.LR[rl-1][newid] = local_tensor
        end
        R = P.LR[rl-1]
        rl -= 1
    end
    P.rpos = k
    return R
end

#################################################################################

"""
    function makeR!(P::ProjCouplingModel, psi::MPS, k::Int)::ProjCouplingModel

Computes the right environments of `psi` down to position `k`.
"""
function makeR!(P::ProjCouplingModel, psi::MPS, k::Int)::ProjCouplingModel
    _makeR!(P, psi, k)
    return P
end

#################################################################################

"""
    function position!(P::ProjCouplingModel, psi::MPS, pos::Int)::ProjCouplingModel

Computes the left and right environments of `psi` at position `pos`.
"""
function position!(P::ProjCouplingModel, psi::MPS, pos::Int)::ProjCouplingModel
    makeL!(P, psi, pos - 1)
    makeR!(P, psi, pos + nsite(P))
    return P
end

#################################################################################

# Tensors of each term at the current position, ordered from left to right
function _term_tensors(P::ProjCouplingModel)::Dict{IDType, Vector{ITensor}}

    idtensor_map = IDTensors[lproj(P)]
    append!(idtensor_map, P.M[site_range(P)])
    push!(idtensor_map, rproj(P))

    idtens = Dict{IDType, Vector{ITensor}}()
    for it in idtensor_map
        for term in it
            if !haskey(idtens, term.first)
                idtens[term.first] = ITensor[term.second]
            else
                push!(idtens[term.first], term.second)
            end
        end
    end
    return idtens
end

#################################################################################

# Identity with the same indices as `T`, apart from the "OpLink" ones
function _identity_like(T::ITensor)::ITensor
    is = filter(x -> !hastags(x, "OpLink"), inds(T))
    return denseblocks(hasqns(is) ? delta(Float64, QN(), is) : delta(Float64, is))
end

#################################################################################

# Sum of the terms of one side, each made of tensors `ts` of the environment (`env`) and of
# the site (`site`). A missing part is replaced by the identity.
function _sum_side(terms::Vector{Vector{ITensor}}, env::IDTensors, site::IDTensors)::ITensor

    envid = length(env) == 0 ? nothing : _identity_like(first(values(env)))
    siteid = _identity_like(first(values(site)))

    sum_tensor = ITensor()
    for ts in terms
        T = ITensors.contract(ts...; sequence = ITensors.default_sequence())
        hasind(T, first(inds(siteid))) || (T *= siteid)
        !isnothing(envid) && !hasind(T, first(inds(envid))) && (T *= envid)
        sum_tensor += T
    end
    return sum_tensor
end

#################################################################################

# Terms at the current position, as lists of tensors to be applied to the wave-function.
# Terms that act only on the left side (the left environment and the first site), or only on
# the right side, are summed into one tensor for each side, when there are enough of them.
function _local_terms(P::ProjCouplingModel)::Vector{Vector{ITensor}}

    idtens = _term_tensors(P)
    range = site_range(P)
    (length(range) == 0 || length(range) > 2) && return collect(values(idtens))

    L = lproj(P)
    R = rproj(P)
    lsite = P.M[first(range)]
    rsite = P.M[last(range)]

    left = Vector{ITensor}[]
    right = Vector{ITensor}[]
    local_terms = Vector{ITensor}[]
    for (id, ts) in idtens
        if !haskey(R, id) && (length(range) == 1 || !haskey(rsite, id))
            push!(left, ts)
        elseif !haskey(L, id) && (length(range) == 1 || !haskey(lsite, id))
            push!(right, ts)
        else
            push!(local_terms, ts)
        end
    end

    sites = siteinds(P.M)
    for (side, env, site, n) in ((left, L, lsite, first(range)),
                                 (right, R, rsite, last(range)))
        if length(side) > dim(sites[n]) && length(site) > 0
            push!(local_terms, ITensor[_sum_side(side, env, site)])
        else
            append!(local_terms, side)
        end
    end
    return local_terms
end

#################################################################################

function _contract(P::ProjCouplingModel, v::ITensor)::ITensor

    isnothing(P.local_terms) && (P.local_terms = _local_terms(P))
    local_terms = P.local_terms

    sum_tensor = ITensor()

    using_threaded_loop() && (mutex = Threads.SpinLock())
    @threaded_loop for ts in local_terms

        Hv = ITensors.contract(v, ts...;
                               sequence = ITensors.default_sequence())

        if using_threaded_loop()
            lock(mutex) do
                sum_tensor += noprime(Hv)
            end
        else
            sum_tensor += noprime(Hv)
        end
    end


    return sum_tensor
end

#################################################################################

"""
    function product(P::ProjCouplingModel, v::ITensor)::ITensor

Returns the effective Hamiltonian at the current position applied to `v`. With
`using_threaded_loop(true)`, the terms are applied in parallel threads.
"""
function product(P::ProjCouplingModel, v::ITensor)::ITensor
    Pv = _contract(P, v)
    if order(Pv) != order(v)
        error(
            string(
                "The order of the ProjCouplingModel-ITensor product P*v ",
                "is not equal to the order of the ITensor v, ",
                "this is probably due to an index mismatch.\n",
                "Common reasons for this error: \n",
                "(1) You are trying to multiply the ProjCouplingModel with the ",
                "$(nsite(P))-site wave-function at the wrong position.\n",
                "(2) `orthogonalize!` was called, changing the MPS without updating ",
                "the environment.\n\n",
                "P*v inds: $(inds(Pv)) \n\n",
                "v inds: $(inds(v))",
            ),
        )
    end
    return Pv
end

#################################################################################

function invalidate_env!(P::ProjCouplingModel, first::Int, last::Int)
    P.lpos = min(P.lpos, first - 1)
    P.rpos = max(P.rpos, last + 1)
    return P
end

#################################################################################

# Link index of `phi` at its left or right end, found from the environments
function _outer_link(P::ProjCouplingModel, phi::ITensor, side::String)::Union{Index, Nothing}

    range = site_range(P)
    has_left = first(range) > 1
    has_right = last(range) < length(P)
    side == "left" && !has_left && return nothing
    side == "right" && !has_right && return nothing

    links = uniqueinds(phi, siteinds(P.M))
    length(links) == 1 && return links[1]

    for (env, envside) in ((lproj(P), "left"), (rproj(P), "right"))
        length(env) == 0 && continue
        link = commonind(phi, first(values(env)))
        return envside == side ? link : only(filter(x -> x != link, links))
    end

    # No environment on both sides: the link tag is the only information left
    number = side == "left" ? first(range) - 1 : last(range)
    link = filter(x -> hastags(x, "l=$number"), links)
    length(link) != 1 && error("`noiseterm()`: Could not find the $side link of the state !!")
    return only(link)
end

#################################################################################

function ITensorMPS.noiseterm(P::ProjCouplingModel, phi::ITensor, ortho::String)::ITensor
    if nsite(P) != 2
        error("`noiseterm()`: Only defined for `nsite = 2` !!")
    end
    if ortho != "left" && ortho != "right"
        error("`noiseterm()`: `ortho` must be \"left\" or \"right\", not \"$ortho\" !!")
    end

    site = ortho == "left" ? first(site_range(P)) : last(site_range(P))
    idtensor_map = IDTensors[ortho == "left" ? lproj(P) : rproj(P), P.M[site]]

    # These indices must be primed, also for the terms that do not act on them
    toprime = Index[siteinds(P.M)[site]]
    link = _outer_link(P, phi, ortho)
    !isnothing(link) && push!(toprime, link)
    primeids = ITensors.id.(toprime)
    phiids = ITensors.id.(inds(phi))

    idtens = Dict{IDType, Vector{ITensor}}()
    for it in idtensor_map
        for term in it
            if !haskey(idtens, term.first)
                idtens[term.first] = ITensor[term.second]
            else
                push!(idtens[term.first], term.second)
            end
        end
    end

    nt = ITensor()
    idkeys = collect(keys(idtens))

    using_threaded_loop() && (mutex = Threads.SpinLock())
    @threaded_loop for id in idkeys

        phitemp = ITensors.contract(phi, idtens[id]...;
                                    sequence = ITensors.default_sequence())

        oplinkinds = filter(x -> !(ITensors.id(x) in phiids), inds(phitemp))
        (length(oplinkinds) != 0) && setprime!(phitemp, 0, oplinkinds)
        pinds = filter(x -> ITensors.id(x) in primeids, inds(phitemp))
        (length(pinds) != 0) && setprime!(phitemp, 1, pinds)

        phitemp *= dag(noprime(phitemp))

        if using_threaded_loop()
            lock(mutex) do
                nt +=  phitemp
            end
        else
            nt +=  phitemp
        end
    end

    return nt
end

#################################################################################
