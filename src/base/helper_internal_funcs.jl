
#################################################################################

"""
    function gen_rand_id()

Generates a random id.
"""
gen_rand_id() = rand(ITensors.index_id_rng(), IDType)

#################################################################################

# Objects with and without QNs cannot be mixed (only `measure` allows it). The checks of the
# site indices do not see this, since `==` of `Index` ignores the QNs. `what` names the two
# objects, e.g. "the MPS and the `MPO`".
function _check_qns(fname::String, qns1::Bool, qns2::Bool, what::String)::Nothing
    if qns1 != qns2
        error("`$fname()`: Only one of $what has QNs !!")
    end
    return nothing
end

#################################################################################

# A noise below `100 * Float64_threshold()` counts as no noise (in every update, sweep and
# driver)
_noiseless(noise::Real)::Bool = abs(noise) < 100 * Float64_threshold()

#################################################################################

# The lines that frame the printed output: `_rule` around each block of it (a sweep, a stage,
# an expansion), `_heavy_rule` around the output of the local updates of a sweep
# (`outputlevel = 2`)
const _rule = "-" ^ 83
const _heavy_rule = "#" ^ 83

# A small number of the printed output (a noise, a cutoff, an error), with two decimals and an
# exponent, e.g. `1.00E-04`
_sci(x::Real)::String = @sprintf("%.2E", x)

#################################################################################

"""
    function _divide_by_chunksize(vec::Vector{T}, size::Int) where T

Helper function to divide a vector by chunksize `size`. After the division,
remaining elements are put in another vector. Returns a `Vector2{T}`.
"""
function _divide_by_chunksize(vec::Vector{T}, size::Int)::Vector2{T} where T
    n = length(vec)
    numchunks, leftover = divrem(n, size)
    subvectors = Vector{T}[]
    for ii = 1 : numchunks
        push!(subvectors, vec[(ii-1)*size + 1 : ii * size])
    end

    leftover == 1 && push!(subvectors, T[vec[end]])
    leftover > 1 && push!(subvectors, vec[numchunks * size + 1 : end])
    return subvectors
end

#################################################################################

"""
    function _add_oplinks!(tensors::Vector{ITensor})

Adds virtual links to the operator strings.
"""
function _add_oplinks!(tensors::Vector{ITensor})::Nothing

    N = length(tensors)
    if hasqns(tensors[1])
        lflux = QN()
        for j = 1 : N - 1
            lflux += flux(tensors[j])
        end
        links = Vector{Index{QNBlocks}}(undef, N - 1)
        for j = N - 1 : -1 : 1
            links[j] = dag(Index(lflux => 1; tags = "OpLink"))
            lflux -= flux(tensors[j])
        end
    else
        links = Index{Int}[Index(1; tags = "OpLink") for n = 1 : N]
    end

    for b = 1 : N - 1
        tensors[b] *= onehot(links[b] => 1)
        tensors[b+1] *= onehot(dag(links[b]) => 1)
    end
    return nothing
end

#################################################################################

"""
    function _directsum(ψ⃗::Vector2{ITensor})

Internal function to perform directsum of vector of tensors (like summing MPS / MPO).
Neighboring tensors must have one shared index. Copied from ITensor.jl.
"""
function _directsum(ψ⃗::Vector2{ITensor})::Vector{ITensor}

    n = length(first(ψ⃗))
    @assert all(ψᵢ -> length(first(ψ⃗)) == length(ψᵢ), ψ⃗)

    # Output tensor
    ϕ = Vector{ITensor}(undef, n)

    # Direct sum first tensor
    j = 1
    l⃗j = map(ψᵢ -> commonind(ψᵢ[j], ψᵢ[j+1]), ψ⃗)
    ϕj, (lj,) = directsum((ψ⃗[i][j] => (l⃗j[i],) for i = 1 : length(ψ⃗))...;
                          tags = [tags(first(l⃗j))])
    ljm_prev = lj
    ϕ[j] = ϕj

    for j = 2 : n - 1
        l⃗jm = map(ψᵢ -> commonind(ψᵢ[j], ψᵢ[j-1]), ψ⃗)
        l⃗j = map(ψᵢ -> commonind(ψᵢ[j], ψᵢ[j+1]), ψ⃗)
        ϕj, (ljm, lj) = directsum((ψ⃗[i][j] => (l⃗jm[i], l⃗j[i]) for i = 1 : length(ψ⃗))...;
                                  tags = [tags(first(l⃗jm)), tags(first(l⃗j))])
        ϕj = replaceind(ϕj, ljm => dag(ljm_prev))
        ljm_prev = lj
        ϕ[j] = ϕj
    end

    j = n
    l⃗jm = map(ψᵢ -> commonind(ψᵢ[j], ψᵢ[j-1]), ψ⃗)
    ϕj, (ljm,) = directsum((ψ⃗[i][j] => (l⃗jm[i],) for i = 1 : length(ψ⃗))...;
                           tags = [tags(first(l⃗jm))])
    ϕj = replaceind(ϕj, ljm => dag(ljm_prev))
    ϕ[j] = ϕj
    return ϕ
end

#################################################################################

# Shrinks the QN blocks so that their total dimension is at most `maxdim`: in proportion to
# their dimensions, each kept block at least 1. With more blocks than `maxdim`, only `maxdim`
# blocks are kept, with one state each: the block with the QN `keep` (if given and present)
# and the largest others.
function _cap_blockdims(blocks::QNBlocks, maxdim::Int,
                        keep::Union{Nothing, QN} = nothing)::QNBlocks
    blockdims = Int[x.second for x in blocks]
    total = sum(blockdims; init = 0)
    total <= maxdim && return blocks
    if length(blocks) > maxdim
        order = sortperm(blockdims; rev = true)
        kref = isnothing(keep) ? nothing : findfirst(x -> x.first == keep, blocks)
        !isnothing(kref) && (order = [kref; filter(!=(kref), order)])
        return QNBlocks([blocks[ii].first => 1 for ii in sort(order[1 : maxdim])])
    end
    # In floating point, as `maxdim` times a dimension may not fit in an `Int`
    blockdims = max.(1, floor.(Int, Float64(maxdim) .* blockdims ./ total))
    while sum(blockdims) > maxdim
        kk = argmax(blockdims)
        blockdims[kk] -= 1
    end
    return QNBlocks([blocks[ii].first => blockdims[ii] for ii = 1 : length(blocks)])
end

#################################################################################

"""
    function combineinds(inds::Vector{Index};
                         maxdim::Union{Nothing, Int} = nothing,
                         maxqnblocks::Union{Nothing, Int} = nothing,
                         kwargs...)

Combines a vector of `Index` into one (like `combiner` of ITensors). `maxdim` is the maximum
dimension of the output `Index`; `maxqnblocks` is the maximum number of QN blocks kept in
it. The indices must be all dense (`Index{Int}`) or all with QNs.
"""
function combineinds(inds::Vector{Index{Int}};
                     maxdim::Union{Nothing, Int} = nothing,
                     maxqnblocks::Union{Nothing, Int} = nothing,
                     kwargs...)::Index{Int}
    proddim = prod(x -> dim(x), inds)
    !isnothing(maxdim) && proddim > maxdim && (proddim = maxdim)
    return Index(proddim; kwargs...)
end

function combineinds(inds::Vector{Index{QNBlocks}};
                     maxdim::Union{Nothing, Int} = nothing,
                     maxqnblocks::Union{Nothing, Int} = nothing,
                     kwargs...)::Index{QNBlocks}

    combind = combinedind(combiner(inds; kwargs...))

    if isnothing(maxdim) && isnothing(maxqnblocks)
        return combind
    else
        combblocks = copy(space(combind))

        if !isnothing(maxqnblocks)
            sort!(combblocks, lt = (x, y) -> x.second > y.second)
            maxqnblocks < length(combblocks) && (combblocks = combblocks[1:maxqnblocks])
        end

        !isnothing(maxdim) && (combblocks = _cap_blockdims(combblocks, maxdim))
        return Index(combblocks; dir = dir(combind), kwargs...)
    end
end

#################################################################################

"""
    function indexintersection(inds1::Vector{Index}, inds2::Vector{Index};
                               maxdim::Union{Nothing, Int} = nothing,
                               maxqnblocks::Union{Nothing, Int} = nothing,
                               kwargs...)

Performs set intersection of two vectors of `Index`: the QN blocks that the combined indices
of `inds1` and `inds2` have in common, each with the smaller of its two dimensions. `maxdim`
is the maximum dimension of the output `Index`; `maxqnblocks` is the maximum number of QN
blocks kept in it. The indices must be all dense (`Index{Int}`) or all
with QNs.
"""
function indexintersection(inds1::Vector{Index{Int}}, inds2::Vector{Index{Int}};
                           maxdim::Union{Nothing, Int} = nothing,
                           maxqnblocks::Union{Nothing, Int} = nothing,
                           kwargs...)::Index{Int}
    proddim = min(prod(x -> dim(x), inds1), prod(x -> dim(x), inds2))
    !isnothing(maxdim) && proddim > maxdim && (proddim = maxdim)
    return Index(proddim; kwargs...)
end

function indexintersection(inds1::Vector{Index{QNBlocks}},
                           inds2::Vector{Index{QNBlocks}};
                           maxdim::Union{Nothing, Int} = nothing,
                           maxqnblocks::Union{Nothing, Int} = nothing,
                           kwargs...)::Index{QNBlocks}

    combind1 = combinedind(combiner(inds1))
    combind2 = combinedind(combiner(inds2))

    combblocks1 = space(combind1)
    combblocks2 = space(combind2)

    sameQN(qn1::QN, qn2::QN) = dir(combind1) == dir(combind2) ?
        qn1 == qn2 : qn1 + qn2 == QN()

    newblocks = QNBlocks()
    for block in combblocks1
        loc = findall(x -> sameQN(block.first, x.first), combblocks2)
        if length(loc) > 1
            error("`indexintersection()`: Multiple QN blocks with same QN !!")
        elseif length(loc) == 1
            blockdim = min(block.second, combblocks2[loc[1]].second)
            !isnothing(maxdim) && (blockdim = min(blockdim, maxdim))
            push!(newblocks, block.first => blockdim)
        end
    end
    if length(newblocks) == 0
        error("`indexintersection()`: No common QN blocks present !!")
    end

    if !isnothing(maxqnblocks)
        sort!(newblocks, lt = (x, y) -> x.second > y.second)
        maxqnblocks < length(newblocks) && (newblocks = newblocks[1:maxqnblocks])
    end

    !isnothing(maxdim) && (newblocks = _cap_blockdims(newblocks, maxdim))
    return Index(newblocks; dir = dir(combind1), kwargs...)
end

#################################################################################

# Cutoff of Global Subspace Expansion at a bond with `numstates` candidate states: at least
# the rounding errors of the projection out of the present basis, so that `cutoff = 0` does
# not add directions made of rounding errors, which may lie in the present basis
_gse_cutoff(extension_cutoff::Float64, numstates::Int)::Float64 =
    max(extension_cutoff, numstates * Float64_threshold())

#################################################################################

# The end of the group of (nearly) degenerate weights that contains the `n`-th largest of
# `eigs` (sorted, largest first), with the criterion of the truncation of NDTensors (relative
# difference below 1e-3)
function _degenerate_group_end(eigs::Vector{Float64}, n::Int)::Int
    n = min(n, length(eigs))
    while n >= 1 && n < length(eigs) && abs(eigs[n] - eigs[n + 1]) < 1e-3 * eigs[n]
        n += 1
    end
    return n
end

#################################################################################

#################################################################################

# A vector of indices of abstract element type (e.g. `Vector{Index}`) as `Vector{Index{Int}}`
# or `Vector{Index{QNBlocks}}`; the indices must all have QNs or all not
function _concrete_inds(fname::String, inds::Vector{Index})::Vector{<:Index}
    qns = Bool[hasqns(x) for x in inds]
    if all(qns)
        return Vector{Index{QNBlocks}}(inds)
    elseif any(qns)
        error("`$fname()`: Only some of the indices have QNs !!")
    end
    return Vector{Index{Int}}(inds)
end

combineinds(inds::Vector{Index}; kwargs...)::Index =
    combineinds(_concrete_inds("combineinds", inds); kwargs...)

indexintersection(inds1::Vector{Index}, inds2::Vector{Index}; kwargs...)::Index =
    indexintersection(_concrete_inds("indexintersection", inds1),
                      _concrete_inds("indexintersection", inds2); kwargs...)

indexintersection(inds1::Vector{Index}, inds2::Vector{<:Index}; kwargs...)::Index =
    indexintersection(_concrete_inds("indexintersection", inds1), inds2; kwargs...)

indexintersection(inds1::Vector{<:Index}, inds2::Vector{Index}; kwargs...)::Index =
    indexintersection(inds1, _concrete_inds("indexintersection", inds2); kwargs...)
