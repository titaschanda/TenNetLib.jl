#################################################################################
#
# MERGE NOTES (for the merging agent; delete this block when merging)
#
# Target: a new file src/lftn/applyH.jl, included in src/TenNetLib.jl after "lftn/apply.jl"
# and after the file of devel/lftn_add.jl (it uses `+` and `*` of networks).
#
# The methods mirror those of src/mps/applyH.jl:
#     MPS                                    LFTN
#     applyH(H::CouplingModel, phi::MPS)     applyH(H::CouplingModel, phi::AbstractLFTN)
#     applyH(P::ProjMPO, phi::MPS)           applyH(P::ProjLFTNO, phi::AbstractLFTN)
#     applyH(P::ProjCouplingModel, phi)      applyH(P::LFTNProjCouplingModel, phi)
#     applyH(P::ProjPenalty, phi)            applyH(P::LFTNProjPenalty, phi)
#     _applyH, _has_applyH                   the same, for AbstractLFTNProjEnv
# (`ProjMPOSum2` has no LFTN counterpart.)
#
# Difference from the MPS method for `CouplingModel`: the MPS method uses a random sketch
# with `oversample` states per QN sector. On a tree node with k links, the sketch tensors
# have the size of the sketch dimension to the power k+1, which is far too large with many
# sectors. Here the terms are turned into an (uncompressed) LFTNO, with the same channels as
# `LFTNO` (identity, complete term, parts of terms crossing the link), and applied with
# `apply` (zip-up). `oversample` is accepted and not used.
# Assumption: every tensor of a term of the `CouplingModel` has zero flux (as the tensors
# made by SVDs of MPO tensors do).
#
# Exports: nothing new (`applyH` is already exported by the MPS part).
# Docs: add to an `@docs` block of docs/src/lftn/ (e.g. apply.md):
#     applyH(H::CouplingModel, phi::AbstractLFTN; kwargs...)
#     applyH(P::ProjLFTNO, phi::AbstractLFTN; kwargs...)
#
#################################################################################

"""
    function applyH(H::CouplingModel, phi::AbstractLFTN; kwargs...)

Returns ``H|\\phi\\rangle`` as a network of the type of `phi`, directly from the terms of the
`CouplingModel`. The terms are joined into an operator network with the structure of `phi`
(not compressed), with the channels of an `LFTNO` on each link, which is applied by `apply`
(zip-up). A network with QNs needs a `CouplingModel` with QNs; for a dense network, the QNs of
the `CouplingModel` are removed.

#### Named arguments and their default values:
 - `maxdim::Int = maxlinkdim(phi) + 2`: Maximum bond dimension of the resulting network.
 - `cutoff::Float64 = Float64_threshold()`: Cutoff of the final truncation.
 - `oversample::Int = 10`: Not used; accepted for compatibility with the MPS method.
"""
function applyH(H::CouplingModel, phi::AbstractLFTN; kwargs...)::AbstractLFTN

    maxdim::Int = get(kwargs, :maxdim, maxlinkdim(phi) + 2)
    cutoff::Float64 = get(kwargs, :cutoff, Float64_threshold())

    if siteinds(phi) != siteinds(H)
        error("`applyH()`: The network and the `CouplingModel` have different sites !!")
    end

    terms = Vector{IDTensors}(undef, length(H))
    for n = 1 : length(H)
        if hasqns(phi) && any(x -> !hasqns(x), values(H[n]))
            error(string("`applyH()`: The network conserves QNs, but some terms ",
                         "of the `CouplingModel` at site $n do not !!"))
        end
        terms[n] = !hasqns(phi) && any(hasqns, values(H[n])) ?
            IDTensors(x.first => removeqns(x.second) for x in H[n]) : H[n]
    end

    Hlftn = _lftno_from_terms(phi, terms)
    return apply(Hlftn, phi; maxdim = maxdim, cutoff = cutoff)
end

#################################################################################

"""
    function applyH(P, phi::AbstractLFTN; kwargs...)

Returns ``H|\\phi\\rangle`` as a network of the type of `phi`, where `P` is an environment:
`ProjLFTNO`, `LFTNProjCouplingModel`, `LFTNProjPenalty`, or a user-defined one that defines
`applyH`. Needed only for Global Subspace Expansion, so it is optional for user-defined
environments. GSE calls a user-defined method with `maxdim` and `cutoff` only.

#### Named arguments and their default values:
 - `maxdim::Int = maxlinkdim(phi) + 2`: Maximum bond dimension of the resulting network.
 - `cutoff::Float64 = Float64_threshold()`: Cutoff of the final truncation.
 - `oversample::Int = 10`: Not used; see
   [`applyH(H::CouplingModel, phi::AbstractLFTN; kwargs...)`](@ref).
"""
function applyH(P::ProjLFTNO, phi::AbstractLFTN; kwargs...)::AbstractLFTN
    maxdim::Int = get(kwargs, :maxdim, maxlinkdim(phi) + 2)
    cutoff::Float64 = get(kwargs, :cutoff, Float64_threshold())
    return apply(P.tensors.H, phi; maxdim = maxdim, cutoff = cutoff)
end

# The terms of each site are kept on the links of the sites, which are never invalidated.
# They already have the QNs of the network.
function applyH(P::LFTNProjCouplingModel, phi::AbstractLFTN; kwargs...)::AbstractLFTN
    maxdim::Int = get(kwargs, :maxdim, maxlinkdim(phi) + 2)
    cutoff::Float64 = get(kwargs, :cutoff, Float64_threshold())

    terms = IDTensors[get(P.tensors.tensors, LFTNLink((0, n), sitenode(phi, n)), IDTensors())
                      for n = 1 : numsites(phi)]
    Hlftn = _lftno_from_terms(phi, terms)
    return apply(Hlftn, phi; maxdim = maxdim, cutoff = cutoff)
end

function applyH(P::LFTNProjPenalty, phi::AbstractLFTN; kwargs...)::AbstractLFTN
    maxdim::Int = get(kwargs, :maxdim, maxlinkdim(phi) + 2)
    cutoff::Float64 = get(kwargs, :cutoff, Float64_threshold())

    states = AbstractLFTN[_applyH(P.PH, phi; kwargs...)]
    for proj in P.projs
        overlap = inner(proj.M, phi)
        abs(overlap) > Float64_threshold() && push!(states, (P.weight * overlap) * proj.M)
    end
    return length(states) == 1 ? states[1] : +(states...; maxdim = maxdim, cutoff = cutoff)
end

# Passes `oversample` only to the inbuilt environments. A user-defined `applyH` gets `maxdim`
# and `cutoff` only, so it can pass them on to, e.g., `apply`.
_applyH(P::AbstractLFTNProjEnv, phi::AbstractLFTN; kwargs...)::AbstractLFTN =
    applyH(P, phi; maxdim = get(kwargs, :maxdim, maxlinkdim(phi) + 2),
           cutoff = get(kwargs, :cutoff, Float64_threshold()))

_applyH(P::Union{ProjLFTNO, LFTNProjCouplingModel, LFTNProjPenalty}, phi::AbstractLFTN;
        kwargs...)::AbstractLFTN = applyH(P, phi; kwargs...)

#################################################################################

_has_applyH(P::AbstractLFTNProjEnv)::Bool = hasmethod(applyH, Tuple{typeof(P), AbstractLFTN})

_has_applyH(P::LFTNProjPenalty)::Bool = _has_applyH(P.PH)

#################################################################################

# The OpLink indices of the term `id` that join its tensors on the sites `inside` to its
# tensors on the other sites, as they appear on the sites `inside`
function _crossing_oplinks(terms::Vector{IDTensors}, id::IDType, idsites::Vector{Int},
                           inside::Set{Int})::Vector{Index}
    inlinks = Index[]
    outlinks = Index[]
    for n in idsites
        links = filter(hastags("OpLink"), collect(inds(terms[n][id])))
        n in inside ? append!(inlinks, links) : append!(outlinks, links)
    end
    return Index[x for x in inlinks if x in outlinks]
end

#################################################################################

# Embeds the index `b` into the index `X` at the position `offset + 1`
function _channel_embedding(b::Index, X::Index, offset::Int)::ITensor
    E = ITensor()
    for ii = 1 : dim(b)
        E += onehot(dag(b) => ii, X => offset + ii)
    end
    return E
end

#################################################################################

# The terms `terms[n]` of each site `n` (tensors with the same id on different sites form one
# term, joined by "OpLink" indices) as an LFTNO with the structure of `psi`, rooted at the
# central node. Each link (from a node to its parent) carries the channels: 1 = identity
# below the link, 2 = one complete term below the link, then, for every term that crosses the
# link, its OpLink indices that cross, combined into one block. Not compressed.
function _lftno_from_terms(psi::AbstractLFTN, terms::Vector{IDTensors})::LFTNO

    graph = psi.graph
    qns = hasqns(psi)
    root = find_eccentric_central_node(graph)
    parent, order = _rooted_graph(graph, root)
    children = Dict{LFTNNode, Vector{LFTNNode}}(node => LFTNNode[] for node in order)
    for (c, p) in parent
        push!(children[p], c)
    end

    # The sites of each term, and the sites of the subtree of each node
    idsites = Dict{IDType, Vector{Int}}()
    for n = 1 : length(terms), id in keys(terms[n])
        push!(get!(idsites, id, Int[]), n)
    end
    subsites = Dict{LFTNNode, Set{Int}}()
    for node in order
        subsites[node] = Set{Int}(psi.nodesites[node])
        for c in children[node]
            union!(subsites[node], subsites[c])
        end
    end

    # The channels of the link from each node (except the root) to its parent
    chind = Dict{LFTNNode, Index}()
    combs = Dict{LFTNNode, Dict{IDType, ITensor}}()
    embeds = Dict{LFTNNode, Dict{IDType, ITensor}}()
    for node in order
        node == root && continue
        inside = subsites[node]
        openids = sort([id for (id, ss) in idsites
                        if any(in(inside), ss) && !all(in(inside), ss)])
        combs[node] = Dict{IDType, ITensor}()
        blocks = Index[]
        for id in openids
            crossing = _crossing_oplinks(terms, id, idsites[id], inside)
            if isempty(crossing)
                error(string("`applyH()`: A term has tensors on both sides of a link, but ",
                             "no OpLink index joins them !!"))
            end
            C = qns ? combiner(crossing...; dir = ITensors.Out, tags = "OpLink") :
                combiner(crossing...; tags = "OpLink")
            combs[node][id] = C
            push!(blocks, combinedind(C))
        end
        X = qns ?
            Index(vcat([QN() => 1, QN() => 1], [space(b) for b in blocks]...);
                  dir = ITensors.Out, tags = "Link") :
            Index(2 + sum(dim, blocks; init = 0); tags = "Link")
        chind[node] = X
        embeds[node] = Dict{IDType, ITensor}()
        offset = 2
        for (ii, id) in enumerate(openids)
            embeds[node][id] = _channel_embedding(blocks[ii], X, offset)
            offset += dim(blocks[ii])
        end
    end

    siteid(s::Index) = denseblocks(delta(prime(s), dag(s)))
    tensors = Dict{LFTNNode, ITensor}()
    for node in order
        isroot = node == root
        chs = children[node]
        ns = psi.nodesites[node]
        inI(c) = dag(onehot(chind[c] => 1))
        inD(c) = dag(onehot(chind[c] => 2))

        idsites_node = ITensor(1.0)
        for n in ns
            idsites_node *= siteid(siteind(psi, n))
        end

        W = ITensor()

        # Identity below and here
        if !isroot
            T = idsites_node * onehot(chind[node] => 1)
            for c in chs
                T *= inI(c)
            end
            W += T
        end

        # A term complete below one child, identity elsewhere
        for c in chs
            T = idsites_node * inD(c)
            for c2 in chs
                c2 != c && (T *= inI(c2))
            end
            !isroot && (T *= onehot(chind[node] => 2))
            W += T
        end

        # The terms with parts here or below
        active = Set{IDType}()
        for n in ns
            union!(active, keys(terms[n]))
        end
        for c in chs
            union!(active, keys(combs[c]))
        end
        for id in active
            T = ITensor(1.0)
            for n in ns
                T *= haskey(terms[n], id) ? terms[n][id] : siteid(siteind(psi, n))
            end
            for c in chs
                T *= haskey(combs[c], id) ? dag(combs[c][id]) * dag(embeds[c][id]) : inI(c)
            end
            if isroot
                # every term is complete at the root
            elseif haskey(combs[node], id)
                T *= combs[node][id] * embeds[node][id]
            else
                T *= onehot(chind[node] => 2)
            end
            W += T
        end

        tensors[node] = W
    end

    return LFTNO(siteinds(psi), Base.copy(graph), tensors, Base.copy(psi.nodesites), root)
end

#################################################################################
