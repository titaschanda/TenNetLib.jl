#################################################################################

"""
    function applyH(H::CouplingModel, phi::AbstractLFTN; kwargs...)

Returns ``H|\\phi\\rangle`` as a network of the type of `phi`, directly from the terms of the
`CouplingModel`, in three steps:
 1. The terms are joined into an operator with the structure of `phi`, with the channels of
    an `LFTNO` on each link.
 2. This operator is compressed as a network whose physical indices are the site indices
    `s'` and `s`: it is brought to the canonical form toward its root, the central node of
    the graph, and every link is truncated by an SVD with `operator_cutoff`.
 3. The compressed operator is applied with `apply` (`alg = "zipup"`).

#### Named arguments and their default values:
 - `maxdim::Int = maxlinkdim(phi) + 2`: Maximum bond dimension of the resulting network.
 - `cutoff::Float64 = Float64_threshold()`: Cutoff of the final truncation.
 - `operator_cutoff::Float64 = Float64_threshold()`: Cutoff for the compression of the
   operator: at each link, the discarded singular values ``\\sigma_k`` of the operator split
   at that link satisfy
   ``\\sum_{\\mathrm{discarded}} \\sigma_k^2 \\le \\epsilon \\sum_k \\sigma_k^2``, with
   ``\\epsilon`` = `operator_cutoff`. No compression if `operator_cutoff <= 0`.
 - `oversample::Int = 10`, `sketch_cutoff::Float64 = Float64_threshold()`: Not used; accepted
   for compatibility with the MPS method.

#### Example:
    # psi: a network; H: a CouplingModel with the sites of psi
    Hpsi = applyH(H, psi; maxdim = 64, cutoff = 1e-12)
"""
function applyH(H::CouplingModel, phi::AbstractLFTN; kwargs...)::AbstractLFTN

    maxdim::Int = get(kwargs, :maxdim, maxlinkdim(phi) + 2)
    cutoff::Float64 = get(kwargs, :cutoff, Float64_threshold())
    operator_cutoff::Float64 = get(kwargs, :operator_cutoff, Float64_threshold())

    Hlftn = _operator_of("applyH", phi, H, operator_cutoff)
    return apply(Hlftn, phi; maxdim = maxdim, cutoff = cutoff)
end

#################################################################################

"""
    function applyH(P, phi::AbstractLFTN; kwargs...)

Returns ``H|\\phi\\rangle`` as a network of the type of `phi`, where ``H`` is the
Hamiltonian of the environment `P`. For an `LFTNProjPenalty`, ``H`` includes the penalty
terms.

`P` can be a `ProjLFTNO`, an `LFTNProjCouplingModel`, an `LFTNProjPenalty`, or a
user-defined environment that defines `applyH`. Only Global Subspace Expansion (GSE) needs
`applyH`, so it is optional for a user-defined environment. GSE calls a user-defined method
with `maxdim` and `cutoff` only.

#### Named arguments and their default values:
 - `maxdim::Int = maxlinkdim(phi) + 2`: Maximum bond dimension of the resulting network.
 - `cutoff::Float64 = Float64_threshold()`: Cutoff of the final truncation.
 - `operator_cutoff::Float64 = Float64_threshold()`: Only for an `LFTNProjCouplingModel`,
   also inside an `LFTNProjPenalty`; see
   [`applyH(H::CouplingModel, phi)`](@ref applyH(::CouplingModel, ::AbstractLFTN)).
 - `cache_operator::Bool = true`: Only for an `LFTNProjCouplingModel`, also inside an
   `LFTNProjPenalty`: whether the environment keeps the operator built from its terms, so
   that the next calls, e.g., the next GSE, do not build it again. The kept operator takes
   memory for as long as the environment lives. With `false`, the operator is not kept, and
   one already kept is dropped.
 - `oversample::Int = 10`, `sketch_cutoff::Float64 = Float64_threshold()`: Not used; see
   [`applyH(H::CouplingModel, phi)`](@ref applyH(::CouplingModel, ::AbstractLFTN)).
"""
function applyH(P::ProjLFTNO, phi::AbstractLFTN; kwargs...)::AbstractLFTN
    maxdim::Int = get(kwargs, :maxdim, maxlinkdim(phi) + 2)
    cutoff::Float64 = get(kwargs, :cutoff, Float64_threshold())
    return apply(P.tensors.H, phi; maxdim = maxdim, cutoff = cutoff)
end

function applyH(P::LFTNProjCouplingModel, phi::AbstractLFTN; kwargs...)::AbstractLFTN
    maxdim::Int = get(kwargs, :maxdim, maxlinkdim(phi) + 2)
    cutoff::Float64 = get(kwargs, :cutoff, Float64_threshold())
    operator_cutoff::Float64 = get(kwargs, :operator_cutoff, Float64_threshold())
    cache_operator::Bool = get(kwargs, :cache_operator, true)

    Hlftn = _operator_of("applyH", phi, P, operator_cutoff; cache_operator = cache_operator)
    return apply(Hlftn, phi; maxdim = maxdim, cutoff = cutoff)
end

function applyH(P::LFTNProjPenalty, phi::AbstractLFTN; kwargs...)::AbstractLFTN
    maxdim::Int = get(kwargs, :maxdim, maxlinkdim(phi) + 2)
    cutoff::Float64 = get(kwargs, :cutoff, Float64_threshold())
    return _add_penalty(P, phi, _applyH(P.PH, phi; kwargs...), maxdim, cutoff)
end

#################################################################################

# `Hphi` plus `weight * <M|phi> |M>` for each penalty state `M` of `P`
function _add_penalty(P::LFTNProjPenalty, phi::AbstractLFTN, Hphi::AbstractLFTN,
                      maxdim::Int, cutoff::Float64)::AbstractLFTN
    states = AbstractLFTN[Hphi]
    for proj in P.projs
        overlap = inner(proj.M, phi)
        abs(overlap) > Float64_threshold() && push!(states, (P.weight * overlap) * proj.M)
    end
    return length(states) == 1 ? states[1] : +(states...; maxdim = maxdim, cutoff = cutoff)
end

# Passes `operator_cutoff`, `cache_operator` and `oversample` only to the built-in
# environments. A user-defined `applyH` gets `maxdim` and `cutoff` only, so it can pass them
# on to, e.g., `apply`.
function _applyH(P::AbstractLFTNProjEnv, phi::AbstractLFTN; kwargs...)::AbstractLFTN
    res = applyH(P, phi; maxdim = get(kwargs, :maxdim, maxlinkdim(phi) + 2),
                 cutoff = get(kwargs, :cutoff, Float64_threshold()))
    _check_qns("applyH", hasqns(phi), hasqns(res), "the network and the result of `applyH`")
    return res
end

_applyH(P::Union{ProjLFTNO, LFTNProjCouplingModel, LFTNProjPenalty}, phi::AbstractLFTN;
        kwargs...)::AbstractLFTN = applyH(P, phi; kwargs...)

#################################################################################

_has_applyH(P::AbstractLFTNProjEnv, psi::AbstractLFTN)::Bool =
    hasmethod(applyH, Tuple{typeof(P), typeof(psi)})

_has_applyH(P::LFTNProjPenalty, psi::AbstractLFTN)::Bool = _has_applyH(P.PH, psi)

#################################################################################

# The operator of a `CouplingModel` (or of its environment) as an LFTNO with the structure of
# `phi`, compressed with `operator_cutoff`. The network and the `CouplingModel` must both have
# QNs or both not.
function _operator_of(fname::String, phi::AbstractLFTN, H::CouplingModel,
                      operator_cutoff::Float64)::LFTNO
    if siteinds(phi) != siteinds(H)
        error("`$fname()`: The network and the `CouplingModel` have different sites !!")
    end
    _check_qns(fname, hasqns(phi), hasqns(siteinds(H)), "the network and the `CouplingModel`")
    terms = Vector{IDTensors}(undef, length(H))
    for n = 1 : length(H)
        # A `CouplingModel` whose terms were changed by hand
        if any(x -> hasqns(x) != hasqns(phi), values(H[n]))
            error(string("`$fname()`: Only one of the network and some terms ",
                         "of the `CouplingModel` at site $n has QNs !!"))
        end
        terms[n] = H[n]
    end
    return _compress_lftno(_lftno_from_terms(phi, terms), operator_cutoff)
end

# The terms of each site are kept on the links of the sites, which are never invalidated.
# They already have the QNs of the network. With `cache_operator = true`, the operator is
# kept in the environment (`P.opcache`) and reused while the cutoff and the structure of the
# network are the same. With `false`, a kept operator is dropped.
function _operator_of(fname::String, phi::AbstractLFTN, P::LFTNProjCouplingModel{T},
                      operator_cutoff::Float64; cache_operator::Bool = true)::LFTNO where T
    if cache_operator && !isnothing(P.opcache) && first(P.opcache) == operator_cutoff
        op = last(P.opcache)
        hasqns(op) == hasqns(phi) && _same_structure(op, phi) && return op
    end
    # The environment and the network must both have QNs or both not
    _check_env_structure(fname, P, phi)
    terms = IDTensors[get(P.tensors.tensors, LFTNLink((0, n), sitenode(phi, n)), IDTensors())
                      for n = 1 : numsites(phi)]
    op = _compress_lftno(_lftno_from_terms(phi, terms), operator_cutoff)
    P.opcache = cache_operator ? (operator_cutoff, op) : nothing
    return op
end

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

# The terms `terms[n]` of each site `n` as an LFTNO with the structure of `psi`, rooted at
# the central node. Tensors with the same id on different sites form one term, joined by
# "OpLink" indices. Each link, from a node to its parent, carries the channels: 1 = identity
# below the link, 2 = one complete term below the link, then one block for every term that
# crosses the link: its OpLink indices that cross the link, combined. Not compressed.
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

# Compresses the operator `H` as a tensor network: canonical form toward the root by QR
# decompositions, then SVDs truncated with `cutoff` on every link, from the root. The
# singular values are those of the operator across the link (Frobenius norm), as in the
# compression of an MPO. No compression if `cutoff <= 0`.
function _compress_lftno(H::LFTNO, cutoff::Float64)::LFTNO
    cutoff <= 0.0 && return H
    op = LFTN(H.sites, Base.copy(H.graph), Base.copy(H.tensors), LFTNNode(),
              Base.copy(H.nodesites))
    orthogonalize!(op, H.root; cutoff = 0.0)
    _truncate_subtree!(op, Set{LFTNNode}(H.graph.nodes), H.root; cutoff = cutoff)
    return LFTNO(H.sites, H.graph, op.tensors, H.nodesites, H.root)
end

#################################################################################
