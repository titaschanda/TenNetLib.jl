#################################################################################

# Operators from `OpStrings` as tensor networks on a loop-free graph (a chain for `MPO`, any
# loop-free graph for `LFTNO`, a binary tree for `BTTNO`).
#
# With one node as the root, every link has a side away from the root. Each link carries
# the channels: identity below the link, one complete term below the link, and the distinct
# parts (operator strings without coefficient) of the terms that cross the link. The
# coefficient of a term is applied at the lowest node that contains all its sites. The
# channels of the parts are compressed by an SVD of the coefficient matrix of each link, as
# in `svdMPO` of ITensorMPS (`MPO(::OpSum, sites)`).

#################################################################################

# A product of one-site operators, as operator names with their sites (sorted by site)
const _OpProduct = Vector{Pair{String, Int}}

# Channels of the parts of the terms that cross a link, and their coefficient matrix. `ElT` is
# the element type of the operator, `I` the type of the link index (with or without QNs).
mutable struct _OperatorLink{ElT <: Number, I <: Index}
    parts::Dict{_OpProduct, Int}                # parts below the link
    fluxes::Vector{Union{Nothing, QN}}          # flux of each part below the link
    outparts::Dict{_OpProduct, Int}             # parts above the link
    coeffs::Dict{Tuple{Int, Int}, ElT}          # coefficient matrix
    ind::I                                      # the link index
    idpos::Int                                  # position of the identity channel
    cpos::Int                                   # position of the complete-term channel
    weights::Dict{Int, Pair{UnitRange{Int}, Vector{ElT}}}   # part => positions and weights
end

# An empty link; `ind` is a placeholder of the type of the link index, replaced when the link
# is compressed
_OperatorLink{ElT}(ind::I) where {ElT <: Number, I <: Index} =
    _OperatorLink{ElT, I}(Dict{_OpProduct, Int}(), Union{Nothing, QN}[],
                          Dict{_OpProduct, Int}(), Dict{Tuple{Int, Int}, ElT}(), ind, 1, 2,
                          Dict{Int, Pair{UnitRange{Int}, Vector{ElT}}}())

function _addpart!(link::_OperatorLink, part::_OpProduct, flux)::Int
    if !haskey(link.parts, part)
        link.parts[part] = length(link.parts) + 1
        push!(link.fluxes, flux)
    end
    return link.parts[part]
end

function _addoutpart!(link::_OperatorLink, part::_OpProduct)::Int
    !haskey(link.outparts, part) && (link.outparts[part] = length(link.outparts) + 1)
    return link.outparts[part]
end

#################################################################################

# Truncates the SVDs of the blocks of a link together, and builds the link index and
# the weights of the parts. `termflux` is the flux of every term (`nothing` without QNs).
function _compress_operator_link!(link::_OperatorLink, ElT::Type, termflux,
                                  linktags::String, cutoff::Float64, maxdim::Int)::Nothing

    hasqn = !isnothing(termflux)

    # Blocks of parts with the same flux. The first block has zero flux: it holds the
    # identity channel, and the block with the flux of the terms holds the complete channel.
    blockfluxes = Any[hasqn ? QN() : nothing]
    blockparts = Vector{Int}[Int[]]
    for ia = 1 : length(link.fluxes)
        pos = findfirst(x -> x == link.fluxes[ia], blockfluxes)
        if isnothing(pos)
            push!(blockfluxes, link.fluxes[ia])
            push!(blockparts, [ia])
        else
            push!(blockparts[pos], ia)
        end
    end
    if !any(x -> x == termflux, blockfluxes)
        push!(blockfluxes, termflux)
        push!(blockparts, Int[])
    end

    rowsof = Dict{Int, Pair{Int, Int}}()     # part => (block, row)
    for (bb, parts) in enumerate(blockparts), (rr, ia) in enumerate(parts)
        rowsof[ia] = bb => rr
    end
    colsof = [Dict{Int, Int}() for _ in blockparts]
    for (ia, ib) in keys(link.coeffs)
        bb = rowsof[ia].first
        !haskey(colsof[bb], ib) && (colsof[bb][ib] = length(colsof[bb]) + 1)
    end

    Us = Vector{Matrix{ElT}}(undef, length(blockparts))
    sigmas = Vector{Vector{Float64}}(undef, length(blockparts))
    for bb = 1 : length(blockparts)
        M = zeros(ElT, length(blockparts[bb]), length(colsof[bb]))
        for ((ia, ib), c) in link.coeffs
            rowsof[ia].first != bb && continue
            M[rowsof[ia].second, colsof[bb][ib]] += c
        end
        F = LinearAlgebra.svd(M)
        Us[bb] = F.U
        sigmas[bb] = F.S
    end

    # Keep the largest singular values of all blocks together: drop the numerical zeros,
    # then the smallest ones within `cutoff`, then those beyond `maxdim`
    allsigmas = sort([(s, bb) for bb = 1 : length(sigmas) for s in sigmas[bb]]; rev = true)
    keep = zeros(Int, length(blockparts))
    if length(allsigmas) > 0
        smax = allsigmas[1][1]
        total = sum(x -> x[1]^2, allsigmas)
        rtol = length(allsigmas) * Float64_threshold()
        numkeep = count(x -> x[1] > rtol * smax, allsigmas)
        discarded = sum(x -> x[1]^2, allsigmas[numkeep+1:end]; init = 0.0)
        while numkeep > 0 && discarded + allsigmas[numkeep][1]^2 <= cutoff * total
            discarded += allsigmas[numkeep][1]^2
            numkeep -= 1
        end
        numkeep = min(numkeep, maxdim)
        for ii = 1 : numkeep
            keep[allsigmas[ii][2]] += 1
        end
    end

    space = Pair{QN, Int}[]
    offset = 0
    for bb = 1 : length(blockparts)
        extra = 0
        bb == 1 && (link.idpos = offset + (extra += 1))
        blockfluxes[bb] == termflux && (link.cpos = offset + (extra += 1))
        r = keep[bb]
        for (rr, ia) in enumerate(blockparts[bb])
            link.weights[ia] = ((offset + extra + 1) : (offset + extra + r)) =>
                Vector{ElT}(Us[bb][rr, 1:r])
        end
        blocksize = extra + r
        blocksize == 0 && continue
        hasqn && push!(space, blockfluxes[bb] => blocksize)
        offset += blocksize
    end

    link.ind = hasqn ? Index(space; tags = linktags) : Index(offset; tags = linktags)
    return nothing
end

#################################################################################

# Adds `val` times the outer product of the `factors` to `A`, visiting only the nonzero
# entries of the factors
function _add_outer!(A::Array{T}, factors::Vector{Vector{T}}, val::Number)::Nothing where T
    nzs = Vector{Int}[findall(!iszero, f) for f in factors]
    any(isempty, nzs) && return nothing
    strides = Int[stride(A, kk) for kk = 1 : ndims(A)]
    _add_outer_rec!(vec(A), factors, nzs, strides, length(factors), 1, T(val))
    return nothing
end

function _add_outer_rec!(a::AbstractVector{T}, factors::Vector{Vector{T}},
                         nzs::Vector{Vector{Int}}, strides::Vector{Int}, kk::Int,
                         offset::Int, x::T)::Nothing where T
    if kk == 0
        a[offset] += x
        return nothing
    end
    f = factors[kk]
    st = strides[kk]
    for ii in nzs[kk]
        _add_outer_rec!(a, factors, nzs, strides, kk - 1, offset + (ii - 1) * st, x * f[ii])
    end
    return nothing
end

#################################################################################

# Parent of each node of the connected subtree `sub` of `graph` rooted at `root`, and the
# nodes of `sub`, children first (the root is last)
function _rooted_subtree(graph::LFTNGraph{N}, sub::Set{N},
                         root::N)::Tuple{Dict{N, N}, Vector{N}} where N
    parent = Dict{N, N}()
    order = N[root]
    ii = 1
    while ii <= length(order)
        node = order[ii]
        for x in graph[node]
            if x in sub && x != root && !haskey(parent, x)
                parent[x] = node
                push!(order, x)
            end
        end
        ii += 1
    end
    return parent, reverse(order)
end

# The same for the whole graph
function _rooted_graph(graph::LFTNGraph{N}, root::N)::Tuple{Dict{N, N}, Vector{N}} where N
    return _rooted_subtree(graph, Set(graph.nodes), root)
end

#################################################################################

# The terms of `os` for an operator builder (`_lftn_operator`, `UnitCellMPO`): without
# identities and zeros, with the Jordan-Wigner strings (`bosonize`, on the site indices
# `termsites(term)` of each term) and one operator per site, the terms with the same operators
# merged; an error if no term is left
function _prepare_terms(fname::String, os::OpStrings{T},
                        termsites::Function)::OpStrings{T} where T
    terms = OpString{T}[bosonize(term, termsites(term)) for term in removeIdsZeros(os)]
    terms = removeIdsZeros(mergeterms(terms))   # Terms may cancel each other after merging
    isempty(terms) && error("`$fname()`: No non-zero term in OpStrings !!")
    return terms
end

#################################################################################

# The matrices and the QN fluxes (`nothing` without QNs) of the operators `name => n` of the
# terms, and of `extra`, stored under `key(name => n)`; `site(n)` is the site index of site `n`
# of a term. Also the element type of the operator: real if every coefficient and every matrix
# is real.
function _operator_matrices(terms::OpStrings, site::Function, hasqn::Bool;
                            key::Function = identity,
                            extra::Vector{Pair{String, Int}} = Pair{String, Int}[])
    opmatrices = Dict{Pair{String, Int}, Matrix}()
    opfluxes = Dict{Pair{String, Int}, Any}()
    for x in [extra; [x for term in terms for x in operators(term)]]
        k = key(x)
        haskey(opmatrices, k) && continue
        s = site(x.second)
        o = op(x.first, s)
        opmatrices[k] = Array(o, prime(s), dag(s))
        opfluxes[k] = hasqn ? flux(o) : nothing
    end
    isrealH = all(x -> isreal(coefficient(x)), terms) && all(isreal, values(opmatrices))
    return opmatrices, opfluxes, isrealH ? Float64 : ComplexF64
end

#################################################################################

"""
    function _lftn_operator(fname::String, os::OpStrings, sites::Vector{Index{T}},
                            graph::LFTNGraph{N},
                            nodesites::Dict{N, Vector{Int}}, root::N,
                            linktags::Function;
                            cutoff::Float64, maxdim::Int)::Dict{N, ITensor} where {T, N}

Internal helper function: the tensors of the operator `os` on the loop-free `graph`, with the
sites `nodesites[node]` on each node. `linktags(node)` gives the tags of the link between
`node` and its parent toward `root`. The parent holds the link `Index` and the child its
`dag`. With QNs, all terms must have the same flux; it sits on the root tensor, and all
other tensors have zero flux. `fname` names the calling function in error messages.
"""
function _lftn_operator(fname::String, os::OpStrings, sites::Vector{Index{T}},
                        graph::LFTNGraph{N}, nodesites::Dict{N, Vector{Int}}, root::N,
                        linktags::Function;
                        cutoff::Float64, maxdim::Int)::Dict{N, ITensor} where {T, N}

    numsites = length(sites)
    for term in os
        if minsite(term) < 1 || maxsite(term) > numsites
            error("`$fname()`: Out-of-bounds error in OpStrings !!")
        end
    end

    os = _prepare_terms(fname, os, term -> sites)
    hasqn = hasqns(sites)

    #************************************************************
    # Operators, fluxes and the element type

    opmatrices, opfluxes, ElT = _operator_matrices(os, n -> sites[n], hasqn)

    partflux(part::_OpProduct) = hasqn ? sum(x -> opfluxes[x], part; init = QN()) : nothing

    termflux = partflux(operators(first(os)))
    for term in os
        if partflux(operators(term)) != termflux
            error("`$fname()`: All terms must have the same QN flux !!")
        end
    end

    #************************************************************
    # The graph rooted at `root`

    parent, order = _rooted_graph(graph, root)
    children = Dict{N, Vector{N}}(node => N[] for node in graph.nodes)
    for (x, p) in parent
        push!(children[p], x)
    end
    for node in graph.nodes
        sort!(children[node])
    end

    sitenode = Dict{Int, N}()
    for (node, ns) in nodesites, n in ns
        sitenode[n] = node
    end

    # Nodes on the path from each site to the root
    ancestors = Dict{Int, Set{N}}()
    for n = 1 : numsites
        node = sitenode[n]
        anc = Set{N}([node])
        while node != root
            node = parent[node]
            push!(anc, node)
        end
        ancestors[n] = anc
    end
    restrict(part::_OpProduct, node::N) = filter(x -> node in ancestors[x.second], part)

    #************************************************************
    # Parts of the terms on each link, coefficient matrices, and where each term completes

    # The placeholder index has the type of the link indices: with QNs or without
    ind0 = hasqn ? Index(QN() => 1) : Index(1)
    links = Dict{N, _OperatorLink{ElT, typeof(ind0)}}(node => _OperatorLink{ElT}(ind0)
                                                      for node in keys(parent))
    completes = Dict{N, Vector{Pair{_OpProduct, ElT}}}(node => Pair{_OpProduct, ElT}[]
                                                      for node in graph.nodes)
    for term in os
        ops = operators(term)
        cnt = Dict{N, Int}()
        for x in ops, node in ancestors[x.second]
            cnt[node] = get(cnt, node, 0) + 1
        end
        nt = length(ops)
        lca = sitenode[ops[begin].second]
        while cnt[lca] < nt
            lca = parent[lca]
        end
        push!(completes[lca], ops => ElT(coefficient(term)))

        for (node, c) in cnt
            c == nt && continue
            part = restrict(ops, node)
            outpart = filter(x -> !(node in ancestors[x.second]), ops)
            ia = _addpart!(links[node], part, partflux(part))
            ib = _addoutpart!(links[node], outpart)
            key = (ia, ib)
            links[node].coeffs[key] = get(links[node].coeffs, key, zero(ElT)) +
                ElT(coefficient(term))
        end
    end

    for (node, link) in links
        _compress_operator_link!(link, ElT, termflux, linktags(node), cutoff, maxdim)
    end

    #************************************************************
    # Node tensors

    unitvec(d::Int, k::Int) = (v = zeros(ElT, d); v[k] = one(ElT); v)

    tensors = Dict{N, ITensor}()
    for node in order
        ns = sort(nodesites[node])
        cs = children[node]
        isroot = node == root

        tinds = Index[]
        dims = Int[]
        for n in ns
            push!(tinds, prime(sites[n]), dag(sites[n]))
            push!(dims, dim(sites[n])^2)
        end
        for c in cs
            push!(tinds, links[c].ind)
            push!(dims, dim(links[c].ind))
        end
        if !isroot
            push!(tinds, dag(links[node].ind))
            push!(dims, dim(links[node].ind))
        end
        A = zeros(ElT, dims...)

        identities = Vector{ElT}[vec(Matrix{ElT}(I, dim(sites[n]), dim(sites[n]))) for n in ns]
        idchannels = Vector{ElT}[unitvec(dim(links[c].ind), links[c].idpos) for c in cs]
        outid = isroot ? nothing : unitvec(dims[end], links[node].idpos)
        outcomplete = isroot ? nothing : unitvec(dims[end], links[node].cpos)

        # The factors of the sites and the child links for a part of a term
        function inputfactors(part::_OpProduct)::Union{Nothing, Vector{Vector{ElT}}}
            factors = copy(identities)
            for x in part
                pos = findfirst(==(x.second), ns)
                !isnothing(pos) && (factors[pos] = vec(Matrix{ElT}(opmatrices[x])))
            end
            for (jj, c) in enumerate(cs)
                cpart = restrict(part, c)
                if length(cpart) == 0
                    push!(factors, idchannels[jj])
                else
                    positions, w = links[c].weights[links[c].parts[cpart]]
                    length(positions) == 0 && return nothing
                    f = zeros(ElT, dim(links[c].ind))
                    f[positions] = conj.(w)
                    push!(factors, f)
                end
            end
            return factors
        end

        # Identity below the node
        !isroot && _add_outer!(A, vcat(identities, idchannels, [outid]), one(ElT))

        # One complete term below a child
        for jj = 1 : length(cs)
            channels = copy(idchannels)
            channels[jj] = unitvec(dim(links[cs[jj]].ind), links[cs[jj]].cpos)
            factors = vcat(identities, channels)
            !isroot && push!(factors, outcomplete)
            _add_outer!(A, factors, one(ElT))
        end

        # Parts of terms that continue above the node
        if !isroot
            for (part, ia) in links[node].parts
                positions, w = links[node].weights[ia]
                length(positions) == 0 && continue
                factors = inputfactors(part)
                isnothing(factors) && continue
                f = zeros(ElT, dims[end])
                f[positions] = w
                push!(factors, f)
                _add_outer!(A, factors, one(ElT))
            end
        end

        # Terms that complete at the node
        for (ops, coeff) in completes[node]
            factors = inputfactors(ops)
            isnothing(factors) && continue
            !isroot && push!(factors, outcomplete)
            _add_outer!(A, factors, coeff)
        end

        # Split each site factor into s' and s
        fulldims = Int[]
        for n in ns
            push!(fulldims, dim(sites[n]), dim(sites[n]))
        end
        append!(fulldims, dims[length(ns)+1:end])
        tensors[node] = ITensor(reshape(A, fulldims...), tinds...)
    end

    return tensors
end

#################################################################################
