#################################################################################

"""
    struct BTTNO{T}
        sites::Vector{Index{T}}
        graph::Graph{LFTNNode}
        tensors::Dict{LFTNNode, ITensor}
        nodesites::Dict{LFTNNode, Vector{Int}}
        numlayers::Int
    end

    function BTTNO(os::OpStrings, psi::BTTN;
                   cutoff::Float64 = 1e-15,
                   maxdim::Int = typemax(Int))
    function BTTNO(os::OpStrings, sites::Vector{Index{T}};
                   cutoff::Float64 = 1e-15,
                   maxdim::Int = typemax(Int)) where T

Binary tree tensor network operator (BTTNO): the operator `os` as a tree tensor network with
the structure of the `BTTN` `psi`. The second form uses the structure of
`random_bttn(sites)`, i.e., `binary_tree_graph(length(sites))`.

Each node holds one tensor, with the site indices `s'` and `s` of its sites and an index tagged
`"OpLink"` for each link. Taking the top node `(numlayers, 1)` as the root, each link
carries the channels: identity below the link, one complete term below the link, and the
distinct parts of the terms that cross the link. The coefficient of a term is applied at the
node where all its parts meet. The channels of the parts are compressed by an SVD of the
coefficient matrix of each link, as in `MPO(::OpSum, sites)` of ITensorMPS.

#### Named arguments and their default values:
 - `cutoff::Float64 = 1e-15`: Cutoff for the SVD of the coefficient matrix of each link: the
   discarded singular values `σ` satisfy `sum(σ.^2) <= cutoff * sum(all σ.^2)`.
 - `maxdim::Int = typemax(Int)`: Maximum number of singular values kept on each link.

#### Example:
    N = 32
    sites = siteinds("S=1/2", N; conserve_qns = true)
    os = OpStrings()
    for ii = 1 : N - 1, jj = ii + 1 : N
        os += 1.0 / (jj - ii)^2, "Sz" => ii, "Sz" => jj
        os += 0.5 / (jj - ii)^2, "S+" => ii, "S-" => jj
        os += 0.5 / (jj - ii)^2, "S-" => ii, "S+" => jj
    end
    H = BTTNO(os, sites)
    psi0 = random_bttn(sites; linkdims = 8, qn = QN("Sz", 0))
    en, psi = dmrg1(psi0, H, DMRGParams(; maxdim = [32, 64], nsweeps = [5, 5],
                                          noise = [1e-4, 0.0]))
"""
struct BTTNO{T}
    sites::Vector{Index{T}}
    graph::Graph{LFTNNode}
    tensors::Dict{LFTNNode, ITensor}
    nodesites::Dict{LFTNNode, Vector{Int}}
    numlayers::Int
end

function BTTNO(os::OpStrings, psi::BTTN;
               cutoff::Float64 = 1e-15,
               maxdim::Int = typemax(Int))::BTTNO
    return _bttno(os, siteinds(psi), psi.graph, psi.nodesites, numlayers(psi);
                  cutoff = cutoff, maxdim = maxdim)
end

function BTTNO(os::OpStrings, sites::Vector{Index{T}};
               cutoff::Float64 = 1e-15,
               maxdim::Int = typemax(Int))::BTTNO where T
    graph, sitenodes = binary_tree_graph(length(sites))
    nodesites = Dict{LFTNNode, Vector{Int}}(node => Int[] for node in graph.nodes)
    for n = 1 : length(sites)
        push!(nodesites[sitenodes[n]], n)
    end
    numlayers = _bttn_numlayers("BTTNO", graph, nodesites, length(sites))
    return _bttno(os, sites, graph, nodesites, numlayers; cutoff = cutoff, maxdim = maxdim)
end

#################################################################################

"""
    Base.copy(H::BTTNO)

Shallow copy of `BTTNO`.
"""
Base.copy(H::BTTNO) = BTTNO(Base.copy(H.sites),
                            Base.copy(H.graph),
                            Base.copy(H.tensors),
                            Base.copy(H.nodesites),
                            H.numlayers)

#################################################################################

"""
    function ITensorMPS.siteinds(H::BTTNO)
    function numsites(H::BTTNO)
    function getgraph(H::BTTNO)
    function numlayers(H::BTTNO)
    function nodesites(H::BTTNO, node::LFTNNode)
    function ITensors.hasqns(H::BTTNO)

Lookups for `BTTNO`, as for `BTTN`.
"""
ITensorMPS.siteinds(H::BTTNO) = H.sites

numsites(H::BTTNO) = length(H.sites)

Base.length(H::BTTNO) = numsites(H)

getgraph(H::BTTNO) = copy(H.graph)

numlayers(H::BTTNO) = H.numlayers

nodesites(H::BTTNO, node::LFTNNode)::Vector{Int} = copy(H.nodesites[node])

ITensors.hasqns(H::BTTNO) = hasqns(H.sites)

Base.getindex(H::BTTNO, node::LFTNNode) = Base.getindex(H.tensors, node)

Base.getindex(H::BTTNO, ll::Int, nn::Int) = Base.getindex(H, (ll, nn))

#################################################################################

"""
    function ITensorMPS.linkind(H::BTTNO, node1::LFTNNode, node2::LFTNNode)
    function ITensorMPS.maxlinkdim(H::BTTNO)

The link `Index` between the neighboring nodes `node1` and `node2`, and the maximum link
dimension of the `BTTNO`.
"""
function ITensorMPS.linkind(H::BTTNO, node1::LFTNNode, node2::LFTNNode)
    if !isneighbor(H.graph, node1, node2)
        error("`linkind()`: Nodes $node1 and $node2 are not neighbors !!")
    end
    return commonind(H[node1], H[node2])
end

function ITensorMPS.maxlinkdim(H::BTTNO)
    md = 1
    for node in H.graph.nodes, x in H.graph[node]
        md = max(md, dim(linkind(H, node, x)))
    end
    return md
end

#################################################################################

# A product of one-site operators, as operator names with their sites (sorted by site)
const _OpProduct = Vector{Pair{String, Int}}

# Channels of the parts of the terms that cross a link, and their coefficient matrix
mutable struct _BTTNOLink
    parts::Dict{_OpProduct, Int}         # parts below the link
    fluxes::Vector{Any}                  # flux of each part below the link
    outparts::Dict{_OpProduct, Int}      # parts above the link
    coeffs::Dict{Tuple{Int, Int}, Any}   # coefficient matrix
    ind::Index                           # the link index
    weights::Dict{Int, Pair{UnitRange{Int}, Vector}}   # part => positions and weights
end

_BTTNOLink() = _BTTNOLink(Dict{_OpProduct, Int}(), Any[], Dict{_OpProduct, Int}(),
                          Dict{Tuple{Int, Int}, Any}(), Index(1), Dict{Int, Pair{UnitRange{Int}, Vector}}())

function _addpart!(link::_BTTNOLink, part::_OpProduct, flux)::Int
    if !haskey(link.parts, part)
        link.parts[part] = length(link.parts) + 1
        push!(link.fluxes, flux)
    end
    return link.parts[part]
end

function _addoutpart!(link::_BTTNOLink, part::_OpProduct)::Int
    !haskey(link.outparts, part) && (link.outparts[part] = length(link.outparts) + 1)
    return link.outparts[part]
end

#################################################################################

# Truncates the SVDs of the blocks of a link together, and builds the link index and
# the weights of the parts
function _compress_bttno_link!(link::_BTTNOLink, ElT::Type, hasqn::Bool,
                               cutoff::Float64, maxdim::Int)::Nothing

    # Blocks of parts with the same flux
    blockfluxes = Any[]
    blockparts = Vector{Vector{Int}}()
    for ia = 1 : length(link.fluxes)
        pos = findfirst(x -> x == link.fluxes[ia], blockfluxes)
        if isnothing(pos)
            push!(blockfluxes, link.fluxes[ia])
            push!(blockparts, [ia])
        else
            push!(blockparts[pos], ia)
        end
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
        rtol = length(allsigmas) * eps(Float64)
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

    # The identity and complete channels are the first two of the zero-flux block
    zeroflux = hasqn ? QN() : nothing
    zb = findfirst(x -> x == zeroflux, blockfluxes)
    space = Pair{QN, Int}[]
    offset = 0
    if isnothing(zb)
        hasqn && push!(space, QN() => 2)
        offset = 2
        blockorder = collect(1 : length(blockparts))
    else
        blockorder = vcat(zb, filter(x -> x != zb, 1 : length(blockparts)))
    end

    for bb in blockorder
        r = keep[bb]
        start = bb == zb ? offset + 2 : offset
        blocksize = bb == zb ? 2 + r : r
        for (rr, ia) in enumerate(blockparts[bb])
            link.weights[ia] = ((start + 1) : (start + r)) => Vector{ElT}(Us[bb][rr, 1:r])
        end
        blocksize == 0 && continue
        hasqn && push!(space, blockfluxes[bb] => blocksize)
        offset += blocksize
    end

    link.ind = hasqn ? Index(space; tags = "OpLink") : Index(offset; tags = "OpLink")
    return nothing
end

#################################################################################

# Adds `val` times the outer product of the `factors` to `A`
function _add_outer!(A::Array{T}, factors::Vector{Vector{T}}, val::Number)::Nothing where T
    nzs = [findall(!iszero, f) for f in factors]
    any(isempty, nzs) && return nothing
    for I in Iterators.product(nzs...)
        x = T(val)
        for kk = 1 : length(factors)
            x *= factors[kk][I[kk]]
        end
        A[I...] += x
    end
    return nothing
end

#################################################################################

function _bttno(os::OpStrings, sites::Vector{Index{T}}, graph::Graph{LFTNNode},
                nodesites::Dict{LFTNNode, Vector{Int}}, numlayers::Int;
                cutoff::Float64, maxdim::Int)::BTTNO{T} where T

    N = length(sites)
    for term in os
        if minsite(term) < 1 || maxsite(term) > N
            error("`BTTNO()`: Out-of-bounds error in OpStrings !!")
        end
    end
    if length(os) == 0
        error("`BTTNO()`: No terms in OpStrings !!")
    end

    os = removeIdsZeros(os)
    os = bosonize(os, sites)
    os = mergeterms(os)
    os = removeIdsZeros(os) # Terms may cancel each other after merging

    hasqn = hasqns(sites)

    #************************************************************
    # Operators, fluxes and the element type

    opmatrices = Dict{Pair{String, Int}, Matrix}()
    opfluxes = Dict{Pair{String, Int}, Any}()
    for term in os, x in operators(term)
        haskey(opmatrices, x) && continue
        o = op(x.first, sites[x.second])
        opmatrices[x] = Array(o, prime(sites[x.second]), dag(sites[x.second]))
        opfluxes[x] = hasqn ? flux(o) : nothing
    end
    isrealH = all(x -> isreal(coefficient(x)), os) && all(isreal, values(opmatrices))
    ElT = isrealH ? Float64 : ComplexF64

    partflux(part::_OpProduct) = hasqn ? sum(x -> opfluxes[x], part; init = QN()) : nothing

    for term in os
        if hasqn && partflux(operators(term)) != QN()
            error("`BTTNO()`: Term $(operators(term)) does not conserve the QNs !!")
        end
    end

    #************************************************************
    # Rooted tree

    root = (numlayers, 1)
    parent, order = _rooted_tree(graph, root)
    children = Dict{LFTNNode, Vector{LFTNNode}}(node => LFTNNode[] for node in graph.nodes)
    for (x, p) in parent
        push!(children[p], x)
    end
    for node in graph.nodes
        sort!(children[node])
    end

    sitenode = Dict{Int, LFTNNode}()
    for (node, ns) in nodesites, n in ns
        sitenode[n] = node
    end

    # Nodes on the path from each site to the root
    ancestors = Dict{Int, Set{LFTNNode}}()
    for n = 1 : N
        node = sitenode[n]
        anc = Set{LFTNNode}([node])
        while node != root
            node = parent[node]
            push!(anc, node)
        end
        ancestors[n] = anc
    end
    restrict(part::_OpProduct, node::LFTNNode) = filter(x -> node in ancestors[x.second], part)

    #************************************************************
    # Parts of the terms on each link, coefficient matrices, and where each term completes

    links = Dict{LFTNNode, _BTTNOLink}(node => _BTTNOLink() for node in keys(parent))
    completes = Dict{LFTNNode, Vector{Pair{_OpProduct, ElT}}}(node => Pair{_OpProduct, ElT}[]
                                                              for node in graph.nodes)
    for term in os
        ops = operators(term)
        cnt = Dict{LFTNNode, Int}()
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

    for (_, link) in links
        _compress_bttno_link!(link, ElT, hasqn, cutoff, maxdim)
    end

    #************************************************************
    # Node tensors

    unitvec(d::Int, k::Int) = (v = zeros(ElT, d); v[k] = one(ElT); v)

    tensors = Dict{LFTNNode, ITensor}()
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
        idchannels = Vector{ElT}[unitvec(dim(links[c].ind), 1) for c in cs]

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
        if !isroot
            _add_outer!(A, vcat(identities, idchannels, [unitvec(dims[end], 1)]), one(ElT))
        end

        # One complete term below a child
        for jj = 1 : length(cs)
            channels = copy(idchannels)
            channels[jj] = unitvec(dim(links[cs[jj]].ind), 2)
            factors = vcat(identities, channels)
            !isroot && push!(factors, unitvec(dims[end], 2))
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
            !isroot && push!(factors, unitvec(dims[end], 2))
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

    return BTTNO(sites, graph, tensors, nodesites, numlayers)
end

#################################################################################

"""
    function ITensors.inner(y::AbstractLFTN, H::BTTNO, x::AbstractLFTN)

Returns `<y|H|x>`. The networks and `H` must have the same structure and site indices.
"""
function ITensors.inner(y::AbstractLFTN, H::BTTNO, x::AbstractLFTN)::Number

    for psi in (x, y)
        if siteinds(psi) != siteinds(H) || psi.graph != H.graph || psi.nodesites != H.nodesites
            error("`inner()`: The networks and the `BTTNO` must have the same structure and sites !!")
        end
    end

    # Bra: the QN index of y is replaced by that of x
    bra = Dict{LFTNNode, ITensor}()
    for (node, T) in y.tensors
        bra[node] = dag(prime(T, filter(!hastags("QN"), inds(T))...))
    end
    if hasqns(x)
        qx = only(filter(hastags("QN"), inds(x[qnnode(x)])))
        qy = only(filter(hastags("QN"), inds(y[qnnode(y)])))
        space(qx) != space(qy) && return zero(promote_type(eltype(x[qnnode(x)]),
                                                           eltype(y[qnnode(y)])))
        bra[qnnode(y)] = replaceind(bra[qnnode(y)], dag(qy), dag(qx))
    end

    parent, order = _rooted_tree(H.graph, (H.numlayers, 1))
    envs = Dict{LFTNNode, ITensor}()
    for node in order
        tens = ITensor[x[node], H[node], bra[node]]
        for c in H.graph[node]
            get(parent, c, nothing) == node && push!(tens, envs[c])
        end
        envs[node] = ITensors.contract(tens; sequence = _contraction_sequence(tens))
    end
    return scalar(envs[last(order)])
end

#################################################################################
