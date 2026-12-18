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
`"Link"` for each link. Taking the top node `(numlayers, 1)` as the root, each link
carries the channels: identity below the link, one complete term below the link, and the
distinct parts of the terms that cross the link. The coefficient of a term is applied at the
node where all its parts meet. The channels of the parts are compressed by an SVD of the
coefficient matrix of each link, as in `MPO(::OpSum, sites)` of ITensorMPS. With QNs, every
term must conserve the QNs.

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

function _bttno(os::OpStrings, sites::Vector{Index{T}}, graph::Graph{LFTNNode},
                nodesites::Dict{LFTNNode, Vector{Int}}, numlayers::Int;
                cutoff::Float64, maxdim::Int)::BTTNO{T} where T
    linktags(node::LFTNNode) = "Link,n=$(node[1])_$(node[2])"
    tensors = _lftn_operator("BTTNO", os, sites, graph, nodesites, (numlayers, 1), linktags;
                             cutoff = cutoff, maxdim = maxdim)
    if hasqns(sites) && flux(tensors[(numlayers, 1)]) != QN()
        error("`BTTNO()`: The terms do not conserve the QNs !!")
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

    parent, order = _rooted_graph(H.graph, (H.numlayers, 1))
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
