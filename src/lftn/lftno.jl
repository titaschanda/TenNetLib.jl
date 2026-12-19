#################################################################################

"""
    abstract type AbstractLFTNO{T}

Supertype of the loop-free tensor network operators `LFTNO` (any loop-free graph) and
`BTTNO` (binary tree). `T` is the storage type of the site `Index`s: `Int` for dense and
`QNBlocks` for QN-conserving ones.

Every subtype has the fields of `LFTNO`: `sites`, `graph`, `tensors`, `nodesites` and `root`.
The functions written for `AbstractLFTNO` use only these fields.
"""
abstract type AbstractLFTNO{T} end

#################################################################################

"""
    struct LFTNO{T} <: AbstractLFTNO{T}
        sites::Vector{Index{T}}
        graph::Graph{LFTNNode}
        tensors::Dict{LFTNNode, ITensor}
        nodesites::Dict{LFTNNode, Vector{Int}}
        root::LFTNNode
    end

    function LFTNO(os::OpStrings, sites::Vector{Index{T}}, graph::Graph{LFTNNode},
                   sitenodes::Dict{Int, LFTNNode};
                   cutoff::Float64 = 1e-15,
                   maxdim::Int = typemax(Int)) where T
    function LFTNO(os::OpStrings, psi::AbstractLFTN;
                   cutoff::Float64 = 1e-15,
                   maxdim::Int = typemax(Int))

Loop-free tensor network operator (LFTNO): the operator `os` as a tensor network on any
loop-free `graph`, with each site `n` on the node `sitenodes[n]`, as in `random_lftn`. The
second form uses the structure of the network `psi`.

Each node holds one tensor, with the site indices `s'` and `s` of its sites and an index tagged
`"Link"` for each link. Taking the central node of the graph as the `root`, each link carries
the channels: identity below the link, one complete term below the link, and the distinct
parts of the terms that cross the link. The coefficient of a term is applied at the node
where all its parts meet. The channels of the parts are compressed by an SVD of the
coefficient matrix of each link, as in `MPO(::OpSum, sites)` of ITensorMPS. With QNs, every
term must conserve the QNs.

#### Named arguments and their default values:
 - `cutoff::Float64 = 1e-15`: Cutoff for the SVD of the coefficient matrix of each link: the
   discarded singular values `σ` satisfy `sum(σ.^2) <= cutoff * sum(all σ.^2)`.
 - `maxdim::Int = typemax(Int)`: Maximum number of singular values kept on each link.

#### Example:
    graph = Graph{LFTNNode}()
    for (n1, n2) in (((1, 1), (2, 1)), ((1, 2), (2, 1)), ((1, 3), (2, 1)), ((2, 1), (2, 2)))
        addedge!(graph, n1, n2)
    end
    sitenodes = Dict(1 => (1, 1), 2 => (1, 1), 3 => (1, 2), 4 => (1, 2), 5 => (1, 3),
                     6 => (1, 3), 7 => (2, 1), 8 => (2, 2), 9 => (2, 2))
    sites = siteinds("S=1/2", 9; conserve_qns = true)
    os = OpStrings()
    for ii = 1 : 8, jj = ii + 1 : 9
        os += 1.0 / (jj - ii)^2, "Sz" => ii, "Sz" => jj
        os += 0.5 / (jj - ii)^2, "S+" => ii, "S-" => jj
        os += 0.5 / (jj - ii)^2, "S-" => ii, "S+" => jj
    end
    H = LFTNO(os, sites, graph, sitenodes)
    psi0 = random_lftn(sites, graph, sitenodes; linkdims = 8, qn = QN("Sz", 1))
    en, psi = dmrg1(psi0, H, DMRGParams(; maxdim = [16, 32], nsweeps = [5, 5],
                                          noise = [1e-4, 0.0]))
"""
struct LFTNO{T} <: AbstractLFTNO{T}
    sites::Vector{Index{T}}
    graph::Graph{LFTNNode}
    tensors::Dict{LFTNNode, ITensor}
    nodesites::Dict{LFTNNode, Vector{Int}}
    root::LFTNNode
end

function LFTNO(os::OpStrings, sites::Vector{Index{T}}, graph::Graph{LFTNNode},
               sitenodes::Dict{Int, LFTNNode};
               cutoff::Float64 = 1e-15,
               maxdim::Int = typemax(Int))::LFTNO{T} where T
    _check_lftn_structure("LFTNO", sites, graph, sitenodes)
    nodesites = Dict{LFTNNode, Vector{Int}}(node => Int[] for node in graph.nodes)
    for n = 1 : length(sites)
        push!(nodesites[sitenodes[n]], n)
    end
    return _lftno(os, sites, graph, nodesites; cutoff = cutoff, maxdim = maxdim)
end

function LFTNO(os::OpStrings, psi::AbstractLFTN;
               cutoff::Float64 = 1e-15,
               maxdim::Int = typemax(Int))::LFTNO
    return _lftno(os, siteinds(psi), Base.copy(psi.graph), Base.copy(psi.nodesites);
                  cutoff = cutoff, maxdim = maxdim)
end

function _lftno(os::OpStrings, sites::Vector{Index{T}}, graph::Graph{LFTNNode},
                nodesites::Dict{LFTNNode, Vector{Int}};
                cutoff::Float64, maxdim::Int)::LFTNO{T} where T
    root = _central_root(graph)
    tensors = _lftno_tensors("LFTNO", os, sites, graph, nodesites, root;
                             cutoff = cutoff, maxdim = maxdim)
    return LFTNO(sites, graph, tensors, nodesites, root)
end

#################################################################################

# The node with the smallest distance to the farthest node; ties go to the smallest node,
# so that the choice does not depend on the order of `graph.nodes`
function _central_root(graph::Graph{LFTNNode})::LFTNNode
    root = LFTNNode()
    best = typemax(Int)
    for node in sort(collect(graph.nodes))
        distances, _ = bfs(graph, node)
        ecc = maximum(values(distances))
        ecc < best && ((root, best) = (node, ecc))
    end
    return root
end

#################################################################################

# Tensors of the operator `os` with the root `root`, links tagged as those of the networks
function _lftno_tensors(fname::String, os::OpStrings, sites::Vector{Index{T}},
                        graph::Graph{LFTNNode}, nodesites::Dict{LFTNNode, Vector{Int}},
                        root::LFTNNode;
                        cutoff::Float64, maxdim::Int)::Dict{LFTNNode, ITensor} where T
    linktags(node::LFTNNode) = "Link,n=$(node[1])_$(node[2])"
    tensors = _lftn_operator(fname, os, sites, graph, nodesites, root, linktags;
                             cutoff = cutoff, maxdim = maxdim)
    if hasqns(sites) && flux(tensors[root]) != QN()
        error("`$fname()`: The terms do not conserve the QNs !!")
    end
    return tensors
end

#################################################################################

"""
    Base.copy(H::LFTNO)

Shallow copy of `LFTNO`.
"""
Base.copy(H::LFTNO) = LFTNO(Base.copy(H.sites),
                            Base.copy(H.graph),
                            Base.copy(H.tensors),
                            Base.copy(H.nodesites),
                            H.root)

#################################################################################

"""
    function ITensorMPS.siteinds(H::AbstractLFTNO)
    function numsites(H::AbstractLFTNO)
    function getgraph(H::AbstractLFTNO)
    function nodesites(H::AbstractLFTNO, node::LFTNNode)
    function ITensors.hasqns(H::AbstractLFTNO)

Lookups for `AbstractLFTNO`, as for `AbstractLFTN`.
"""
ITensorMPS.siteinds(H::AbstractLFTNO) = H.sites

numsites(H::AbstractLFTNO) = length(H.sites)

Base.length(H::AbstractLFTNO) = numsites(H)

getgraph(H::AbstractLFTNO) = copy(H.graph)

nodesites(H::AbstractLFTNO, node::LFTNNode)::Vector{Int} = copy(H.nodesites[node])

ITensors.hasqns(H::AbstractLFTNO) = hasqns(H.sites)

Base.getindex(H::AbstractLFTNO, node::LFTNNode) = Base.getindex(H.tensors, node)

Base.getindex(H::AbstractLFTNO, ll::Int, nn::Int) = Base.getindex(H, (ll, nn))

#################################################################################

"""
    function ITensorMPS.linkind(H::AbstractLFTNO, node1::LFTNNode, node2::LFTNNode)
    function ITensorMPS.maxlinkdim(H::AbstractLFTNO)

The link `Index` between the neighboring nodes `node1` and `node2`, and the maximum link
dimension of the operator.
"""
function ITensorMPS.linkind(H::AbstractLFTNO, node1::LFTNNode, node2::LFTNNode)
    if !isneighbor(H.graph, node1, node2)
        error("`linkind()`: Nodes $node1 and $node2 are not neighbors !!")
    end
    return commonind(H[node1], H[node2])
end

function ITensorMPS.maxlinkdim(H::AbstractLFTNO)
    md = 1
    for node in H.graph.nodes, x in H.graph[node]
        md = max(md, dim(linkind(H, node, x)))
    end
    return md
end

#################################################################################

# The operator `H` with the QNs of the network `psi`: a QN operator on a dense network is
# made dense, as `measure` does with the operators
function _operator_for(fname::String, psi::AbstractLFTN, H::AbstractLFTNO)::AbstractLFTNO
    hasqns(psi) == hasqns(H) && return H
    if hasqns(psi)
        error("`$fname()`: The network has QNs but the operator does not !!")
    end
    return LFTNO(removeqns.(H.sites), Base.copy(H.graph),
                 Dict{LFTNNode, ITensor}(x.first => removeqns(x.second) for x in H.tensors),
                 Base.copy(H.nodesites), H.root)
end

#################################################################################

"""
    function ITensors.inner(y::AbstractLFTN, H::AbstractLFTNO, x::AbstractLFTN)

Returns `<y|H|x>`. The networks and `H` must have the same structure and site indices.
"""
function ITensors.inner(y::AbstractLFTN, H::AbstractLFTNO, x::AbstractLFTN)::Number

    if hasqns(x) != hasqns(y)
        error("`inner()`: Only one of the networks has QNs !!")
    end
    H = _operator_for("inner", x, H)
    for psi in (x, y)
        if siteinds(psi) != siteinds(H) || psi.graph != H.graph || psi.nodesites != H.nodesites
            error("`inner()`: The networks and the operator must have the same structure and sites !!")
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

    parent, order = _rooted_graph(H.graph, H.root)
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
