#################################################################################

"""
    abstract type AbstractLFTNO{T}

Supertype of the operators on loop-free networks: `LFTNO` on any loop-free graph and `BTTNO`
on a binary tree. `T` is the storage type of the site indices: `Int` for dense and
`QNBlocks` for QN-conserving ones.

Every subtype has the fields of `LFTNO`: `sites`, `graph`, `tensors`, `nodesites` and `root`.
The functions written for `AbstractLFTNO` use only these fields.
"""
abstract type AbstractLFTNO{T} end

#################################################################################

"""
    struct LFTNO{T} <: AbstractLFTNO{T}
        sites::Vector{Index{T}}
        graph::LFTNGraph{LFTNNode}
        tensors::Dict{LFTNNode, ITensor}
        nodesites::Dict{LFTNNode, Vector{Int}}
        root::LFTNNode
    end

    function LFTNO(os::OpStrings, sites::Vector{Index{T}}, graph::LFTNGraph{LFTNNode},
                   site_to_node::Dict{Int, LFTNNode};
                   cutoff::Float64 = Float64_threshold(),
                   maxdim::Int = typemax(Int)) where T
    function LFTNO(os::OpStrings, psi::AbstractLFTN;
                   cutoff::Float64 = Float64_threshold(),
                   maxdim::Int = typemax(Int))

Loop-free tensor network operator (LFTNO): the operator `os`, e.g., a Hamiltonian, as a
tensor network on a loop-free graph. The first form takes a `graph` and the map
`site_to_node`, as [`random_lftn`](@ref) does: site `n` is on the node `site_to_node[n]`.
The second form takes the structure of the network `psi`. The Jordan-Wigner strings of
fermionic operators are added. With QNs, every term must have zero flux.

Each node holds one tensor, with the site indices `s'` and `s` of its sites and an index
tagged `"Link"` for each link. The `root` is the central node of the graph. Each link
carries three kinds of channels for its side away from the root:
 - The identity.
 - One channel for the terms completed on that side.
 - One channel for each distinct part of a term that crosses the link.

The coefficient of a term is applied at the node where all its parts meet. As in
`MPO(os, sites)`, the channels of the parts are compressed by one SVD of their coefficient
matrix per link and symmetry sector, truncated over all the sectors of the link together.

#### Named arguments and their default values:
 - `cutoff::Float64 = Float64_threshold()`: Relative cutoff of the SVD of the coefficient
   matrix of each link. The smallest singular values ``\\sigma_k`` are discarded as long as
   ``\\sum_{\\mathrm{discarded}} \\sigma_k^2 \\le \\mathrm{cutoff} \\sum_k \\sigma_k^2``.
   Singular values up to ``n \\epsilon \\sigma_{\\max}`` are discarded in any case, even
   with `cutoff = 0`. Here ``n`` is the number of singular values of the link,
   ``\\sigma_{\\max}`` the largest of them, and ``\\epsilon`` = `Float64_threshold()`.
 - `maxdim::Int = typemax(Int)`: Maximum number of singular values kept on each link. The
   identity channel and the channel of the completed terms come in addition.

#### Example:
    # os: the Heisenberg chain of 12 sites, as an OpStrings
    sites = siteinds("S=1/2", 12; conserve_qns = true)
    graph, site_to_node = fork_graph([4, 4, 4])
    H = LFTNO(os, sites, graph, site_to_node)

    # the same, with the graph and the sites of a network psi0
    H = LFTNO(os, psi0)
"""
struct LFTNO{T} <: AbstractLFTNO{T}
    sites::Vector{Index{T}}
    graph::LFTNGraph{LFTNNode}
    tensors::Dict{LFTNNode, ITensor}
    nodesites::Dict{LFTNNode, Vector{Int}}
    root::LFTNNode
end

function LFTNO(os::OpStrings, sites::Vector{Index{T}}, graph::LFTNGraph{LFTNNode},
               site_to_node::Dict{Int, LFTNNode};
               cutoff::Float64 = Float64_threshold(),
               maxdim::Int = typemax(Int))::LFTNO{T} where T
    _check_lftn_structure("LFTNO", sites, graph, site_to_node)
    nodesites = Dict{LFTNNode, Vector{Int}}(node => Int[] for node in graph.nodes)
    for n = 1 : length(sites)
        push!(nodesites[site_to_node[n]], n)
    end
    return _lftno(os, sites, graph, nodesites; cutoff = cutoff, maxdim = maxdim)
end

function LFTNO(os::OpStrings, psi::AbstractLFTN;
               cutoff::Float64 = Float64_threshold(),
               maxdim::Int = typemax(Int))::LFTNO
    return _lftno(os, siteinds(psi), Base.copy(psi.graph), Base.copy(psi.nodesites);
                  cutoff = cutoff, maxdim = maxdim)
end

function _lftno(os::OpStrings, sites::Vector{Index{T}}, graph::LFTNGraph{LFTNNode},
                nodesites::Dict{LFTNNode, Vector{Int}};
                cutoff::Float64, maxdim::Int)::LFTNO{T} where T
    root = find_eccentric_central_node(graph)
    tensors = _lftno_tensors("LFTNO", os, sites, graph, nodesites, root;
                             cutoff = cutoff, maxdim = maxdim)
    return LFTNO(sites, graph, tensors, nodesites, root)
end

#################################################################################

# Tensors of the operator `os` with the root `root`, links tagged as those of the networks
function _lftno_tensors(fname::String, os::OpStrings, sites::Vector{Index{T}},
                        graph::LFTNGraph{LFTNNode}, nodesites::Dict{LFTNNode, Vector{Int}},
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
    function Base.copy(H::LFTNO)

Returns a shallow copy of the `LFTNO`.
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

These functions work as those of the same names for an `AbstractLFTN`:
 - `siteinds(H)`: Returns the site indices.
 - `numsites(H)`: Returns the number of sites.
 - `getgraph(H)`: Returns a copy of the graph, which can be changed without changing `H`.
 - `nodesites(H, node)`: Returns the sites held by `node`.
 - `hasqns(H)`: Returns whether the operator has QNs.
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

`linkind` returns the link `Index` between the neighboring nodes `node1` and `node2`, and
`maxlinkdim` the largest bond dimension of the operator.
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

# The operator `H` for the network `psi`: both must have QNs or both not (only `measure` mixes
# them)
function _operator_for(fname::String, psi::AbstractLFTN, H::AbstractLFTNO)::AbstractLFTNO
    _check_qns(fname, hasqns(psi), hasqns(H), "the network and the operator")
    return H
end

#################################################################################

"""
    function ITensors.inner(y::AbstractLFTN, H::AbstractLFTNO, x::AbstractLFTN)

Returns ``\\langle y|H|x\\rangle``. The networks and `H` must have the same structure and
site indices. Networks in different symmetry sectors give zero.
"""
function ITensors.inner(y::AbstractLFTN, H::AbstractLFTNO, x::AbstractLFTN)::Number

    _check_same_qns("inner", x, y)
    H = _operator_for("inner", x, H)
    for psi in (x, y)
        if siteinds(psi) != siteinds(H) || psi.graph != H.graph || psi.nodesites != H.nodesites
            error("`inner()`: The networks and the operator must have the same structure " *
                  "and sites !!")
        end
    end

    ybra = _bra_network("inner", y, x)
    isnothing(ybra) && return zero(promote_type(eltype(x[qnnode(x)]), eltype(y[qnnode(y)])))
    bra = Dict{LFTNNode, ITensor}()
    for (node, T) in ybra.tensors
        bra[node] = dag(prime(T, filter(!hastags("QN"), inds(T))...))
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

"""
    function Base.show(io::IO, H::AbstractLFTNO)

Prints a summary of the operator: its type, numbers of sites and nodes, root and largest bond
dimension.
"""
Base.show(io::IO, H::AbstractLFTNO) =
    print(io, nameof(typeof(H)), " with ", numsites(H), " sites on ", length(H.graph.nodes),
          " nodes, root ", H.root, ", maxlinkdim = ", maxlinkdim(H))

#################################################################################
