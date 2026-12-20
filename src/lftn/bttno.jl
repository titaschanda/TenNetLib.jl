#################################################################################

"""
    struct BTTNO{T} <: AbstractLFTNO{T}
        sites::Vector{Index{T}}
        graph::Graph{LFTNNode}
        tensors::Dict{LFTNNode, ITensor}
        nodesites::Dict{LFTNNode, Vector{Int}}
        root::LFTNNode
        numlayers::Int
    end

    function BTTNO(os::OpStrings, psi::BTTN;
                   cutoff::Float64 = Float64_threshold(),
                   maxdim::Int = typemax(Int))
    function BTTNO(os::OpStrings, sites::Vector{Index{T}};
                   cutoff::Float64 = Float64_threshold(),
                   maxdim::Int = typemax(Int)) where T

Binary tree tensor network operator (BTTNO): the operator `os` as a binary tree tensor network
with the structure of the `BTTN` `psi`. The second form uses the structure of
`random_bttn(sites)`, i.e., `binary_tree_graph(length(sites))`: the structure is fixed by the
number of sites. The root is the top node `(numlayers, 1)`. Apart from that, it is built as
an `LFTNO`.

#### Named arguments and their default values:
 - `cutoff::Float64 = Float64_threshold()`: Cutoff for the SVD of the coefficient
   matrix of each link: the discarded singular values ``\\sigma_k`` satisfy
   ``\\sum_{\\mathrm{discarded}} \\sigma_k^2 \\le \\mathrm{cutoff} \\sum_{\\mathrm{all}} \\sigma_k^2``.
 - `maxdim::Int = typemax(Int)`: Maximum number of singular values kept on each link.

#### Example:
    # os: OpStrings; psi0: a BTTN
    H = BTTNO(os, psi0)
    energy, psi = dmrg1(psi0, H, params)
"""
struct BTTNO{T} <: AbstractLFTNO{T}
    sites::Vector{Index{T}}
    graph::Graph{LFTNNode}
    tensors::Dict{LFTNNode, ITensor}
    nodesites::Dict{LFTNNode, Vector{Int}}
    root::LFTNNode
    numlayers::Int
end

function BTTNO(os::OpStrings, psi::BTTN;
               cutoff::Float64 = Float64_threshold(),
               maxdim::Int = typemax(Int))::BTTNO
    return _bttno(os, siteinds(psi), Base.copy(psi.graph), Base.copy(psi.nodesites),
                  numlayers(psi); cutoff = cutoff, maxdim = maxdim)
end

function BTTNO(os::OpStrings, sites::Vector{Index{T}};
               cutoff::Float64 = Float64_threshold(),
               maxdim::Int = typemax(Int))::BTTNO where T
    graph, site_to_node = binary_tree_graph(length(sites))
    nodesites = Dict{LFTNNode, Vector{Int}}(node => Int[] for node in graph.nodes)
    for n = 1 : length(sites)
        push!(nodesites[site_to_node[n]], n)
    end
    numlayers = _bttn_numlayers("BTTNO", graph, nodesites, length(sites))
    return _bttno(os, sites, graph, nodesites, numlayers; cutoff = cutoff, maxdim = maxdim)
end

function _bttno(os::OpStrings, sites::Vector{Index{T}}, graph::Graph{LFTNNode},
                nodesites::Dict{LFTNNode, Vector{Int}}, numlayers::Int;
                cutoff::Float64, maxdim::Int)::BTTNO{T} where T
    root = (numlayers, 1)
    tensors = _lftno_tensors("BTTNO", os, sites, graph, nodesites, root;
                             cutoff = cutoff, maxdim = maxdim)
    return BTTNO(sites, graph, tensors, nodesites, root, numlayers)
end

#################################################################################

"""
    function Base.copy(H::BTTNO)

Shallow copy of `BTTNO`.
"""
Base.copy(H::BTTNO) = BTTNO(Base.copy(H.sites),
                            Base.copy(H.graph),
                            Base.copy(H.tensors),
                            Base.copy(H.nodesites),
                            H.root,
                            H.numlayers)

#################################################################################

"""
    function numlayers(H::BTTNO)

Returns the number of layers of the `BTTNO`.
"""
numlayers(H::BTTNO) = H.numlayers

#################################################################################
