#################################################################################

"""
    struct BTTNO{T} <: AbstractLFTNO{T}
        sites::Vector{Index{T}}
        graph::LFTNGraph{LFTNNode}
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

Binary tree tensor network operator (BTTNO): the operator `os`, e.g., a Hamiltonian, as a
tensor network on a binary tree. The first form takes the structure of the `BTTN` `psi`. The
second form takes the structure of [`binary_tree_graph`](@ref) for `length(sites)` sites.

It is built as an [`LFTNO`](@ref), with the top node `(numlayers, 1)` as the root. As for an
`LFTNO`, the Jordan-Wigner strings of fermionic operators are added, and with QNs, every
term must have zero flux.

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
    # os: the Heisenberg chain of 16 sites, as an OpStrings
    sites = siteinds("S=1/2", 16; conserve_qns = true)
    psi0 = random_bttn(sites; linkdims = 32, qn = QN("Sz", 0))
    H = BTTNO(os, psi0)

    energy, psi = dmrg1(psi0, H, params)
"""
struct BTTNO{T} <: AbstractLFTNO{T}
    sites::Vector{Index{T}}
    graph::LFTNGraph{LFTNNode}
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

function _bttno(os::OpStrings, sites::Vector{Index{T}}, graph::LFTNGraph{LFTNNode},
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

Returns a shallow copy of the `BTTNO`.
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
