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
                   cutoff::Float64 = 1e-15,
                   maxdim::Int = typemax(Int))
    function BTTNO(os::OpStrings, sites::Vector{Index{T}};
                   cutoff::Float64 = 1e-15,
                   maxdim::Int = typemax(Int)) where T

Binary tree tensor network operator (BTTNO): the operator `os` as a binary tree tensor network
with the structure of the `BTTN` `psi`. The second form uses the structure of
`random_bttn(sites)`, i.e., `binary_tree_graph(length(sites))`: the structure is fixed by the
number of sites. The root is the top node `(numlayers, 1)`. Otherwise it is built as an
`LFTNO`.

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
struct BTTNO{T} <: AbstractLFTNO{T}
    sites::Vector{Index{T}}
    graph::Graph{LFTNNode}
    tensors::Dict{LFTNNode, ITensor}
    nodesites::Dict{LFTNNode, Vector{Int}}
    root::LFTNNode
    numlayers::Int
end

function BTTNO(os::OpStrings, psi::BTTN;
               cutoff::Float64 = 1e-15,
               maxdim::Int = typemax(Int))::BTTNO
    return _bttno(os, siteinds(psi), Base.copy(psi.graph), Base.copy(psi.nodesites),
                  numlayers(psi); cutoff = cutoff, maxdim = maxdim)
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
    Base.copy(H::BTTNO)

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
