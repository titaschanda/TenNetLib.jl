#################################################################################

"""
    function ITensorMPS.MPO(os::OpStrings{T1},
                            sites::Vector{Index{T2}};
                            cutoff::Float64 = Float64_threshold(),
                            maxdim::Int = typemax(Int)) where {T1 <: Number, T2}

Creates an `MPO` from `os::OpStrings`, as `MPO(::OpSum, sites)` of ITensorMPS does. Each
bond carries three kinds of channels: the identity, one channel for the completed terms, and
one for each distinct part of a term that crosses the bond. The channels of the parts are
compressed by one SVD of their coefficient matrix per bond and symmetry sector. The links are
tagged `"Link,l=n"`. With QNs, all terms must have the same flux.

#### Named arguments and their default values:
 - `cutoff::Float64 = Float64_threshold()`: Cutoff for the SVD of the coefficient matrix of
   each bond: the discarded singular values ``\\sigma_k`` satisfy
   ``\\sum_{\\mathrm{discarded}} \\sigma_k^2 \\le \\mathrm{cutoff} \\sum_{\\mathrm{all}} \\sigma_k^2``.
 - `maxdim::Int = typemax(Int)`: Maximum number of singular values kept on each bond.

#### Example:
    sites = siteinds("S=1/2", N; conserve_qns = true)
    H = MPO(os, sites)
    H = MPO(os, sites; cutoff = 1e-12)   # compressed further
"""
function ITensorMPS.MPO(os::OpStrings{T1},
                        sites::Vector{Index{T2}};
                        cutoff::Float64 = Float64_threshold(),
                        maxdim::Int = typemax(Int)
                        )::MPO where {T1 <: Number, T2}

    numsites = length(sites)
    graph = LFTNGraph{Int}()
    for n = 1 : numsites
        addnode!(graph, n)
    end
    for n = 2 : numsites
        addedge!(graph, n - 1, n)
    end
    nodesites = Dict{Int, Vector{Int}}(n => [n] for n = 1 : numsites)

    # Root on site 1: site `n` holds the link to `n + 1` with an outgoing arrow, as in
    # ITensorMPS
    tensors = _lftn_operator("MPO", os, sites, graph, nodesites, 1, n -> "Link,l=$(n-1)";
                             cutoff = cutoff, maxdim = maxdim)
    return MPO([tensors[n] for n = 1 : numsites])
end

#################################################################################
