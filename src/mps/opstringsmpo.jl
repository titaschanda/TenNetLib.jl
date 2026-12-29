#################################################################################

"""
    function ITensorMPS.MPO(os::OpStrings{T1},
                            sites::Vector{Index{T2}};
                            cutoff::Float64 = Float64_threshold(),
                            maxdim::Int = typemax(Int)) where {T1 <: Number, T2}

Returns the `MPO` of the operator `os`, e.g., a Hamiltonian, on the site indices `sites`, as
`MPO(::OpSum, sites)` of ITensorMPS does. The Jordan-Wigner strings of fermionic operators
are added. With QNs, all terms must have the same flux. The links are tagged `"Link,l=n"`.

Each bond carries three kinds of channels: the identity, one channel for the completed terms,
and one for each distinct part of a term that crosses the bond. The channels of the parts
are compressed by SVDs of their coefficient matrices, one per bond and symmetry sector. The
truncation runs over all the sectors of a bond together.

#### Named arguments and their default values:
 - `cutoff::Float64 = Float64_threshold()`: Relative cutoff of the SVD of the coefficient
   matrix of each bond. The smallest singular values ``\\sigma_k`` are discarded as long as
   ``\\sum_{\\mathrm{discarded}} \\sigma_k^2 \\le \\mathrm{cutoff} \\sum_k \\sigma_k^2``.
   Singular values up to ``n \\epsilon \\sigma_{\\max}`` are discarded in any case, even
   with `cutoff = 0`. Here ``n`` is the number of singular values of the bond,
   ``\\sigma_{\\max}`` the largest of them, and ``\\epsilon`` = `Float64_threshold()`.
 - `maxdim::Int = typemax(Int)`: Maximum number of singular values kept on each bond. The
   identity channel and the channel of the completed terms come in addition.

#### Example:
    sites = siteinds("S=1/2", N; conserve_qns = true)

    os = OpStrings()
    for j = 1 : N - 1
        os += 1.0, "Sz" => j, "Sz" => j + 1
        os += 0.5, "S+" => j, "S-" => j + 1
        os += 0.5, "S-" => j, "S+" => j + 1
    end

    H = MPO(os, sites)

    # compressed further, at the price of an approximate Hamiltonian
    H = MPO(os, sites; cutoff = 1e-12)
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
