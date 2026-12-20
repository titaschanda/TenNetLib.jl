#################################################################################
#
# MERGE NOTES (for the merging agent; delete this block when merging)
#
# Target: src/lftn/measure.jl (after `measure`). Mirrors `entropy` and `bond_spectrum` of
# src/mps/measure.jl, with a link `LFTNLink(node1, node2)` in place of a bond number. Uses
# `_entropy` of src/mps/measure.jl (included before).
#
# The forms for several links return a `Dict` keyed by the link, because the links of a tree
# have no natural order (the MPS forms return a `Vector` in the order of the bonds).
#
# Exports: nothing new (`entropy` and `bond_spectrum` are already exported).
# Docs: add to the `@docs` block of docs/src/lftn/measure.md:
#     entropy(psi::AbstractLFTN, link::LFTNLink)
#     entropy(psi::AbstractLFTN; links::Union{Nothing, Vector{LFTNLink}} = nothing)
#     bond_spectrum(psi::AbstractLFTN, link::LFTNLink; by_charge::Bool = false)
#     bond_spectrum(psi::AbstractLFTN; links::Union{Nothing, Vector{LFTNLink}} = nothing, by_charge::Bool = false)
# CLAUDE.md "Conventions": `entropy` and `bond_spectrum` of loop-free networks also move the
# orthogonality center of the network they are given.
#
# The QN label of `by_charge` (derivation, as it cannot be checked against MPS): for the
# left factor `U` of the SVD at `link.first`, with `u` its index toward S as it appears in U,
# the sum of dir * QN over the other indices of `U` equals `flux(U) - dir(u) * qn(u)` in
# every block. This holds wherever ITensors puts the flux, as `flux(U)` is computed.
# All the tensors of the network have zero flux, so each other link of `link.first`
# contributes the charge of the sites behind it (plus the dummy QN index if it is there), and
# that sum is the charge of the sites on the side of `link.first`, plus the dummy QN index if
# it is on that side, which is then subtracted.
#
#################################################################################

# The links of the network, each once, sorted
function _lftn_links(psi::AbstractLFTN)::Vector{LFTNLink}
    links = LFTNLink[]
    for node in sort(collect(psi.graph.nodes)), x in sort(collect(psi.graph[node]))
        node < x && push!(links, LFTNLink(node, x))
    end
    return links
end

function _check_link(fname::String, psi::AbstractLFTN, link::LFTNLink)::Nothing
    if !hasnode(psi, link.first) || !hasnode(psi, link.second) ||
        !isneighbor(psi, link.first, link.second)
        error("`$fname()`: $(link.first) and $(link.second) are not neighboring nodes !!")
    end
    return nothing
end

#################################################################################

function _bond_spectrum(psi::AbstractLFTN, link::LFTNLink)::Vector{Float64}

    _check_link("bond_spectrum", psi, link)
    node, nextnode = link.first, link.second

    orthogonalize!(psi, node)
    _, _, _, spec = svd(psi[node], uniqueinds(psi[node], psi[nextnode]))

    return spec.eigs
end

function _bond_spectrum_by_charge(psi::AbstractLFTN,
                                  link::LFTNLink)::Vector{Pair{QN, Vector{Float64}}}

    _check_link("bond_spectrum", psi, link)
    if !hasqns(psi)
        error("`bond_spectrum()`: `by_charge` cannot be `true` for a network without QNs !!")
    end
    node, nextnode = link.first, link.second

    orthogonalize!(psi, node)
    U, S, _ = svd(psi[node], uniqueinds(psi[node], psi[nextnode]))
    # The index between U and S, as it appears in U
    u = commonind(U, S)

    # Charge of the dummy QN index, if it is on the side of `node`
    qn_node = qnnode(psi)
    qnshift = QN()
    if qn_node == node || node in shortest_path(psi.graph, qn_node, nextnode)
        qind = only(filter(hastags("QN"), inds(psi[qn_node])))
        qnq = first(space(qind)[1])
        qnshift = dir(qind) == ITensors.Out ? qnq : QN() - qnq
    end

    fluxU = flux(U)
    ret::Vector{Pair{QN, Vector{Float64}}} = []
    for b in nzblocks(S)
        # QN of the sites on the side of `node`
        qnu = first(space(u)[b[1]])
        dirqnu = dir(u) == ITensors.Out ? qnu : QN() - qnu
        push!(ret, (fluxU - dirqnu - qnshift) => diag(S[b]).^2)
    end
    return ret
end

#################################################################################

"""
    function entropy(psi::AbstractLFTN, link::LFTNLink)

Computes the von Neumann entropy ``-\\sum_k \\lambda_k \\ln \\lambda_k`` (natural logarithm) of
the network `psi` at `link`, where ``\\lambda_k`` are the eigenvalues of the reduced density
matrix of either side of the link. Moves the orthogonality center of `psi` to `link.first`.
"""
function entropy(psi::AbstractLFTN, link::LFTNLink)::Float64
    eigs = _bond_spectrum(psi, link)
    return _entropy(eigs)
end

#################################################################################

"""
    function entropy(psi::AbstractLFTN; links::Union{Nothing, Vector{LFTNLink}} = nothing)

Computes the von Neumann entropies (natural logarithm) of the network `psi` at all the links,
or at the links given by `links`. Moves the orthogonality center of `psi`.

#### Return values:
 - `::Dict{LFTNLink, Float64}`: The entropy of each link.
"""
function entropy(psi::AbstractLFTN;
                 links::Union{Nothing, Vector{LFTNLink}} = nothing)::Dict{LFTNLink, Float64}
    links_to_evaluate = isnothing(links) ? _lftn_links(psi) : links
    return Dict{LFTNLink, Float64}(link => entropy(psi, link) for link in links_to_evaluate)
end

#################################################################################

"""
    function bond_spectrum(psi::AbstractLFTN, link::LFTNLink; by_charge::Bool = false)

Computes the eigenvalue spectrum ``\\{ \\lambda_k \\}`` of the reduced density matrix obtained by
cutting the network `psi` at `link`. Moves the orthogonality center of `psi` to `link.first`.

If `by_charge == false`, the function returns the full spectrum as a `Vector{Float64}`.

If `by_charge == true`, the spectrum is grouped into different QN sectors, and the result is
returned as a `Vector{Pair{QN, Vector{Float64}}}`, where each pair contains a QN label and its
associated eigenvalue spectrum. The QN label is the total QN of the sites on the side of
`link.first`.

#### Example:
    # the spectrum between the nodes (1, 1) and (2, 1), by the QN of the sites below (1, 1)
    spec = bond_spectrum(psi, LFTNLink((1, 1), (2, 1)); by_charge = true)
"""
function bond_spectrum(psi::AbstractLFTN, link::LFTNLink; by_charge::Bool = false)
    if by_charge == false
        return _bond_spectrum(psi, link)
    else
        return _bond_spectrum_by_charge(psi, link)
    end
end

#################################################################################

"""
    function bond_spectrum(psi::AbstractLFTN;
                           links::Union{Nothing, Vector{LFTNLink}} = nothing,
                           by_charge::Bool = false)

Computes the eigenvalue spectra ``\\{ \\lambda_k \\}`` of the reduced density matrices obtained by
cutting the network `psi` at all the links, or at the links given by `links`. Moves the
orthogonality center of `psi`.

Returns a `Dict` with the spectrum of each link. The type of the spectra depends on
`by_charge`, as in [`bond_spectrum(psi::AbstractLFTN, link::LFTNLink; by_charge::Bool = false)`](@ref).
Without `links`, each link is `LFTNLink(node1, node2)` with `node1 < node2`, so the QN labels
are those of the sites on the side of the smaller node.
"""
function bond_spectrum(psi::AbstractLFTN;
                       links::Union{Nothing, Vector{LFTNLink}} = nothing,
                       by_charge::Bool = false)
    links_to_evaluate = isnothing(links) ? _lftn_links(psi) : links
    if by_charge == false
        return Dict{LFTNLink, Vector{Float64}}(link => _bond_spectrum(psi, link)
                                               for link in links_to_evaluate)
    else
        return Dict{LFTNLink, Vector{Pair{QN, Vector{Float64}}}}(
            link => _bond_spectrum_by_charge(psi, link) for link in links_to_evaluate)
    end
end

#################################################################################
