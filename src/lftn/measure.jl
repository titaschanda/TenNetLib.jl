
#################################################################################

"""
    function measure(::Type{T} = ComplexF64, psi::AbstractLFTN, opten::ITensor)

Returns the expectation value of the single-site operator `opten` in the network `psi`,
which need not be normalized. Moves the orthogonality center of `psi` to the node of the site
of `opten`.

The value is a `ComplexF64`. With `T = Float64`, its real part is returned, with a warning
if the imaginary part is larger than `100 * Float64_threshold()`.
"""
function measure(::Type{T}, psi::AbstractLFTN,
                 opten::ITensor)::T where T <: Union{ComplexF64, Float64}
    pos = findsite(psi, opten)
    pass = !isnothing(pos) &&
        hasind(opten, siteind(psi, pos)) &&
        hasind(opten, siteind(psi, pos)') &&
        ndims(opten) == 2
    if !pass
        error("`measure()`: Error in operator tensors !!")
    end
    removeqn = !hasqns(opten) && hasqns(psi) ? true : false
    conditional_removeqns(A) = removeqn && hasqns(A) ? removeqns(A) : A
    # An operator with QNs on a network without QNs
    hasqns(opten) && !hasqns(psi) && (opten = removeqns(opten))

    node = sitenode(psi, pos)
    orthogonalize!(psi, node; normalize = false, cutoff = 0.0)
    ket = conditional_removeqns(psi[node])
    ind = commonind(ket, opten)
    bra = dag(prime(ket, ind))
    val = complex(scalar(bra * opten * ket)) / norm(ket)^2

    if T <: Complex
        return val
    else
        if abs(imag(val)) > 100 * Float64_threshold()
            @warn "`measure(::Float64)`: Got complex number with |imaginary part| > " *
                  "$(100 * Float64_threshold())."
        end
        return real(val)
    end
end

measure(psi::AbstractLFTN, opten::ITensor) = measure(ComplexF64, psi, opten)

#################################################################################

"""
    function measure(::Type{T} = ComplexF64, psi::AbstractLFTN, opstr::String,
                     pos::Int)

Returns the expectation value of the operator named `opstr` on the site `pos` of the
network `psi`, which need not be normalized. Moves the orthogonality center of `psi` to the
node of the site `pos`.

The value is a `ComplexF64`. With `T = Float64`, its real part is returned, with a warning
if the imaginary part is larger than `100 * Float64_threshold()`.
"""
measure(::Type{T}, psi::AbstractLFTN, opstr::String,
        pos::Int) where T <: Union{ComplexF64, Float64} =
            measure(T, psi, op(opstr, siteind(psi, pos)))

measure(psi::AbstractLFTN, opstr::String, pos::Int) =
    measure(ComplexF64, psi, opstr, pos)

#################################################################################

"""
    function measure(::Type{T} = ComplexF64, psi::AbstractLFTN, opstr::String;
                     sites = 1 : numsites(psi))

Returns the expectation values of the operator named `opstr` on every site of the network
`psi`, or on the given `sites`, e.g., `sites = [1, 2, 3]`. The network need not be
normalized. Moves the orthogonality center of `psi`.

The values are `ComplexF64`. With `T = Float64`, their real parts are returned, with a
warning if an imaginary part is larger than `100 * Float64_threshold()`.
"""
function measure(::Type{T}, psi::AbstractLFTN, opstr::String;
                 kwargs...) where T <: Union{ComplexF64, Float64}
    _check_known_options("measure", kwargs, (:sites,))
    N = numsites(psi)
    sites = get(kwargs, :sites, 1:N)
    return map(pos -> measure(T, psi, opstr, pos), sites)
end

measure(psi::AbstractLFTN, opstr::String; kwargs...) =
    measure(ComplexF64, psi, opstr; kwargs...)

#################################################################################

"""
    function measure(::Type{T} = ComplexF64, psi::AbstractLFTN,
                     optens::Vector{ITensor})

Returns the expectation value ``\\langle\\psi|O_1 O_2 \\cdots|\\psi\\rangle`` of the product
of the single-site operators `optens` in the network `psi`, which need not be normalized.
Moves the orthogonality center of `psi`. Operators on the same site are multiplied in the
given order. No Jordan-Wigner strings are added: for fermionic operators, use the method
with `oppairs`.

The value is a `ComplexF64`. With `T = Float64`, its real part is returned, with a warning
if the imaginary part is larger than `100 * Float64_threshold()`.
"""
function measure(::Type{T}, psi::AbstractLFTN,
                 optens::Vector{ITensor})::T where T <: Union{ComplexF64, Float64}

    isempty(optens) && error("`measure()`: No operators are given !!")
    opnodes = Set{LFTNNode}()
    for o in optens
        node = findnode(psi, o)
        isnothing(node) && error("`measure()`: Error in operator tensors !!")
        push!(opnodes, node)
    end

    oc = find_eccentric_central_node(psi.graph, opnodes)
    orthogonalize!(psi, oc; normalize = false, cutoff = 0.0)

    # Dense operators on a network with QNs: measure a dense copy of the network
    p = hasqns(psi) && any(o -> !hasqns(o), optens) ? _dense(psi) : psi
    optens = hasqns(p) ? optens : ITensor[removeqns(o) for o in optens]

    lnt = _LinkTensors(p, optens)
    phi = p[oc]
    val = complex(scalar(product(lnt, p, phi) * dag(phi))) / norm(phi)^2

    if T <: Complex
        return val
    else
        if abs(imag(val)) > 100 * Float64_threshold()
            @warn "`measure(::Float64)`: Got complex number with |imaginary part| > " *
                  "$(100 * Float64_threshold())."
        end
        return real(val)
    end
end

measure(psi::AbstractLFTN, optens::Vector{ITensor}) = measure(ComplexF64, psi, optens)

#################################################################################

"""
    function measure(::Type{T} = ComplexF64, psi::AbstractLFTN,
                     oppairs::Vector{Pair{String, Int}};
                     isfermions::Bool = true)

Returns the expectation value of a product of operators in the network `psi`, which need not
be normalized. Moves the orthogonality center of `psi`. `oppairs` holds the operators as
pairs of an operator name and a site: for example,
``\\langle\\psi| O_i O_j O_k \\cdots |\\psi\\rangle`` is given by
`oppairs = ["O" => i, "O" => j, "O" => k, ...]`. With `isfermions = true` (the default),
the Jordan-Wigner strings of the fermionic operators are added.

The value is a `ComplexF64`. With `T = Float64`, its real part is returned, with a warning
if the imaginary part is larger than `100 * Float64_threshold()`.

#### Example:
    # spins 1/2 (sites "S=1/2")
    zz = measure(Float64, psi, ["Sz" => 1, "Sz" => 7])

    # electrons (sites "Electron"): the Jordan-Wigner strings are added
    hop = measure(psi, ["Cdagup" => 2, "Cup" => 9])
"""
function measure(::Type{T}, psi::AbstractLFTN, oppairs::Vector{Pair{String, Int}};
                 isfermions::Bool = true)::T where T <: Union{ComplexF64, Float64}

    isempty(oppairs) && error("`measure()`: No operators are given !!")
    sites = siteinds(psi)
    if isfermions
        perm, oppairs = bosonize(oppairs, sites)
    end

    optens = ITensor[op(x.first, siteind(psi, x.second)) for x in oppairs]
    return isfermions ? perm * measure(T, psi, optens) : measure(T, psi, optens)
end

measure(psi::AbstractLFTN, oppairs::Vector{Pair{String, Int}}; isfermions::Bool = true) =
    measure(ComplexF64, psi, oppairs; isfermions)

#################################################################################

# The links of the network, each once, sorted
function _lftn_links(psi::AbstractLFTN)::Vector{LFTNLink}
    links = LFTNLink[]
    for node in sort(collect(psi.graph.nodes)), x in sort(collect(psi.graph[node]))
        node < x && push!(links, LFTNLink(node, x))
    end
    return links
end

# A link must join two neighboring nodes of the network
function _check_link(fname::String, psi::AbstractLFTN, link::LFTNLink)::Nothing
    for node in (link.first, link.second)
        if node[1] == 0
            error(string("`$fname()`: $node stands for site $(node[2]), not for a node: ",
                         "use the node of the site, `sitenode(psi, $(node[2]))` !!"))
        end
        if !hasnode(psi, node)
            error("`$fname()`: Node $node is not in the network !!")
        end
    end
    if !isneighbor(psi, link.first, link.second)
        error(string("`$fname()`: Nodes $(link.first) and $(link.second) are not neighbors ",
                     "(the neighbors of a node are `getgraph(psi)[node]`) !!"))
    end
    return nothing
end

#################################################################################

function _bond_spectrum(psi::AbstractLFTN, link::LFTNLink,
                        fname::String = "bond_spectrum")::Vector{Float64}

    _check_link(fname, psi, link)
    node, nextnode = link.first, link.second

    # No truncation: zero weights, e.g., the states added by GSE, are kept
    orthogonalize!(psi, node; normalize = false, cutoff = 0.0)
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

    # No truncation: zero weights, e.g., the states added by GSE, are kept
    orthogonalize!(psi, node; normalize = false, cutoff = 0.0)
    U, S, _ = svd(psi[node], uniqueinds(psi[node], psi[nextnode]))
    # The index between U and S, as it appears in U
    u = commonind(U, S)

    # Charge of the QN index, if it is on the side of `node`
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
    function entanglement_entropy(psi::AbstractLFTN, link::LFTNLink)

Returns the von Neumann entropy ``S = -\\sum_k \\lambda_k \\ln \\lambda_k`` of the network
`psi` at `link`. The ``\\lambda_k`` are the eigenvalues of the reduced density matrix of
either side of the link, and the logarithm is natural. If `psi` is not normalized, the
eigenvalues are normalized, with a warning. Moves the orthogonality center of `psi` to
`link.first`.

Cutting the link splits the sites into two parts. `link = LFTNLink(node1, node2)` must join
two neighboring nodes of the network, in either order. The neighbors of `node1`
are `getgraph(psi)[node1]`, and the node of site `n` is `sitenode(psi, n)`. The label
`(0, n)` of a site is not a node: giving it raises an error.

#### Example:
    # psi: a BTTN on binary_tree_graph(16). The node (1, 1) holds the sites 1 and 2,
    # and its parent is (2, 1). The two top nodes are (3, 1) and (3, 2).

    # sites 1 and 2 against the rest
    link = LFTNLink((1, 1), (2, 1))
    S = entanglement_entropy(psi, link)

    # sites 1 to 8 against 9 to 16
    link = LFTNLink((3, 1), (3, 2))
    S = entanglement_entropy(psi, link)

    # the link from the node of site 5 toward the node of site 12
    graph = getgraph(psi)
    node = sitenode(psi, 5)
    target = sitenode(psi, 12)
    toward = nextnode_in_path(graph, node, target)
    link = LFTNLink(node, toward)
    S = entanglement_entropy(psi, link)

    # psi: an LFTN on chain_graph(N). The node (1, j) holds the site j + 1, so this
    # link is the bond between the sites j + 1 and j + 2, as in an MPS
    link = LFTNLink((1, j), (1, j + 1))
    S = entanglement_entropy(psi, link)
"""
function entanglement_entropy(psi::AbstractLFTN, link::LFTNLink)::Float64
    eigs = _bond_spectrum(psi, link, "entanglement_entropy")
    return _entropy(eigs)
end

#################################################################################

"""
    function entanglement_entropy(psi::AbstractLFTN;
                                  links::Union{Nothing, Vector{LFTNLink}} = nothing)

Returns the von Neumann entropies of the network `psi` at all the links, or at the given
`links`. Each entropy is as in
[`entanglement_entropy(psi, link)`](@ref entanglement_entropy(::AbstractLFTN, ::LFTNLink)).
Moves the orthogonality center of `psi`.

#### Return values:
 - `::Dict{LFTNLink, Float64}`: The entropy at each link. A link can be looked up with its
   nodes in either order.

#### Example:
    S = entanglement_entropy(psi)        # every link of the network
    S_top = S[LFTNLink((3, 2), (3, 1))]  # the same as S[LFTNLink((3, 1), (3, 2))]

    links = [LFTNLink((1, 1), (2, 1)), LFTNLink((3, 1), (3, 2))]
    S = entanglement_entropy(psi; links = links)
"""
function entanglement_entropy(psi::AbstractLFTN;
                              links::Union{Nothing, Vector{LFTNLink}} = nothing
                              )::Dict{LFTNLink, Float64}
    links_to_evaluate = isnothing(links) ? _lftn_links(psi) : links
    return Dict{LFTNLink, Float64}(link => entanglement_entropy(psi, link)
                                   for link in links_to_evaluate)
end

#################################################################################

"""
    function bond_spectrum(psi::AbstractLFTN, link::LFTNLink; by_charge::Bool = false)

Returns the eigenvalues ``\\lambda_k`` of the reduced density matrix of the network `psi` cut
at `link`. Moves the orthogonality center of `psi` to `link.first`. `link` must join two
neighboring nodes, as in
[`entanglement_entropy(psi, link)`](@ref entanglement_entropy(::AbstractLFTN, ::LFTNLink)).

With `by_charge = false`, the eigenvalues are returned as a `Vector{Float64}`. With
`by_charge = true`, they are grouped by symmetry sector, as a
`Vector{Pair{QN, Vector{Float64}}}`: each pair holds the total QN of the sites on the side of
`link.first` and the eigenvalues of that sector. So the order of the two nodes matters here.
`by_charge = true` needs a network with QNs.

#### Example:
    # psi: a BTTN on binary_tree_graph(16). The link between the two top nodes
    # (3, 1) and (3, 2) cuts it in halves.
    link = LFTNLink((3, 1), (3, 2))
    spec = bond_spectrum(psi, link)

    # the same spectrum by symmetry sector, labeled by the QN of the sites 1 to 8 ...
    spec = bond_spectrum(psi, link; by_charge = true)

    # ... or by the QN of the sites 9 to 16: the same link, with its nodes swapped
    link_swapped = LFTNLink((3, 2), (3, 1))
    spec = bond_spectrum(psi, link_swapped; by_charge = true)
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

Returns the spectra of the reduced density matrices of the network `psi` cut at all the
links, or at the given `links`, as a `Dict` keyed by the link. Each spectrum is as returned by
[`bond_spectrum(psi, link; by_charge)`](@ref bond_spectrum(::AbstractLFTN, ::LFTNLink)).
Moves the orthogonality center of `psi`.

Without `links`, each link is `LFTNLink(node1, node2)` with `node1 < node2`, so the QN labels
are those of the sites on the side of the smaller node. Give `links` to choose the sides.

#### Example:
    spec = bond_spectrum(psi)  # every link of the network
    spec_top = spec[LFTNLink((3, 1), (3, 2))]

    links = [LFTNLink((3, 2), (3, 1))]
    spec = bond_spectrum(psi; links = links, by_charge = true)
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
