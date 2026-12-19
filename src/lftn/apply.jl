
#################################################################################

# Parent of each node of the connected subtree `sub` of `graph` rooted at `root`, and the
# nodes of `sub`, children first (the root is last)
function _rooted_subtree(graph::Graph{LFTNNode}, sub::Set{LFTNNode},
                         root::LFTNNode)::Tuple{Dict{LFTNNode, LFTNNode}, Vector{LFTNNode}}
    parent = Dict{LFTNNode, LFTNNode}()
    order = LFTNNode[root]
    ii = 1
    while ii <= length(order)
        node = order[ii]
        for x in graph[node]
            if x in sub && x != root && !haskey(parent, x)
                parent[x] = node
                push!(order, x)
            end
        end
        ii += 1
    end
    return parent, reverse(order)
end

#################################################################################

# Nodes of `sub` in depth-first order from `node`
function _subtree_dfs!(path::Vector{LFTNNode}, graph::Graph{LFTNNode}, sub::Set{LFTNNode},
                       node::LFTNNode, parent::LFTNNode)::Nothing
    push!(path, node)
    for nextnode in sort(collect(graph[node]))
        nextnode != parent && nextnode in sub && _subtree_dfs!(path, graph, sub, nextnode, node)
    end
    return nothing
end

#################################################################################

# Children-first order from the depth-first `path` (each node after its subtree)
function _postorder(path::Vector{LFTNNode},
                    parent::Dict{LFTNNode, LFTNNode})::Vector{LFTNNode}
    order = LFTNNode[]
    stack = LFTNNode[]
    for node in path
        while !isempty(stack) && get(parent, node, LFTNNode()) != last(stack)
            push!(order, pop!(stack))
        end
        push!(stack, node)
    end
    while !isempty(stack)
        push!(order, pop!(stack))
    end
    return order
end

#################################################################################

# Brings the nodes `sub` (a connected subtree) of `psi` into canonical form toward `root`,
# with QR decompositions from the leaves of `sub`. Two neighbors may share several indices
# (the links of the network and of an operator): they are merged into one link, tagged as
# the link of the network. Exact. The tensors outside `sub` must be isometries toward `sub`.
function _canonicalize_subtree!(psi::AbstractLFTN, sub::Set{LFTNNode},
                                root::LFTNNode, linktags::Dict{LFTNLink, TagSet})::Nothing
    parent, order = _rooted_subtree(psi.graph, sub, root)
    for node in order[1 : end - 1]
        prt = parent[node]
        A = psi.tensors[node]
        Q, R = qr(A, uniqueinds(A, psi.tensors[prt]); tags = linktags[LFTNLink(node, prt)])
        psi.tensors[node] = Q
        psi.tensors[prt] = psi.tensors[prt] * R
    end
    psi.orthocenter = root
    return nothing
end

#################################################################################

# Truncates every link of `sub` (a connected subtree) by moving the orthogonality center,
# which must be `root`, along a depth-first path through `sub`. Every other tensor must be
# an isometry toward `root`, so that each SVD truncation is the optimal one for its link.
function _truncate_subtree!(psi::AbstractLFTN, sub::Set{LFTNNode}, root::LFTNNode;
                            kwargs...)::Nothing
    path = LFTNNode[]
    _subtree_dfs!(path, psi.graph, sub, root, LFTNNode())
    for ii = 1 : length(path) - 1
        direc = shortest_path(psi.graph, path[ii], path[ii + 1])
        for jj = 1 : length(direc) - 1
            _move_center_to_next!(psi, direc[jj], direc[jj + 1]; kwargs...)
        end
    end
    return nothing
end

#################################################################################

# Link tags of the network, for every link of `sub`
function _subtree_linktags(psi::AbstractLFTN, sub::Set{LFTNNode})::Dict{LFTNLink, TagSet}
    linktags = Dict{LFTNLink, TagSet}()
    for node in sub, x in psi.graph[node]
        x in sub && (linktags[LFTNLink(node, x)] = tags(linkind(psi, node, x)))
    end
    return linktags
end

#################################################################################

# Splits the gate `G` into one tensor on each node of the subtree given by `parent` and
# `order` (children first, the root last), by SVDs from the leaves. `gateinds[node]` are the
# indices of `G` on `node`. Neighboring pieces are joined by an `Index` tagged "Gate". The
# pieces other than that of the root have zero flux.
function _split_gate(G::ITensor, gateinds::Dict{LFTNNode, Vector{Index}},
                     parent::Dict{LFTNNode, LFTNNode},
                     order::Vector{LFTNNode})::Dict{LFTNNode, ITensor}
    pieces = Dict{LFTNNode, ITensor}()
    uplink = Dict{LFTNNode, Index}()
    R = G
    for node in order[1 : end - 1]
        linds = Index[gateinds[node]...]
        for x in keys(parent)
            parent[x] == node && push!(linds, uplink[x])
        end
        U, S, V = svd(R, linds; cutoff = Float64_threshold(), lefttags = "Gate")
        pieces[node] = U
        uplink[node] = commonind(U, S)
        R = S * V
    end
    pieces[last(order)] = R
    return pieces
end

#################################################################################

# Applies the gate `o` to `psi` in place
function _apply_gate!(psi::AbstractLFTN, o::ITensor; kwargs...)::Nothing

    normalize::Bool = get(kwargs, :normalize, false)

    # Sites of the gate: each must appear as `s` and `s'`
    ns = findsites(psi, o)
    if isempty(ns)
        error("`apply()`: The gate does not act on any site of the network !!")
    end
    for i in inds(o)
        if !(plev(i) in (0, 1)) || !(noprime(i) in psi.sites[ns])
            error("`apply()`: The gate has the index $i, which is not a site of the network !!")
        end
    end
    if length(inds(o)) != 2 * length(ns)
        error("`apply()`: Each site of the gate must appear as `s` and `s'` !!")
    end

    # A QN gate on a dense network is made dense
    G = !hasqns(psi) && hasqns(o) ? removeqns(o) : o
    o = G
    gateinds = Dict{LFTNNode, Vector{Index}}()
    for i in inds(o)
        node = sitenode(psi, findfirst(==(noprime(i)), psi.sites))
        push!(get!(gateinds, node, Index[]), i)
    end

    # A gate that changes the QNs also changes the dummy "QN" index which fixes the sector
    if hasqns(psi)
        if !hasqns(o)
            error("`apply()`: The network has QNs but the gate does not !!")
        end
        fl = flux(o)
        if fl != QN()
            qnode = qnnode(psi)
            qold = only(filter(hastags("QN"), inds(psi.tensors[qnode])))
            qnew = Index((space(qold)[1].first + fl) => 1; tags = "QN", dir = dir(qold))
            G = o * onehot(dag(qold) => 1, qnew => 1)
            append!(get!(gateinds, qnode, Index[]), [dag(qold), qnew])
        end
    end

    # The smallest subtree with every node of the gate
    gatenodes = collect(keys(gateinds))
    sub = Set{LFTNNode}(gatenodes)
    for node in gatenodes[2 : end]
        union!(sub, shortest_path(psi.graph, gatenodes[1], node))
    end
    for node in sub
        haskey(gateinds, node) || (gateinds[node] = Index[])
    end

    # Orthogonality center: the node of `sub` nearest to the present one
    oc = orthocenter(psi)
    if hasnode(psi, oc)
        path = shortest_path(psi.graph, oc, first(sub))
        root = path[findfirst(in(sub), path)]
    else
        root = minimum(sub)
    end
    orthogonalize!(psi, root; cutoff = 0.0)

    linktags = _subtree_linktags(psi, sub)
    parent, order = _rooted_subtree(psi.graph, sub, root)
    pieces = _split_gate(G, gateinds, parent, order)
    for node in sub
        T = psi.tensors[node] * pieces[node]
        psi.tensors[node] = replaceprime(T, 1 => 0)
    end

    _canonicalize_subtree!(psi, sub, root, linktags)
    _truncate_subtree!(psi, sub, root; kwargs...)
    normalize && normalize!(psi)
    return nothing
end

#################################################################################

"""
    function ITensors.apply(o::ITensor, psi::AbstractLFTN; kwargs...)
    function ITensors.apply(os::Vector{ITensor}, psi::AbstractLFTN; kwargs...)

Applies the gate `o`, or the gates `os` one after the other, to the network `psi`, and returns
the result as a new network of the same type and structure. As in ITensors, `apply` is the
same function as `product`.

A gate is an `ITensor` with the indices `s'` and `s` of each site it acts on, e.g.,
`op("CX", sites, 2, 6)` or `op("Sz", sites, 1) * op("Sz", sites, 9)`. Its sites can be on any
nodes. The gate is applied to the smallest subtree that holds all its sites:
 1. The orthogonality center is moved to the node of the subtree nearest to it.
 2. The gate is split by SVDs into one small tensor on each node of the subtree, as an `MPO`
    is made from a gate. Each node of the subtree is multiplied by its piece.
 3. The subtree is brought back into canonical form by QR decompositions, and its links are
    truncated by SVDs with `cutoff` and `maxdim`.
The rest of the network is not changed. For sites on one node, this is as cheap as a two-site
update of an `MPS`.

With QNs, a gate that changes the QNs (e.g., `op("S+", sites, 3)`) also changes the dummy
`Index` tagged `"QN"` that fixes the sector of the network: it is applied to the subtree that
also holds the node of that `Index`.

For fermions, the gates must contain the Jordan-Wigner strings (e.g., `"F"` on the sites
between `i` and `j` for the hopping `c†_i c_j`), as for an `MPS` in ITensors.

#### Named arguments and their default values:
 - `cutoff::Float64 = Float64_threshold()`: Cutoff for SVD truncation.
 - `maxdim::Int = typemax(Int)`: Maximum bond dimension after SVD truncation.
 - `mindim::Int = 1`: Minimum bond dimension after SVD truncation.
 - `svd_alg::String = "divide_and_conquer"`.
 - `normalize::Bool = false`: Whether to normalize the result.

#### Return values:
 - `::AbstractLFTN`: The new network. Its orthogonality center is on the last subtree.

#### Example:
    sites = siteinds("S=1/2", 8; conserve_qns = true)
    psi = random_bttn(sites; linkdims = 16, qn = QN("Sz", 0))
    # One step of a Trotter circuit for the Heisenberg chain
    dt = 0.05
    gates = ITensor[]
    for jj = 1 : 7
        hj = op("Sz", sites, jj) * op("Sz", sites, jj + 1) +
             0.5 * op("S+", sites, jj) * op("S-", sites, jj + 1) +
             0.5 * op("S-", sites, jj) * op("S+", sites, jj + 1)
        push!(gates, exp(-im * dt * hj))
    end
    psi = apply(gates, psi; maxdim = 32, cutoff = 1e-10)
"""
function ITensors.product(o::ITensor, psi::AbstractLFTN; kwargs...)::AbstractLFTN
    phi = copy(psi)
    _apply_gate!(phi, o; kwargs...)
    return phi
end

function ITensors.product(os::Vector{ITensor}, psi::AbstractLFTN; kwargs...)::AbstractLFTN
    phi = copy(psi)
    for o in os
        _apply_gate!(phi, o; kwargs...)
    end
    return phi
end

#################################################################################

"""
    function ITensors.apply(H::AbstractLFTNO, psi::AbstractLFTN; kwargs...)

Applies the operator `H` (an `LFTNO` or a `BTTNO`) to the network `psi`, and returns
`H|psi>` as a new network of the same type. `H` and `psi` must have the same structure and
sites. As in ITensors, `apply` is the same function as `product`.

Taking the root of `H` (the central node of the graph for an `LFTNO`, the top node
`(numlayers, 1)` for a `BTTNO`), each tensor of `psi` is multiplied by the tensor of `H` on the
same node, from the leaves to the root. With `alg = "zipup"`, each node is then split from its
parent by an SVD truncated with `cutoff / 10` and `2 * maxdim`, as recommended by ITensorMPS,
and the rest is passed to the parent. With `alg = "naive"`, a QR decomposition is used
instead, which is exact; the links then reach the product of the bond dimensions of `psi` and
`H`, and the cost of a node with `k` links grows as that product to the power `k`. In both cases, a last sweep
of SVDs from the root truncates every link with `cutoff` and `maxdim`.

#### Named arguments and their default values:
 - `alg::String = "zipup"`: `"zipup"` or `"naive"`.
 - `cutoff::Float64 = Float64_threshold()`: Cutoff for SVD truncation.
 - `maxdim::Int = typemax(Int)`: Maximum bond dimension after SVD truncation.
 - `mindim::Int = 1`: Minimum bond dimension after SVD truncation.
 - `svd_alg::String = "divide_and_conquer"`.
 - `normalize::Bool = false`: Whether to normalize the result.

#### Example:
    sites = siteinds("S=1/2", 16; conserve_qns = true)
    psi = random_bttn(sites; linkdims = 16, qn = QN("Sz", 0))
    os = OpStrings()
    for ii = 1 : 15, jj = ii + 1 : 16
        os += 1.0 / (jj - ii)^2, "Sz" => ii, "Sz" => jj
    end
    H = BTTNO(os, psi)
    phi = apply(H, psi; maxdim = 64, cutoff = 1e-12)
    inner(psi, phi) ≈ inner(psi, H, psi) # true
"""
function ITensors.product(H::AbstractLFTNO, psi::AbstractLFTN; kwargs...)::AbstractLFTN

    alg::String = get(kwargs, :alg, "zipup")
    maxdim::Int = get(kwargs, :maxdim, typemax(Int))
    mindim::Int = get(kwargs, :mindim, 1)
    cutoff::Float64 = get(kwargs, :cutoff, Float64_threshold())
    svd_alg::String = get(kwargs, :svd_alg, "divide_and_conquer")
    normalize::Bool = get(kwargs, :normalize, false)

    H = _operator_for("apply", psi, H)
    if siteinds(psi) != siteinds(H) || psi.graph != H.graph || psi.nodesites != H.nodesites
        error("`apply()`: The network and the operator must have the same structure and sites !!")
    end
    if !(alg in ("zipup", "naive"))
        error("`apply()`: Unknown `alg = \"$alg\"`. Use \"zipup\" or \"naive\" !!")
    end

    # As in ITensorMPS, the zip-up truncates less than asked, and the last sweep truncates
    # to `cutoff` and `maxdim`
    zipmaxdim = maxdim > typemax(Int) ÷ 2 ? typemax(Int) : 2 * maxdim

    root = H.root
    phi = copy(psi)
    allnodes = Set{LFTNNode}(phi.graph.nodes)
    linktags = _subtree_linktags(phi, allnodes)

    # Nodes children first, each subtree finished before the next one starts
    parent, _ = _rooted_subtree(phi.graph, allnodes, root)
    order = LFTNNode[]
    _subtree_dfs!(order, phi.graph, allnodes, root, LFTNNode())
    order = _postorder(order, parent)

    # The zip-up moves the orthogonality center of the tensors of `psi` not yet multiplied
    # by `H` to the next node, so that each truncation sees the rest of `psi` orthonormal.
    # The center only moves through such tensors.
    orthogonalize!(phi, alg == "zipup" ? order[1] : root; cutoff = 0.0)
    carry = Dict{LFTNNode, ITensor}()
    for node in order
        if alg == "zipup" && orthocenter(phi) != node
            direc = shortest_path(phi.graph, orthocenter(phi), node)
            for jj = 1 : length(direc) - 1
                _move_center_to_next!(phi, direc[jj], direc[jj + 1]; cutoff = 0.0)
            end
        end
        tens = ITensor[phi.tensors[node], H[node]]
        for x in phi.graph[node]
            get(parent, x, LFTNNode()) == node && push!(tens, carry[x])
        end
        T = replaceprime(ITensors.contract(tens; sequence = _contraction_sequence(tens)),
                         1 => 0)
        if node == root
            phi.tensors[node] = T
            break
        end
        prt = parent[node]
        uplinks = (commonind(phi.tensors[node], phi.tensors[prt]), commonind(H[node], H[prt]))
        uinds = filter(i -> !(i in uplinks), collect(inds(T)))
        ltags = linktags[LFTNLink(node, prt)]
        if alg == "zipup"
            U, S, V = svd(T, uinds; maxdim = zipmaxdim, mindim = mindim,
                          cutoff = cutoff / 10, alg = svd_alg, lefttags = ltags)
            phi.tensors[node] = U
            carry[node] = S * V
        else
            Q, R = qr(T, uinds; tags = ltags)
            phi.tensors[node] = Q
            carry[node] = R
        end
        # The tensors not yet multiplied are now isometries toward the parent
        phi.orthocenter = prt
    end
    phi.orthocenter = root

    _truncate_subtree!(phi, allnodes, root; maxdim = maxdim, mindim = mindim,
                       cutoff = cutoff, svd_alg = svd_alg)
    normalize && normalize!(phi)
    return phi
end

#################################################################################
