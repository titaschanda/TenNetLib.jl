
#################################################################################

# Nodes of `sub` in depth-first order from `node`
function _subtree_dfs!(path::Vector{LFTNNode}, graph::LFTNGraph{LFTNNode},
                       sub::Set{LFTNNode}, node::LFTNNode, parent::LFTNNode)::Nothing
    push!(path, node)
    for nextnode in sort(collect(graph[node]))
        nextnode != parent && nextnode in sub &&
            _subtree_dfs!(path, graph, sub, nextnode, node)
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
                     order::Vector{LFTNNode},
                     gate_cutoff::Float64)::Dict{LFTNNode, ITensor}
    pieces = Dict{LFTNNode, ITensor}()
    uplink = Dict{LFTNNode, Index}()
    R = G
    for node in order[1 : end - 1]
        linds = Index[gateinds[node]...]
        for x in keys(parent)
            parent[x] == node && push!(linds, uplink[x])
        end
        U, S, V = svd(R, linds; cutoff = gate_cutoff, lefttags = "Gate")
        pieces[node] = U
        uplink[node] = commonind(U, S)
        R = S * V
    end
    pieces[last(order)] = R
    return pieces
end

#################################################################################

# Applies the gate `o` to `psi` in place
# (`gate_cutoff` is a named argument, so that it is not passed on to the truncation)
function _apply_gate!(psi::AbstractLFTN, o::ITensor;
                      gate_cutoff::Union{Nothing, Real} = nothing,
                      kwargs...)::Nothing

    normalize::Bool = get(kwargs, :normalize, false)
    cutoff::Float64 = get(kwargs, :cutoff, Float64_threshold())
    # A nonpositive state cutoff disables truncation by weight.
    split_cutoff::Float64 = isnothing(gate_cutoff) ?
        clamp(cutoff, 0.0, Float64_threshold()) : Float64(gate_cutoff)
    0 <= split_cutoff < Inf ||
        error("`apply()`: `gate_cutoff` must be finite and nonnegative !!")

    # Sites of the gate: each must appear as `s` and `s'`
    ns = findsites(psi, o)
    if isempty(ns)
        error("`apply()`: The gate does not act on any site of the network !!")
    end
    for i in inds(o)
        if !(plev(i) in (0, 1)) || !(noprime(i) in psi.sites[ns])
            error("`apply()`: The gate has the index $i, which is not a site of the " *
                  "network !!")
        end
    end
    if length(inds(o)) != 2 * length(ns)
        error("`apply()`: Each site of the gate must appear as `s` and `s'` !!")
    end

    _check_qns("apply", hasqns(psi), hasqns(o), "the network and the gate")
    G = o
    gateinds = Dict{LFTNNode, Vector{Index}}()
    for i in inds(o)
        node = sitenode(psi, findfirst(==(noprime(i)), psi.sites))
        push!(get!(gateinds, node, Index[]), i)
    end

    # A gate that changes the QNs also changes the QN index, which fixes the symmetry sector
    if hasqns(psi)
        fl = flux(o)
        if fl != QN()
            qnode = qnnode(psi)
            qold = only(filter(hastags("QN"), inds(psi.tensors[qnode])))
            # The new tensor has zero flux: the charge of an `In` index grows with the flux
            # of the gate, that of an `Out` index falls
            qn = dir(qold) == ITensors.In ? space(qold)[1].first + fl :
                                            space(qold)[1].first - fl
            qnew = Index(qn => 1; tags = "QN", dir = dir(qold))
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
    pieces = _split_gate(G, gateinds, parent, order, split_cutoff)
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
the result as a new network of the same type and structure.

A gate is an `ITensor` with the indices `s'` and `s` of each site it acts on, e.g.,
`op("S+", sites, 2) * op("S-", sites, 6)`. Its sites can be on any nodes. The gate acts on
the smallest subtree that holds all its sites, in three steps:
 1. The orthogonality center moves to the node of the subtree nearest to it.
 2. The gate is split by SVDs into one small tensor on each node of the subtree, as an `MPO`
    is made from a gate. Each node of the subtree is multiplied by its piece.
 3. The subtree is brought back into canonical form by QR decompositions, and its links are
    truncated by SVDs with `cutoff` and `maxdim`.

The rest of the network does not change, apart from the move of the orthogonality center.
If the subtree is a single node, the gate is only multiplied into its tensor: nothing is
split or truncated.

With QNs, a gate that changes the QNs, e.g., `op("S+", sites, 3)`, also changes the QN index
(tagged `"QN"`) that fixes the symmetry sector. Its subtree then also holds the node of that
index.

For fermions, the gates must contain the Jordan-Wigner strings, as for an `MPS` in ITensors:
e.g., `"F"` on the sites between `i` and `j` for the hopping ``c^\\dagger_i c_j``.

#### Named arguments and their default values:
 - `cutoff::Float64 = Float64_threshold()`: Cutoff for truncating the network after each gate.
 - `gate_cutoff::Real = min(cutoff, Float64_threshold())`: Cutoff of the SVDs that split
   each gate into pieces (step 2). It must be finite and nonnegative. For `cutoff <= 0`, the
   default is zero. The bond dimension of the result is still limited by `maxdim`.
 - `maxdim::Int = typemax(Int)`: Maximum bond dimension after SVD truncation.
 - `mindim::Int = 1`: Minimum bond dimension after SVD truncation.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.
 - `normalize::Bool = false`: Whether to normalize the result.

#### Return values:
 - `::AbstractLFTN`: The new network. Its orthogonality center is on the subtree of the last
   gate.

#### Example:
    # one second-order Trotter step of the Heisenberg chain on the network psi
    sites = siteinds(psi)
    N = length(sites)

    gates = ITensor[]
    for j = 1 : N - 1
        h = op("Sz", sites, j) * op("Sz", sites, j + 1) +
            0.5 * op("S+", sites, j) * op("S-", sites, j + 1) +
            0.5 * op("S-", sites, j) * op("S+", sites, j + 1)
        gate = exp(-0.5im * dt * h)
        push!(gates, gate)
    end

    append!(gates, reverse(gates))
    psi = apply(gates, psi; maxdim = 64, cutoff = 1e-12)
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
``H|\\psi\\rangle`` as a new network of the same type. `H` and `psi` must have the same
structure and sites.

The tensors of `psi` and `H` are multiplied node by node, from the leaves to the root of `H`.
The root is the central node of the graph for an `LFTNO`, and the top node `(numlayers, 1)`
for a `BTTNO`. At each node but the root, the product is split into a tensor that stays on
the node and a rest that is passed on to the parent:
 - `alg = "zipup"` splits it by an SVD truncated with `cutoff / 10` and `2 * maxdim`, as
   recommended by ITensorMPS.
 - `alg = "naive"` splits it by an exact QR decomposition. The links then reach the product
   of the bond dimensions of `psi` and `H`, and the cost of a node with `k` links grows as
   that product to the power `k + 1`.

In both cases, a last sweep of SVDs from the root truncates every link with `cutoff` and
`maxdim`.

#### Named arguments and their default values:
 - `alg::String = "zipup"`: `"zipup"` or `"naive"` (see above).
 - `cutoff::Float64 = Float64_threshold()`: Cutoff for SVD truncation.
 - `maxdim::Int = typemax(Int)`: Maximum bond dimension after SVD truncation.
 - `mindim::Int = 1`: Minimum bond dimension after SVD truncation.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.
 - `normalize::Bool = false`: Whether to normalize the result.

#### Return values:
 - `::AbstractLFTN`: ``H|\\psi\\rangle``, a new network of the same type and structure as
   `psi`.

#### Example:
    # psi: a normalized network; H: an LFTNO or a BTTNO with the structure of psi
    Hpsi = apply(H, psi; maxdim = 64, cutoff = 1e-12)

    energy = real(inner(psi, H, psi))
    variance = norm(Hpsi)^2 - energy^2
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
        error("`apply()`: The network and the operator must have the same structure and " *
              "sites !!")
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
