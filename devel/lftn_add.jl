#################################################################################
#
# MERGE NOTES (for the merging agent; delete this block when merging)
#
# Target: a new file src/lftn/add.jl, included in src/TenNetLib.jl after "lftn/apply.jl"
# (it uses `_truncate_subtree!` from apply.jl).
#
# Exports: nothing new (`+` and `*` are Base functions, `add!` is already exported).
# Docs: add to the `@docs` block of docs/src/lftn/lftn_struct.md (or a new section
# "Sums of networks"):
#     Base.:+(psi1::AbstractLFTN, psi2::AbstractLFTN, psis::AbstractLFTN...; kwargs...)
#     ITensorMPS.add!(psi::AbstractLFTN, phi::AbstractLFTN, phis::AbstractLFTN...; kwargs...)
#     Base.:*(c::Number, psi::AbstractLFTN)
#
# `psi += phi` needs no method of its own: Julia lowers it to `psi = psi + phi`, which uses
# the default truncation. `add!(psi, phi; maxdim, cutoff)` is the in-place form with
# truncation options.
#
# `*` is needed by `applyH(P::LFTNProjPenalty, ...)` in devel/lftn_applyH.jl.
#
#################################################################################

"""
    function Base.:*(c::Number, psi::AbstractLFTN)
    function Base.:*(psi::AbstractLFTN, c::Number)

Returns the network multiplied by `c`. Only the tensor at the orthogonality center (or at the
smallest node, if there is none) is multiplied.
"""
function Base.:*(c::Number, psi::AbstractLFTN)::AbstractLFTN
    phi = copy(psi)
    node = hasnode(phi, orthocenter(phi)) ? orthocenter(phi) : minimum(phi.graph.nodes)
    phi.tensors[node] = c * phi.tensors[node]
    return phi
end

Base.:*(psi::AbstractLFTN, c::Number)::AbstractLFTN = c * psi

#################################################################################

# Global QN sector of a network with QNs: the QN that its dummy QN index (tagged "QN") puts
# on the network, with the arrow of the index taken into account
function _global_qn(psi::AbstractLFTN)::QN
    qind = only(filter(hastags("QN"), inds(psi[qnnode(psi)])))
    qn = first(space(qind)[1])
    return dir(qind) == ITensors.Out ? qn : QN() - qn
end

#################################################################################

# Moves the dummy QN index of `psi` to `node`. On each link of the path, the QN index is
# combined with the link index on one side and split off on the other. The state, the
# bond dimensions and the orthogonality center do not change.
function _move_qnind!(psi::AbstractLFTN, node::LFTNNode)::Nothing
    qn_node = qnnode(psi)
    (isnothing(qn_node) || qn_node == node) && return nothing

    path = shortest_path(psi.graph, qn_node, node)
    for ii = 1 : length(path) - 1
        A = psi.tensors[path[ii]]
        B = psi.tensors[path[ii+1]]
        qind = only(filter(hastags("QN"), inds(A)))
        lind = commonind(A, B)
        C = combiner(lind, qind; tags = tags(lind))
        psi.tensors[path[ii]] = A * C
        psi.tensors[path[ii+1]] = B * dag(C)
    end
    return nothing
end

#################################################################################

# Gives every link index of `phi` the arrow that the same link has in `ref` (at the same
# node), with a combiner on the link. The state does not change. `directsum` of QN indices
# needs indices with the same arrow.
function _align_link_dirs!(phi::AbstractLFTN, ref::AbstractLFTN)::Nothing
    hasqns(phi) || return nothing
    for node in phi.graph.nodes, x in phi.graph[node]
        node < x || continue
        lind = commonind(phi.tensors[node], phi.tensors[x])
        d = dir(commonind(ref.tensors[node], ref.tensors[x]))
        dir(lind) == d && continue
        C = combiner(lind; dir = d, tags = tags(lind))
        phi.tensors[node] = phi.tensors[node] * C
        phi.tensors[x] = phi.tensors[x] * dag(C)
    end
    return nothing
end

#################################################################################

"""
    function Base.:+(psi1::AbstractLFTN, psi2::AbstractLFTN, psis::AbstractLFTN...;
                     kwargs...)

Returns the sum of the networks, as a network of the type of `psi1` (`LFTN` or `BTTN`). The
networks must have the same structure and the same site indices. With QNs, they must be in
the same global QN sector; otherwise an error is raised.

The tensors of each node are joined in a block-diagonal tensor (direct sum over the links),
which is exact. The result is then orthogonalized toward the central node of the graph with
QR decompositions, and every link is truncated with `cutoff` and `maxdim` by SVDs from there.
The result is not normalized.

`psi += phi` works as well, with the default truncation; [`add!`](@ref
ITensorMPS.add!(psi::AbstractLFTN, phi::AbstractLFTN, phis::AbstractLFTN...; kwargs...)) is
the in-place form that takes the named arguments.

#### Named arguments and their default values:
 - `maxdim::Int = typemax(Int)`: Maximum bond dimension after SVD truncation.
 - `mindim::Int = 1`: Minimum bond dimension after SVD truncation.
 - `cutoff::Float64 = Float64_threshold()`: Cutoff for SVD truncation.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.

#### Example:
    # psi1, psi2: networks with the same structure and sites
    phi = +(psi1, 0.5 * psi2; maxdim = 64, cutoff = 1e-12)
"""
function Base.:+(psi1::AbstractLFTN, psi2::AbstractLFTN, psis::AbstractLFTN...;
                 kwargs...)::AbstractLFTN

    maxdim::Int = get(kwargs, :maxdim, typemax(Int))
    mindim::Int = get(kwargs, :mindim, 1)
    cutoff::Float64 = get(kwargs, :cutoff, Float64_threshold())
    svd_alg::String = get(kwargs, :svd_alg, "divide_and_conquer")

    others = AbstractLFTN[psi2, psis...]
    for psi in others
        if siteinds(psi) != siteinds(psi1) || psi.graph != psi1.graph ||
            psi.nodesites != psi1.nodesites
            error("`+()`: The networks must have the same structure and sites !!")
        end
        if hasqns(psi1) && _global_qn(psi) != _global_qn(psi1)
            error(string("`+()`: The networks are in different global QN sectors ",
                         "($(_global_qn(psi1)) and $(_global_qn(psi))) !!"))
        end
    end

    # The other networks with the QN index of `psi1`, on the same node, and with the arrows
    # of the links of `psi1`
    nets = AbstractLFTN[psi1]
    for psi in others
        phi = copy(psi)
        if hasqns(psi1)
            qn_node = qnnode(psi1)
            qind1 = only(filter(hastags("QN"), inds(psi1[qn_node])))
            _move_qnind!(phi, qn_node)
            qind = only(filter(hastags("QN"), inds(phi[qn_node])))
            if dir(qind) != dir(qind1)
                # The same QN, with the arrow of `qind1`
                C = combiner(qind; dir = dir(qind1), tags = tags(qind))
                phi.tensors[qn_node] = phi[qn_node] * C
                qind = combinedind(C)
            end
            phi.tensors[qn_node] = replaceind(phi[qn_node], qind, qind1)
            _align_link_dirs!(phi, psi1)
        end
        push!(nets, phi)
    end

    # The direct sum of the link indices of all the networks, as seen from the smaller node
    # of each link
    suminds = Dict{Tuple{LFTNNode, LFTNNode}, Index}()
    for node in psi1.graph.nodes, x in psi1.graph[node]
        node < x || continue
        linds = [commonind(net[node], net[x]) for net in nets]
        suminds[(node, x)] = directsum(linds...; tags = tags(linds[1]))
    end

    res = copy(psi1)
    for node in res.graph.nodes
        xs = collect(res.graph[node])
        if isempty(xs)
            # A network of a single node
            res.tensors[node] = sum(net[node] for net in nets)
            continue
        end
        outinds = Index[node < x ? suminds[(node, x)] : dag(suminds[(x, node)]) for x in xs]
        args = [net[node] => Tuple(commonind(net[node], net[x]) for x in xs) for net in nets]
        res.tensors[node] = directsum(outinds, args...; tags = [tags(i) for i in outinds])
    end
    res.orthocenter = LFTNNode()

    # Exact canonical form toward the root, then the truncation of every link from the root
    root = find_eccentric_central_node(res.graph)
    orthogonalize!(res, root; cutoff = 0.0)
    _truncate_subtree!(res, Set{LFTNNode}(res.graph.nodes), root;
                       maxdim = maxdim,
                       mindim = mindim,
                       cutoff = cutoff,
                       svd_alg = svd_alg)
    return res
end

#################################################################################

"""
    function ITensorMPS.add!(psi::AbstractLFTN, phi::AbstractLFTN, phis::AbstractLFTN...;
                             kwargs...)

Replaces `psi` by `psi + phi + ...`, truncated with the named arguments of
[`+`](@ref Base.:+(psi1::AbstractLFTN, psi2::AbstractLFTN, psis::AbstractLFTN...; kwargs...)).
The in-place form of `psi += phi`.

#### Example:
    add!(psi, 0.5 * phi; maxdim = 64, cutoff = 1e-12)
"""
function ITensorMPS.add!(psi::AbstractLFTN, phi::AbstractLFTN, phis::AbstractLFTN...;
                         kwargs...)::AbstractLFTN
    res = +(psi, phi, phis...; kwargs...)
    psi.tensors = res.tensors
    psi.orthocenter = res.orthocenter
    return psi
end

#################################################################################
