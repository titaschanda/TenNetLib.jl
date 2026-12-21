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

# Global QN sector of a network with QNs: the total charge of the sites, fixed by the dummy
# QN index (tagged "QN"), with the arrow of the index taken into account
function _global_qn(psi::AbstractLFTN)::QN
    qind = only(filter(hastags("QN"), inds(psi[qnnode(psi)])))
    qn = first(space(qind)[1])
    return dir(qind) == ITensors.In ? qn : QN() - qn
end

#################################################################################

# Gives `phi` the dummy QN index of `ref`, on the same node. Both must be in the same global
# QN sector. The state of `phi` does not change.
function _match_qnind!(phi::AbstractLFTN, ref::AbstractLFTN, fname::String = "+")::Nothing
    hasqns(ref) || return nothing
    if _global_qn(phi) != _global_qn(ref)
        error("`$fname()`: The networks are in different global QN sectors !!")
    end
    qn_node = qnnode(ref)
    qind1 = only(filter(hastags("QN"), inds(ref[qn_node])))
    move_qnnode!(phi, qn_node)
    qind = only(filter(hastags("QN"), inds(phi[qn_node])))
    qind == qind1 && dir(qind) == dir(qind1) && return nothing
    if dir(qind) != dir(qind1)
        # The same QN, with the arrow of `qind1`
        C = combiner(qind; dir = dir(qind1), tags = tags(qind))
        phi.tensors[qn_node] = phi[qn_node] * C
        qind = combinedind(C)
    end
    phi.tensors[qn_node] = replaceind(phi[qn_node], qind, qind1)
    return nothing
end

#################################################################################

# `y` with the dummy QN index of `x`, on the same node, for an overlap with `x`; `nothing` if
# the networks are in different QN sectors
function _bra_network(fname::String, y::AbstractLFTN,
                      x::AbstractLFTN)::Union{Nothing, AbstractLFTN}
    _check_same_qns(fname, x, y)
    hasqns(x) || return y
    _global_qn(x) != _global_qn(y) && return nothing
    y = copy(y)
    _match_qnind!(y, x, fname)
    return y
end

#################################################################################

function _check_same_qns(fname::String, x::AbstractLFTN, y::AbstractLFTN)::Nothing
    if hasqns(x) != hasqns(y)
        error("`$fname()`: The networks must both have QNs or both be dense !!")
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

The tensors of each node are joined block-diagonally (a direct sum over the links), which is
exact; every link is then truncated with `maxdim` and `cutoff`. The result is not normalized.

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
        _check_same_qns("+", psi1, psi)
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
            _match_qnind!(phi, psi1)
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

"""
    function Base.:-(psi::AbstractLFTN)
    function Base.:-(psi1::AbstractLFTN, psi2::AbstractLFTN; kwargs...)

Returns `-psi`, or the difference `psi1 - psi2`, as a network of the type of `psi1`, with the
named arguments and the conditions of
[`+`](@ref Base.:+(psi1::AbstractLFTN, psi2::AbstractLFTN, psis::AbstractLFTN...; kwargs...))
(same structure and sites, same global QN sector).

`psi -= phi` works as well, with the default truncation; for the in-place form with
truncation, use `add!(psi, -phi; maxdim, cutoff)`.

#### Example:
    # psi1, psi2: networks with the same structure and sites
    phi = -(psi1, psi2; maxdim = 64, cutoff = 1e-12)
    psi1 -= psi2
"""
Base.:-(psi::AbstractLFTN)::AbstractLFTN = (-1) * psi

Base.:-(psi1::AbstractLFTN, psi2::AbstractLFTN; kwargs...)::AbstractLFTN =
    +(psi1, -psi2; kwargs...)

#################################################################################
