#################################################################################

"""
    mutable struct LFTN{T} <: AbstractLFTN{T}
        sites::Vector{Index{T}}
        graph::LFTNGraph{LFTNNode}
        tensors::Dict{LFTNNode, ITensor}
        orthocenter::LFTNNode
        nodesites::Dict{LFTNNode, Vector{Int}}
    end

    function LFTN(sites::Vector{Index{T}}, graph::LFTNGraph{LFTNNode},
                  tensors::Dict{LFTNNode, ITensor}, orthocenter::LFTNNode) where T

Loop-free tensor network (LFTN) on any graph without loops. Each tensor is indexed by a node
`(ll, nn)::LFTNNode`.

 - `sites::Vector{Index}`: Physical site indices.
 - `graph::LFTNGraph{LFTNNode}`: Underlying structure of the network.
 - `tensors::Dict{LFTNNode, ITensor}`: Tensors in the network.
 - `orthocenter::LFTNNode`: Orthogonality center. `LFTNNode()` if there is none.
 - `nodesites::Dict{LFTNNode, Vector{Int}}`: The sites at each node.

The constructor without `nodesites` finds the sites of each node from the tensors, and checks
the structure: a connected graph without loops, whose leaves have sites; a tensor on each node
and exactly one tensor for each site (an `Index` tagged `"Site"`). Each link index must
join exactly two neighbors, with one index per edge. A network with QNs also has one
index tagged `"QN"` to fix the symmetry sector.
"""
mutable struct LFTN{T} <: AbstractLFTN{T}
    sites::Vector{Index{T}}
    graph::LFTNGraph{LFTNNode}
    tensors::Dict{LFTNNode, ITensor}
    orthocenter::LFTNNode
    nodesites::Dict{LFTNNode, Vector{Int}}
end

LFTN(sites::Vector{Index}, graph::LFTNGraph{LFTNNode}, tensors::Dict{LFTNNode, ITensor},
     orthocenter::LFTNNode)::LFTN =
    LFTN(_concrete_inds("LFTN", sites), graph, tensors, orthocenter)

function LFTN(sites::Vector{Index{T}}, graph::LFTNGraph{LFTNNode},
              tensors::Dict{LFTNNode, ITensor}, orthocenter::LFTNNode) where T
    nodesites = _checked_nodesites("LFTN", sites, graph, tensors, orthocenter)
    return LFTN(sites, graph, tensors, orthocenter, nodesites)
end

#################################################################################

# The sites of each node of a network given by its parts, after checking its structure
function _checked_nodesites(fname::String, sites::Vector{<:Index},
                            graph::LFTNGraph{LFTNNode},
                            tensors::Dict{LFTNNode, ITensor},
                            orthocenter::LFTNNode)::Dict{LFTNNode, Vector{Int}}
    if Set(keys(tensors)) != Set(graph.nodes)
        error("`$fname()`: The nodes of the tensors and of `graph` are not the same !!")
    end
    nodesites = _nodesites(sites, graph, tensors, fname)
    site_to_node = Dict{Int, LFTNNode}(n => node for (node, ns) in nodesites for n in ns)
    _check_lftn_structure(fname, sites, graph, site_to_node)

    for node in graph.nodes
        for neighbor in graph[node]
            if length(commoninds(tensors[node], tensors[neighbor])) != 1
                error(string("`$fname()`: The tensors of the neighbors $node and $neighbor ",
                             "do not share exactly one index !!"))
            end
        end
    end
    if orthocenter != LFTNNode() && !(orthocenter in graph.nodes)
        error("`$fname()`: The orthogonality center $orthocenter is not a node of `graph` !!")
    end
    # The QN index, which fixes the symmetry sector. The indices are counted, not the tensors
    # that have one: two on one tensor are an error too
    numqn = sum(t -> count(hastags("QN"), inds(t)), values(tensors); init = 0)
    if numqn != (hasqns(sites) ? 1 : 0)
        error(string("`$fname()`: A network with QNs needs one QN index (tagged \"QN\"), ",
                     "and a network without QNs none !!"))
    end
    return nodesites
end

#################################################################################

"""
    function Base.copy(psi::LFTN)

Shallow copy of `LFTN`.
"""
Base.copy(psi::LFTN) = LFTN(Base.copy(psi.sites),
                            Base.copy(psi.graph),
                            Base.copy(psi.tensors),
                            psi.orthocenter,
                            Base.copy(psi.nodesites))

#################################################################################

function _nodesites(sites::Vector{<:Index}, graph::LFTNGraph{LFTNNode},
                    tensors::Dict{LFTNNode, ITensor},
                    fname::String = "LFTN")::Dict{LFTNNode, Vector{Int}}
    # Checked here, before a repeated site would be reported as missing
    allunique(sites) || error("`$fname()`: The site indices must be distinct !!")
    # Each physical index belongs to one tensor, each link to two neighboring tensors.
    owners = Dict{Index, Vector{LFTNNode}}()
    for node in graph.nodes, i in inds(tensors[node])
        push!(get!(owners, i, LFTNNode[]), node)
    end
    nodesites = Dict{LFTNNode, Vector{Int}}(node => Int[] for node in graph.nodes)
    for n = 1 : length(sites)
        nodes = pop!(owners, sites[n], LFTNNode[])
        isempty(nodes) && error("`$fname()`: No tensor has the site $n !!")
        length(nodes) == 1 || error("`$fname()`: More than one tensor has the site $n !!")
        push!(nodesites[only(nodes)], n)
    end
    for (i, nodes) in owners
        hastags(i, "QN") && continue
        if length(nodes) == 1
            error(string("`$fname()`: The index $i of node $(only(nodes)) is neither a site ",
                         "nor a link (a link joins two neighbors) !!"))
        elseif length(nodes) > 2
            error("`$fname()`: The index $i is shared by more than two tensors !!")
        elseif !isneighbor(graph, nodes[1], nodes[2])
            error(string("`$fname()`: The index $i joins the nodes $(nodes[1]) and ",
                         "$(nodes[2]), which are not neighbors !!"))
        end
    end
    return nodesites
end

#################################################################################

# Dense copy of the network: the QNs of every tensor and site are removed
_dense(psi::AbstractLFTN)::LFTN{Int} =
    LFTN(removeqns.(psi.sites), Base.copy(psi.graph),
         Dict{LFTNNode, ITensor}(x.first => removeqns(x.second) for x in psi.tensors),
         psi.orthocenter, Base.copy(psi.nodesites))

#################################################################################

"""
    function ITensorMPS.siteinds(psi::AbstractLFTN)

Returns the site indices of the network.
"""
ITensorMPS.siteinds(psi::AbstractLFTN) = psi.sites

#################################################################################

"""
    function ITensorMPS.siteind(psi::AbstractLFTN, n::Int)

Returns the `n`th site `Index` of the network.
"""
ITensorMPS.siteind(psi::AbstractLFTN, n::Int) = psi.sites[n]

#################################################################################

"""
    function numsites(psi::AbstractLFTN)
    function Base.length(psi::AbstractLFTN)

Returns the number of physical sites in the network.
"""
numsites(psi::AbstractLFTN) = length(psi.sites)

Base.length(psi::AbstractLFTN) = numsites(psi)

#################################################################################

"""
    function getgraph(psi::AbstractLFTN)

Returns a shallow copy of the graph of the network.
"""
getgraph(psi::AbstractLFTN) = copy(psi.graph)

#################################################################################

"""
    function Base.getindex(psi::AbstractLFTN, node::LFTNNode)
    function Base.getindex(psi::AbstractLFTN, ll::Int, nn::Int)

Returns the tensor at the `node::LFTNNode` = `(ll, nn)`.
"""
Base.getindex(psi::AbstractLFTN, node::LFTNNode) = Base.getindex(psi.tensors, node)
Base.getindex(psi::AbstractLFTN, ll::Int, nn::Int) = Base.getindex(psi, (ll, nn))

#################################################################################

"""
    function Base.setindex!(psi::AbstractLFTN, tensor::ITensor, node::LFTNNode)
    function Base.setindex!(psi::AbstractLFTN, tensor::ITensor, ll::Int, nn::Int)

Sets the tensor at the `node::LFTNNode` = `(ll, nn)`. If the `node` is not the orthogonality
center, the orthogonality center is set to `LFTNNode()`.
"""
function Base.setindex!(psi::AbstractLFTN, tensor::ITensor, node::LFTNNode)
    Base.setindex!(psi.tensors, tensor, node)
    if orthocenter(psi) != node
        psi.orthocenter = LFTNNode()
    end
end

Base.setindex!(psi::AbstractLFTN, tensor::ITensor, ll::Int, nn::Int) =
    Base.setindex!(psi, tensor, (ll, nn))

#################################################################################

"""
    function orthocenter(psi::AbstractLFTN)

Returns the orthogonality center of the network.
"""
orthocenter(psi::AbstractLFTN) = psi.orthocenter

#################################################################################

"""
    function hasnode(psi::AbstractLFTN, node::LFTNNode)

Checks whether `node` is a node of the network.
"""
hasnode(psi::AbstractLFTN, node::LFTNNode)::Bool = hasnode(psi.graph, node)

#################################################################################

"""
    function isneighbor(psi::AbstractLFTN, node1::LFTNNode, node2::LFTNNode)

Checks whether `node1` and `node2` are neighboring nodes in the network.
"""
isneighbor(psi::AbstractLFTN, node1::LFTNNode, node2::LFTNNode)::Bool =
    isneighbor(psi.graph, node1, node2)

#################################################################################

"""
    function ITensorMPS.findsite(psi::AbstractLFTN, is)

Returns the first site whose index is among the indices of `is` (an `Index`, an `ITensor`,
or a collection of them).
"""
ITensorMPS.findsite(psi::AbstractLFTN, is) = findfirst(hascommoninds(is), psi.sites)

"""
    function ITensorMPS.findsites(psi::AbstractLFTN, is)

Returns the sites whose indices are among the indices of `is` (an `Index`, an `ITensor`,
or a collection of them).
"""
ITensorMPS.findsites(psi::AbstractLFTN, is) = findall(hascommoninds(is), psi.sites)

#################################################################################

"""
    function findnode(psi::AbstractLFTN, is)

Returns the first node whose tensor shares an index with `is` (an `Index`, an `ITensor`,
or a collection of them).
"""
findnode(psi::AbstractLFTN, is) = findfirst(hascommoninds(is), psi.tensors)

"""
    function findnodes(psi::AbstractLFTN, is)

Returns the nodes whose tensors share an index with `is` (an `Index`, an `ITensor`, or a
collection of them).
"""
findnodes(psi::AbstractLFTN, is) = findall(hascommoninds(is), psi.tensors)

#################################################################################

"""
    function sitenode(psi::AbstractLFTN, n::Int)

Returns the node that holds the site `n`.
"""
sitenode(psi::AbstractLFTN, n::Int) = findfirst(x -> n in x, psi.nodesites)

"""
    function sitenodes(psi::AbstractLFTN, ns)

Returns the nodes that hold the sites `ns` (a collection of `Int`s).
"""
sitenodes(psi::AbstractLFTN, ns) = map(x -> sitenode(psi, x), ns)

#################################################################################

"""
    function nodesites(psi::AbstractLFTN, node::LFTNNode)

Returns the sites held by `node`.
"""
nodesites(psi::AbstractLFTN, node::LFTNNode)::Vector{Int} = copy(psi.nodesites[node])

#################################################################################

"""
    function ITensorMPS.linkind(psi::AbstractLFTN, node1::LFTNNode, node2::LFTNNode)

Returns the link `Index` between the neighboring nodes `node1` and `node2`.
"""
function ITensorMPS.linkind(psi::AbstractLFTN, node1::LFTNNode, node2::LFTNNode)
    if !isneighbor(psi, node1, node2)
        error("`linkind()`: Nodes $node1 and $node2 are not neighbors !!")
    end
    return commonind(psi[node1], psi[node2])
end

#################################################################################

"""
    function ITensorMPS.maxlinkdim(psi::AbstractLFTN)

Returns the largest bond dimension of the network.
"""
function ITensorMPS.maxlinkdim(psi::AbstractLFTN)
    # The links are found by their connections, not by their tags
    md = 1
    for node in psi.graph.nodes, x in psi.graph[node]
        node < x && (md = max(md, dim(linkind(psi, node, x))))
    end
    return md
end

#################################################################################

"""
    function LinearAlgebra.normalize!(psi::AbstractLFTN)

Normalizes the network. The network must have an orthogonality center.
"""
function LinearAlgebra.normalize!(psi::AbstractLFTN)
    oc = orthocenter(psi)
    if !hasnode(psi, oc)
        error("`normalize!()`: The network does not have an orthogonality center !!")
    end
    # A new tensor, not the old one scaled in place: copies of the network share its tensors
    psi.tensors[oc] = psi[oc] / norm(psi[oc])
    return psi
end

#################################################################################

"""
    function ITensors.inner(y::AbstractLFTN, x::AbstractLFTN)

Returns the overlap ``\\langle y|x\\rangle``. The networks must have the same structure and
site indices. Networks in different symmetry sectors have zero overlap.
"""
function ITensors.inner(y::AbstractLFTN, x::AbstractLFTN)::Number
    if siteinds(x) != siteinds(y) || x.graph != y.graph || x.nodesites != y.nodesites
        error("`inner()`: The networks must have the same structure and sites !!")
    end

    ybra = _bra_network("inner", y, x)
    isnothing(ybra) && return zero(promote_type(eltype(x[qnnode(x)]), eltype(y[qnnode(y)])))
    bra = Dict{LFTNNode, ITensor}()
    for (node, T) in ybra.tensors
        bra[node] = dag(prime(T, filter(i -> !hastags(i, "QN") && !(i in y.sites), inds(T))))
    end

    parent, order = _rooted_graph(x.graph, minimum(x.graph.nodes))
    envs = Dict{LFTNNode, ITensor}()
    for node in order
        tens = ITensor[x[node], bra[node]]
        for c in x.graph[node]
            get(parent, c, nothing) == node && push!(tens, envs[c])
        end
        envs[node] = ITensors.contract(tens; sequence = _contraction_sequence(tens))
    end
    return scalar(envs[last(order)])
end

#################################################################################

"""
    function LinearAlgebra.norm(psi::AbstractLFTN)

Returns the norm of the network: that of the tensor at the orthogonality center, or
``\\sqrt{\\langle\\psi|\\psi\\rangle}`` if there is none.
"""
function LinearAlgebra.norm(psi::AbstractLFTN)::Float64
    hasnode(psi, orthocenter(psi)) && return norm(psi[orthocenter(psi)])
    return sqrt(abs(inner(psi, psi)))
end

#################################################################################

"""
    function ITensors.hasqns(psi::AbstractLFTN)

Checks whether the network has QNs.
"""
ITensors.hasqns(psi::AbstractLFTN) = hasqns(psi.sites)

#################################################################################

"""
    function qnnode(psi::AbstractLFTN)

Returns the node that holds the QN index, the `Index` tagged `"QN"` that fixes the symmetry
sector.
Returns `nothing` if the network does not have QNs.
"""
qnnode(psi::AbstractLFTN{QNBlocks}) = findfirst(hastags("QN"), psi.tensors)

qnnode(psi::AbstractLFTN{Int}) = nothing

#################################################################################

"""
    function move_qnnode!(psi::AbstractLFTN, node::LFTNNode)

Moves the QN index (tagged `"QN"`), which fixes the symmetry sector of the network, to
`node`, so that `qnnode(psi) == node` afterwards. On each link of the path, the QN index is
merged into the link index on one side and split off on the other, so the state, the bond
dimensions, the canonical form and the orthogonality center do not change; only the link
indices of the path are replaced (with the same tags). Raises an error for a network without
QNs.

To move the QN index of the network inside a `StateEnvs`, use
[`move_qnnode!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, node::LFTNNode)`](@ref), which also
discards the environments that change.

#### Example:
    move_qnnode!(psi, (2, 1))
    qnnode(psi) == (2, 1)
"""
function move_qnnode!(psi::AbstractLFTN, node::LFTNNode)::AbstractLFTN
    if !hasqns(psi)
        error("`move_qnnode!()`: The network does not have QNs !!")
    end
    if !hasnode(psi, node)
        error("`move_qnnode!()`: Node $node is not in the network !!")
    end

    qn_node = qnnode(psi)
    qn_node == node && return psi

    path = shortest_path(psi.graph, qn_node, node)
    for ii = 1 : length(path) - 1
        A = psi.tensors[path[ii]]
        B = psi.tensors[path[ii+1]]
        qind = only(filter(hastags("QN"), inds(A)))
        lind = commonind(A, B)
        C = combiner(lind, qind; tags = tags(lind))
        psi.tensors[path[ii]] = A * C
        # B * dag(C) would contract only part of the combiner, which ITensors does not allow.
        # With the dim-1 identity onehot(dag(qind) => 1) * onehot(qind => 1), the combiner is
        # contracted fully and `qind` is left free on B; the flux does not change.
        psi.tensors[path[ii+1]] = ((B * onehot(dag(qind) => 1)) * dag(C)) * onehot(qind => 1)
    end
    return psi
end

#################################################################################

"""
    function _move_center_to_next!(psi::AbstractLFTN, node1::LFTNNode,
                                   node2::LFTNNode;
                                   kwargs...)

Internal function that moves the orthogonality center from `node1` to the neighboring
`node2`. `node1` must be the orthogonality center unless `ignore_orthocenter = true`.
Does not normalize.

#### Named arguments and their default values:
 - `ignore_orthocenter::Bool = false`: If `true`, `node1` need not be the orthogonality
   center.
 - `maxdim::Int = typemax(Int)`: Maximum bond dimension after SVD truncation.
 - `mindim::Int = 1`: Minimum bond dimension after SVD truncation.
 - `cutoff::Float64 = Float64_threshold()`: Cutoff for SVD truncation.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.

A QR decomposition is used if `cutoff <= 0` and the bond is not larger than `maxdim`.
Returns the truncation error, `0.0` with QR.
"""
function _move_center_to_next!(psi::AbstractLFTN, node1::LFTNNode, node2::LFTNNode;
                               kwargs...)::Float64

    ignoreOC::Bool = get(kwargs, :ignore_orthocenter, false)

    if !hasnode(psi, node1) || !hasnode(psi, node2)
        error("`_move_center_to_next!()`: Input position is ill-defined !!")
    end
    if orthocenter(psi) != node1 && !ignoreOC
        error(string("`_move_center_to_next!()`: `orthocenter` does not match with the ",
                     "input `node1 = $node1` !!"))
    end
    if !isneighbor(psi, node1, node2)
        error("`_move_center_to_next!()`: Input nodes are not neighbors !!")
    end

    maxdim::Int = get(kwargs, :maxdim, typemax(Int))
    mindim::Int = get(kwargs, :mindim, 1)
    cutoff::Float64 = get(kwargs, :cutoff, Float64_threshold())
    svd_alg::String = get(kwargs, :svd_alg, "divide_and_conquer")

    A = psi[node1]
    B = psi[node2]
    comind = commonind(A, B)
    uinds = uniqueinds(A, B)
    tag = tags(comind)

    truncerr = 0.0
    if cutoff > 0.0 || dim(comind) > maxdim
        U, S, V, spec = svd(A, uinds;
                            maxdim = maxdim,
                            mindim = mindim,
                            cutoff = cutoff,
                            alg = svd_alg,
                            lefttags = tag)
        psi[node1] = U
        psi[node2] *= S*V
        truncerr = spec.truncerr
    else
        U, V = qr(A, uinds,
                  tags = tag)
        psi[node1] = U
        psi[node2] *= V
    end

    psi.orthocenter = node2
    return truncerr
end

#################################################################################

"""
    function ITensorMPS.orthogonalize!(psi::AbstractLFTN, node::LFTNNode; kwargs...)

Moves the orthogonality center of the network to `node`. If the network does not have an
orthogonality center, or if `full = true`, every tensor is orthogonalized from scratch.

#### Named arguments and their default values:
 - `full::Bool = false`: Whether to orthogonalize every tensor from scratch.
 - `normalize::Bool = false`: Whether to normalize afterwards.
 - `maxdim::Int = typemax(Int)`: Maximum bond dimension after SVD truncation.
 - `mindim::Int = 1`: Minimum bond dimension after SVD truncation.
 - `cutoff::Float64 = Float64_threshold()`: Cutoff for SVD truncation.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.

A QR decomposition is used at a bond if `cutoff <= 0` and the bond is not larger than
`maxdim`.
"""
function ITensorMPS.orthogonalize!(psi::AbstractLFTN, node::LFTNNode; kwargs...)
    _orthogonalize!(psi, node; kwargs...)
    return psi
end

# `orthogonalize!` that returns the largest truncation error of the links on the way
function _orthogonalize!(psi::AbstractLFTN, node::LFTNNode; kwargs...)::Float64
    if !hasnode(psi, node)
        error("`orthogonalize!()`: Node $node is not in the network !!")
    end

    full::Bool = get(kwargs, :full, false)
    normalize::Bool = get(kwargs, :normalize, false)

    truncerr = 0.0
    if full || !hasnode(psi, orthocenter(psi))
        bfs_path = nodes_from_bfs(psi.graph, node; reverse = true)
        for ii = 1 : length(bfs_path)-1
            nextnode = nextnode_in_path(psi.graph, bfs_path[ii], node)
            err = _move_center_to_next!(psi, bfs_path[ii], nextnode;
                                        ignore_orthocenter = true, kwargs...)
            truncerr = max(err, truncerr)
        end
        psi.orthocenter = node
    elseif node != orthocenter(psi)
        direc = shortest_path(psi.graph, orthocenter(psi), node)
        for ii = 1 : length(direc) - 1
            err = _move_center_to_next!(psi, direc[ii], direc[ii+1]; kwargs...)
            truncerr = max(err, truncerr)
        end
    end

    normalize && normalize!(psi)
    return truncerr
end

#################################################################################

"""
    function Base.show(io::IO, psi::AbstractLFTN)

Prints a summary of the network: its type, numbers of sites and nodes, largest bond
dimension, orthogonality center and symmetry sector, and, in the REPL, the sites of each
node when there are at most 20 nodes.
"""
function Base.show(io::IO, psi::AbstractLFTN)
    print(io, nameof(typeof(psi)), " with ", numsites(psi), " sites on ",
          length(psi.graph.nodes), " nodes, maxlinkdim = ", maxlinkdim(psi))
end

function Base.show(io::IO, ::MIME"text/plain", psi::AbstractLFTN)
    show(io, psi)
    oc = orthocenter(psi)
    print(io, "\n  orthogonality center: ", hasnode(psi, oc) ? oc : "none")
    if hasqns(psi)
        print(io, "\n  symmetry sector: ", _global_qn(psi), " (on node ", qnnode(psi), ")")
    end
    if length(psi.graph.nodes) <= 20
        print(io, "\n  sites of each node:")
        for node in sort(collect(psi.graph.nodes))
            ns = psi.nodesites[node]
            print(io, "\n    ", node, " => ", isempty(ns) ? "no site" : join(ns, ", "))
        end
    end
end

#################################################################################
