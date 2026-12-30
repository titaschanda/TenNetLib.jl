#################################################################################

"""
    struct NetworkDrawing
        svg::String
    end

Drawing of a loop-free network, made by `draw_network`, as an SVG image. Jupyter, Pluto and
VS Code show it as an image. `write("network.svg", drawing)` saves it as an SVG file.
"""
struct NetworkDrawing
    svg::String
end

Base.show(io::IO, ::MIME"image/svg+xml", drawing::NetworkDrawing) = print(io, drawing.svg)

Base.show(io::IO, drawing::NetworkDrawing) =
    print(io, "NetworkDrawing (SVG image of ", length(drawing.svg), " bytes)")

Base.write(io::IO, drawing::NetworkDrawing) = write(io, drawing.svg)

#################################################################################

"""
    function draw_network(psi::AbstractLFTN; kwargs...)
    function draw_network(H::AbstractLFTNO; kwargs...)
    function draw_network(graph::LFTNGraph{LFTNNode}, site_to_node::Dict{Int, LFTNNode};
                          kwargs...)

Returns a drawing of a loop-free network, an operator or a graph, as an SVG image (a
`NetworkDrawing`) that Jupyter, Pluto and VS Code show directly. The drawing shows the nodes
with their labels, the links, and a leg with the site number for each site.

 - A network `psi` has its bond dimension written on each link, and its orthogonality center
   in red.
 - A network with QNs also has a dashed red leg on `qnnode(psi)` for its QN index, the index
   tagged `"QN"` that fixes the symmetry sector. An arrowhead on each link and leg shows the
   direction of its index: it points away from the node in whose tensor the index is `Out`
   (`ITensors.dir`).
 - An operator `H` is drawn with squares and double legs, and its bond dimension on each
   link.
 - A graph is drawn before any network is built on it.

The graphs made by `binary_tree_graph` (also with `topsites`), `chain_graph`, `fork_graph`
and `star_graph` are recognized, even when they are built by hand. They are drawn as in the
figures of the documentation:

 - A binary tree has its sites in one row below its layers.
 - A chain is one row.
 - A fork has its backbone as a column and one arm in each row.
 - A star has its arms around its center.

Any other graph is drawn in the tree layout: `root` on top, each node one row below its
neighbor toward `root`, and the sites in increasing order from left to right as far as the
graph allows. The links and legs never cross.

#### Named arguments and their default values:
 - `layout::Symbol = :auto`: `:auto` uses the layout of the graph functions above when the
   graph is one of theirs, and the tree layout otherwise. `:tree` always uses the tree
   layout.
 - `root::Union{LFTNNode, Nothing} = nothing`: Top node of the tree layout. By default, the
   central node of the graph, `find_eccentric_central_node(graph)`: the node whose largest
   distance to the other nodes is smallest. It is not related to the orthogonality center.
 - `nodelabels::Bool = true`: Whether to write the label `(ll, nn)` in each node. Not for an
   operator, whose squares are too small.
 - `sitelabels::Bool = true`: Whether to write the site number at the end of each leg.
 - `linkdims::Bool = true`: Whether to write the bond dimension on each link. Ignored for a
   graph, which has no bond dimensions.
 - `arrows::Bool = true`: Whether to draw the directions of the indices of a QN-conserving
   network. Ignored for an operator and for a graph, which are drawn without arrows.
 - `scale::Real = 1.0`: Size of the drawing.

#### Return values:
 - `::NetworkDrawing`: The drawing. `write("network.svg", drawing)` saves it as a file.

#### Example:
    sites = siteinds("S=1/2", 12; conserve_qns = true)
    graph, site_to_node = fork_graph([4, 4, 4])
    psi = random_lftn(sites, graph, site_to_node; linkdims = 32, qn = QN("Sz", 0))

    draw_network(psi)

    drawing = draw_network(psi; scale = 0.8)
    write("fork.svg", drawing)
"""
function draw_network(psi::AbstractLFTN; linkdims::Bool = true, arrows::Bool = true,
                      kwargs...)::NetworkDrawing
    dims = linkdims ? _link_labels(psi.graph, (a, b) -> dim(linkind(psi, a, b))) : nothing
    center = hasnode(psi, orthocenter(psi)) ? orthocenter(psi) : nothing
    return _draw_network(psi.graph, psi.nodesites; linklabels = dims, center = center,
                         qnode = qnnode(psi),
                         arrows = arrows && hasqns(psi) ? _index_arrows(psi) : nothing,
                         kwargs...)
end

# `arrows` is accepted for every input, so that the same call draws a network, an operator or
# a graph. An operator is drawn without arrows.
function draw_network(H::AbstractLFTNO; linkdims::Bool = true, arrows::Bool = true,
                      kwargs...)::NetworkDrawing
    dims = linkdims ?
        _link_labels(H.graph, (a, b) -> dim(commonind(H.tensors[a], H.tensors[b]))) : nothing
    return _draw_network(H.graph, H.nodesites; linklabels = dims, operator = true, kwargs...)
end

# A graph has no bond dimensions and no index directions: `linkdims` and `arrows` are ignored
function draw_network(graph::LFTNGraph{LFTNNode}, site_to_node::Dict{Int, LFTNNode};
                      linkdims::Bool = true, arrows::Bool = true, kwargs...)::NetworkDrawing
    if isempty(graph.nodes) || has_cycle(graph) || !_is_connected(graph)
        error("`draw_network()`: The graph is empty, not connected or has loops !!")
    end
    nodesites = Dict{LFTNNode, Vector{Int}}(node => Int[] for node in graph.nodes)
    for (n, node) in site_to_node
        if !hasnode(graph, node)
            error("`draw_network()`: Node $node of site $n is not in the graph !!")
        end
        push!(nodesites[node], n)
    end
    foreach(sort!, values(nodesites))
    return _draw_network(graph, nodesites; kwargs...)
end

#################################################################################

# The directions of the indices of a QN-conserving network: whether the index of each site
# is `Out` in the tensor of its node, the node that each link points to (the index is `In`
# in its tensor), and whether the QN index is `Out`
function _index_arrows(psi::AbstractLFTN)::NamedTuple
    out(ind) = ITensors.dir(ind) == ITensors.Out
    sites = Dict{Int, Bool}(n => out(commonind(psi[node], psi.sites[n]))
                            for (node, ns) in psi.nodesites for n in ns)
    links = Dict{NTuple{2, LFTNNode}, LFTNNode}()
    for node in psi.graph.nodes, x in psi.graph[node]
        node < x && (links[(node, x)] = out(commonind(psi[node], psi[x])) ? x : node)
    end
    qn = out(only(filter(hastags("QN"), inds(psi[qnnode(psi)]))))
    return (sites = sites, links = links, qn = qn)
end

#################################################################################

# The label of each link, from a function of its two nodes
function _link_labels(graph::LFTNGraph{LFTNNode},
                      f::Function)::Dict{NTuple{2, LFTNNode}, String}
    labels = Dict{NTuple{2, LFTNNode}, String}()
    for node in graph.nodes, x in graph[node]
        node < x && (labels[(node, x)] = string(f(node, x)))
    end
    return labels
end

#################################################################################

function _draw_network(graph::LFTNGraph{LFTNNode}, nodesites::Dict{LFTNNode, Vector{Int}};
                       layout::Symbol = :auto,
                       root::Union{LFTNNode, Nothing} = nothing,
                       nodelabels::Bool = true,
                       sitelabels::Bool = true,
                       scale::Real = 1.0,
                       linklabels::Union{Dict{NTuple{2, LFTNNode}, String}, Nothing} = nothing,
                       center::Union{LFTNNode, Nothing} = nothing,
                       qnode::Union{LFTNNode, Nothing} = nothing,
                       operator::Bool = false,
                       arrows::Union{NamedTuple, Nothing} = nothing)::NetworkDrawing
    if !(layout in (:auto, :tree))
        error("`draw_network()`: `layout` must be `:auto` or `:tree`, not `:$layout` !!")
    end
    if !isnothing(root) && !hasnode(graph, root)
        error("`draw_network()`: Node $root is not in the graph !!")
    end
    scale > 0 || error("`draw_network()`: `scale` must be positive !!")
    _, nodepos, sitepos = _network_layout(graph, nodesites, layout, root)
    svg = _network_svg(graph, nodesites, nodepos, sitepos;
                       linklabels, center, qnode, operator, nodelabels, sitelabels, arrows,
                       scale = Float64(scale))
    return NetworkDrawing(svg)
end

#################################################################################
# Layouts. Positions are in centimeters, with `y` pointing up.

const _NodePos = Dict{LFTNNode, NTuple{2, Float64}}
const _SitePos = Dict{Int, NTuple{2, Float64}}

# The kind of layout (`:bttn`, `:chain`, `:fork`, `:star` or `:tree`), the positions of the
# nodes, and the ends of the legs of the sites
function _network_layout(graph::LFTNGraph{LFTNNode}, nodesites::Dict{LFTNNode, Vector{Int}},
                         layout::Symbol,
                         root::Union{LFTNNode, Nothing})::Tuple{Symbol, _NodePos, _SitePos}
    if layout == :auto
        kind, param = _library_graph(graph, nodesites)
        kind == :chain && return (kind, _chain_positions(graph, nodesites)...)
        kind == :bttn && return (kind, _bttn_positions(graph, nodesites, param)...)
        kind == :fork && return (kind, _fork_positions(graph, nodesites)...)
        kind == :star && return (kind, _star_positions(graph, nodesites, param)...)
    end
    isnothing(root) && (root = find_eccentric_central_node(graph))
    return (:tree, _tree_positions(graph, nodesites, root)...)
end

#################################################################################

# Which graph function made the graph: the parameters are read from the labels of the nodes,
# and the graph is built again with them. Returns the kind and, for a binary tree, the number
# of sites on the top node, or for a star, the number of arms.
function _library_graph(graph::LFTNGraph{LFTNNode},
                        nodesites::Dict{LFTNNode, Vector{Int}})::Tuple{Symbol, Int}
    site_to_node = Dict{Int, LFTNNode}(n => node for (node, ns) in nodesites for n in ns)
    numsites = length(site_to_node)
    same(built) = built[1] == graph && built[2] == site_to_node

    numsites >= 2 && _try_shape(same, () -> chain_graph(numsites)) && return (:chain, 0)

    top = maximum(node[1] for node in graph.nodes)
    ontop = [node for node in graph.nodes if node[1] == top]
    topsites = length(ontop) == 1 && length(graph.nodes) > 1 ?
        length(nodesites[only(ontop)]) : 0
    numsites - topsites >= 2 &&
        _try_shape(same, () -> binary_tree_graph(numsites - topsites; topsites = topsites)) &&
        return (:bttn, topsites)

    armlengths = [count(node -> node[1] == a, values(site_to_node)) for a = 1 : top]
    all(>(0), armlengths) && _try_shape(same, () -> fork_graph(armlengths)) &&
        return (:fork, 0)

    if top >= 2 && length(ontop) == 1 && all(>(0), armlengths[1 : top - 1])
        centersites = length(nodesites[only(ontop)])
        _try_shape(same, () -> star_graph(armlengths[1 : top - 1]; centersites)) &&
            return (:star, top - 1)
    end
    return (:tree, 0)
end

function _try_shape(same::Function, build::Function)::Bool
    try
        return same(build())
    catch err
        err isa ErrorException || rethrow()
        return false
    end
end

#################################################################################

# The ends of the legs of the sites `ns`, side by side below the point `p`
_fan(p::NTuple{2, Float64}, ns::Vector{Int}, spread::Float64, depth::Float64) =
    [ns[jj] => (p[1] + (jj - (length(ns) + 1) / 2) * spread, p[2] - depth)
     for jj = 1 : length(ns)]

#################################################################################

# The ends of the legs of the sites `ns` of a node at `p`, of length `len`, in the angles
# between the links to the `targets`, pointing as close to the direction `prefer` (radians)
# as they can. The legs keep at least 50 degrees from the links and 40 degrees from each other
# when the angle allows it. If no angle has room for all the legs, they are shared among the
# angles closest to `prefer`. The sites are in order around the node, starting opposite to
# `prefer` (from left to right below the node when `prefer` points down).
function _legs_between(p::NTuple{2, Float64}, targets::Vector{NTuple{2, Float64}},
                       ns::Vector{Int}, len::Float64, prefer::Float64)
    k = length(ns)
    k == 0 && return Pair{Int, NTuple{2, Float64}}[]
    angles = sort([mod(atan(t[2] - p[2], t[1] - p[1]), 2pi) for t in targets])
    gaps = isempty(angles) ? [(prefer - pi, 2pi)] :
        [(angles[ii], (ii < length(angles) ? angles[ii + 1] : angles[1] + 2pi) - angles[ii])
         for ii = 1 : length(angles)]
    room(gap) = max(1, floor(Int, gap / deg2rad(35)) - 1)
    cost(gap) = _angdist(_gap_directions(gap..., 1, prefer)[1], prefer) - 0.5 * min(gap[2], pi)

    fits = filter(gap -> room(gap[2]) >= k, gaps)
    if !isempty(fits)
        dirs = _gap_directions(fits[argmin(cost.(fits))]..., k, prefer)
    else
        counts = zeros(Int, length(gaps))
        left = k
        for ii in sortperm(cost.(gaps))
            counts[ii] = min(left, room(gaps[ii][2]))
            left -= counts[ii]
        end
        # More legs than room: one more at a time in the angle where they are farthest apart
        while left > 0
            ii = argmax([gaps[jj][2] / (counts[jj] + 1) for jj = 1 : length(gaps)])
            counts[ii] += 1
            left -= 1
        end
        dirs = reduce(vcat, [_gap_directions(gaps[ii]..., counts[ii], prefer)
                             for ii = 1 : length(gaps) if counts[ii] > 0])
    end
    sort!(dirs; by = a -> mod(a - prefer + pi, 2pi))
    return [ns[jj] => (p[1] + len * cos(dirs[jj]), p[2] + len * sin(dirs[jj])) for jj = 1 : k]
end

_angdist(a::Float64, b::Float64) = abs(mod(a - b + pi, 2pi) - pi)

#################################################################################

# The fraction of the segment from `p` to `e` at which it crosses the segment from `a` to `b`,
# or `nothing` if they do not cross
function _segment_crossing(p::NTuple{2, Float64}, e::NTuple{2, Float64},
                           a::NTuple{2, Float64},
                           b::NTuple{2, Float64})::Union{Nothing, Float64}
    r = (e[1] - p[1], e[2] - p[2])
    s = (b[1] - a[1], b[2] - a[2])
    den = r[1] * s[2] - r[2] * s[1]
    abs(den) < 1e-12 && return nothing
    w = (a[1] - p[1], a[2] - p[2])
    t = (w[1] * s[2] - w[2] * s[1]) / den
    u = (w[1] * r[2] - w[2] * r[1]) / den
    return (0.0 <= t <= 1.0 && 0.0 <= u <= 1.0) ? t : nothing
end

#################################################################################

# The point of the segment from `a` to `b` that is closest to `p`
function _closest_point(p::NTuple{2, Float64}, a::NTuple{2, Float64},
                        b::NTuple{2, Float64})::NTuple{2, Float64}
    d = (b[1] - a[1], b[2] - a[2])
    t = clamp(((p[1] - a[1]) * d[1] + (p[2] - a[2]) * d[2]) / (d[1]^2 + d[2]^2), 0.0, 1.0)
    return (a[1] + t * d[1], a[2] + t * d[2])
end

# `m` directions in the angle `gap` that starts at `start`, centered as close to `prefer` as
# the margins to the links allow
function _gap_directions(start::Float64, gap::Float64, m::Int,
                         prefer::Float64)::Vector{Float64}
    margin = min(deg2rad(50), gap / (m + 1))
    step = m == 1 ? 0.0 : min(deg2rad(40), (gap - 2 * margin) / (m - 1))
    lo = start + margin + (m - 1) * step / 2
    hi = start + gap - margin - (m - 1) * step / 2
    # The middle of the legs: the point of [lo, hi] closest to `prefer`
    t = lo + mod(prefer - lo, 2pi)
    mid = t <= hi ? t : (t - hi < lo + 2pi - t ? hi : lo)
    return [mid + (jj - (m + 1) / 2) * step for jj = 1 : m]
end

#################################################################################

# A chain: the nodes in one row, the legs below them
function _chain_positions(graph::LFTNGraph{LFTNNode},
                          nodesites::Dict{LFTNNode, Vector{Int}})::Tuple{_NodePos, _SitePos}
    nodepos = _NodePos(node => (2.0 * node[2], 0.0) for node in graph.nodes)
    sitepos = _SitePos()
    for node in graph.nodes
        merge!(sitepos, _SitePos(_fan(nodepos[node], nodesites[node], 1.0, 1.0)))
    end
    return nodepos, sitepos
end

#################################################################################

# A binary tree: the sites below the tree in one row, each node at the mean position of its
# sites and of its neighbors in the layer below, and at the height of its layer. A top node
# made by `topsites` goes between the two nodes below it, with its legs between its links.
function _bttn_positions(graph::LFTNGraph{LFTNNode}, nodesites::Dict{LFTNNode, Vector{Int}},
                         topsites::Int)::Tuple{_NodePos, _SitePos}
    numlayers = maximum(node[1] for node in graph.nodes)
    top = topsites > 0 ? (numlayers, 1) : nothing
    nodepos = _NodePos()
    sitepos = _SitePos()
    for node in sort(collect(graph.nodes))
        node == top && continue
        xs = [0.85 * n for n in nodesites[node]]
        append!(xs, [nodepos[x][1] for x in graph[node] if x[1] < node[1]])
        nodepos[node] = (sum(xs) / length(xs), 1.4 * node[1])
        for n in nodesites[node]
            sitepos[n] = (0.85 * n, 0.2)
        end
    end
    if !isnothing(top)
        xs = [nodepos[x][1] for x in graph[top]]
        nodepos[top] = (sum(xs) / length(xs), 1.4 * numlayers)
        targets = [nodepos[x] for x in graph[top]]
        merge!(sitepos, _SitePos(_legs_between(nodepos[top], targets, nodesites[top],
                                               0.85, 1.5pi)))
    end
    return nodepos, sitepos
end

#################################################################################

# A fork: the backbone as a column, each arm as a row to its right. The legs of the backbone
# point down and to the left, clear of the backbone.
function _fork_positions(graph::LFTNGraph{LFTNNode},
                         nodesites::Dict{LFTNNode, Vector{Int}})::Tuple{_NodePos, _SitePos}
    nodepos = _NodePos(node => (2.4 * (node[2] - 1), -1.9 * (node[1] - 1))
                       for node in graph.nodes)
    sitepos = _SitePos()
    for node in graph.nodes
        ns = nodesites[node]
        if node[2] > 1
            merge!(sitepos, _SitePos(_fan(nodepos[node], ns, 0.9, 0.8)))
        else
            targets = [nodepos[x] for x in graph[node]]
            merge!(sitepos, _SitePos(_legs_between(nodepos[node], targets, ns, 0.95, 1.25pi)))
        end
    end
    return nodepos, sitepos
end

#################################################################################

# A star: the arms as rays around the center, the first one up and to the left, the others
# clockwise. The arms are far enough apart at the center for the legs to fit between them.
# The legs point as close to down as the links allow.
function _star_positions(graph::LFTNGraph{LFTNNode}, nodesites::Dict{LFTNNode, Vector{Int}},
                         numarms::Int)::Tuple{_NodePos, _SitePos}
    center = (numarms + 1, 1)
    first = numarms == 1 ? 1.6 : max(1.6, 1.2 / sin(pi / numarms))
    nodepos = _NodePos(center => (0.0, 0.0))
    for node in graph.nodes
        node == center && continue
        a = deg2rad(90.0 + 180.0 / numarms - 360.0 * (node[1] - 1) / numarms)
        r = first + 1.6 * (node[2] - 1)
        nodepos[node] = (r * cos(a), r * sin(a))
    end
    sitepos = _SitePos()
    for node in graph.nodes
        targets = [nodepos[x] for x in graph[node]]
        merge!(sitepos, _SitePos(_legs_between(nodepos[node], targets, nodesites[node], 0.95,
                                     node == center ? 1.3pi : 1.5pi)))
    end
    return nodepos, sitepos
end

#################################################################################

# Any loop-free graph, as a tree with `root` on top. The sites of a node, and the branches
# below it, are put side by side in the order of their smallest site: each site has its own
# column and each branch its own columns, so that no two branches overlap. Each node is at the
# mean position of its columns and branches, one row below its neighbor toward `root`. A row
# is lower than the default when a link would pass too close to a node of the next row. The
# legs of a node without branches go to its columns. Those of the other nodes point as close
# to down as the links allow, away from the links of the node and from the other links that
# pass close to it. A leg that has no room to keep away from such a link is shortened.
function _tree_positions(graph::LFTNGraph{LFTNNode}, nodesites::Dict{LFTNNode, Vector{Int}},
                         root::LFTNNode)::Tuple{_NodePos, _SitePos}
    lowest = Dict{LFTNNode, Int}()
    function lowest!(node::LFTNNode, from::LFTNNode)::Int
        m = minimum(nodesites[node]; init = typemax(Int))
        for x in graph[node]
            x == from || (m = min(m, lowest!(x, node)))
        end
        lowest[node] = m
        return m
    end
    lowest!(root, root)

    xpos = Dict{LFTNNode, Float64}()
    depth = Dict{LFTNNode, Int}()
    parent = Dict{LFTNNode, LFTNNode}()
    sitecolumn = Dict{Int, Float64}()
    column = Ref(0.0)
    function place!(node::LFTNNode, from::LFTNNode, d::Int)::Float64
        depth[node] = d
        parent[node] = from
        # (smallest site, site or 0 for a branch, node below)
        slots = Tuple{Int, Int, LFTNNode}[(n, n, node) for n in nodesites[node]]
        for x in graph[node]
            x == from || push!(slots, (lowest[x], 0, x))
        end
        xs = Float64[]
        for (_, n, x) in sort!(slots)
            if n > 0
                column[] += 1.0
                sitecolumn[n] = column[]
                push!(xs, column[])
            else
                push!(xs, place!(x, node, d + 1))
            end
        end
        isempty(xs) && (column[] += 1.0; push!(xs, column[]))
        xpos[node] = sum(xs) / length(xs)
        return xpos[node]
    end
    place!(root, root, 0)

    # The link from a node to its parent passes at least 0.6 from the siblings between them
    heights = fill(1.5, maximum(values(depth)))
    for node in graph.nodes
        node == root && continue
        dx = xpos[node] - xpos[parent[node]]
        for x in graph[parent[node]]
            (x == node || x == parent[parent[node]]) && continue
            offset = xpos[x] - xpos[node]
            (offset * dx < 0 && abs(offset) < abs(dx)) || continue
            d = depth[node]
            heights[d] = max(heights[d], 0.6 * abs(dx) / sqrt(offset^2 - 0.36))
        end
    end
    rows = [0.0; -cumsum(heights)]
    nodepos = _NodePos(node => (xpos[node], rows[depth[node] + 1]) for node in graph.nodes)

    sitepos = _SitePos()
    for node in graph.nodes
        if length(graph[node]) == 1 && node != root
            for n in nodesites[node]
                sitepos[n] = (sitecolumn[n], nodepos[node][2] - 0.75)
            end
        else
            p = nodepos[node]
            targets = [nodepos[x] for x in graph[node]]
            # A link of other nodes that passes within reach of the legs (0.75, plus room for
            # the labels) is avoided like a link of the node: by its point closest to the node
            nearby = Tuple{NTuple{2, Float64}, NTuple{2, Float64}}[]
            for a in graph.nodes, x in graph[a]
                (a < x && a != node && x != node) || continue
                q = _closest_point(p, nodepos[a], nodepos[x])
                if hypot(q[1] - p[1], q[2] - p[2]) < 1.0
                    push!(targets, q)
                    push!(nearby, (nodepos[a], nodepos[x]))
                end
            end
            for (n, e) in _legs_between(p, targets, nodesites[node], 0.75, 1.5pi)
                # A node with many links has little room: a leg that still reaches such a
                # link is shortened to stop before it
                for (a, b) in nearby
                    t = _segment_crossing(p, e, a, b)
                    isnothing(t) || (e = (p[1] + 0.8 * t * (e[1] - p[1]),
                                          p[2] + 0.8 * t * (e[2] - p[2])))
                end
                sitepos[n] = e
            end
        end
    end
    return nodepos, sitepos
end

#################################################################################
# SVG

const _SVG_COLORS = (node = "#77A969", center = "#C16461", operator = "#987CB0",
                     qn = "#B13D39")

_svgnum(x::Real) = string(round(x; digits = 1) + 0.0)        # never "-0.0"

# Width of `str` in a serif font, in units of the font size (digits 0.5, parentheses 0.33,
# others 0.25)
_label_width(str::String)::Float64 =
    sum(c -> isdigit(c) ? 0.5 : (c in "()" ? 0.33 : 0.25), str; init = 0.0)

#################################################################################

# Where a label goes at the end of a leg that points in the direction `(dx, dy)` (y up)
function _label_side(dx::Real, dy::Real)::Symbol
    abs(dy) >= 0.5 * abs(dx) && return dy > 0 ? :above : :below
    return dx > 0 ? :right : :left
end

#################################################################################

function _network_svg(graph::LFTNGraph{LFTNNode}, nodesites::Dict{LFTNNode, Vector{Int}},
                      nodepos::_NodePos, sitepos::_SitePos;
                      linklabels::Union{Dict{NTuple{2, LFTNNode}, String}, Nothing},
                      center::Union{LFTNNode, Nothing}, qnode::Union{LFTNNode, Nothing},
                      operator::Bool, nodelabels::Bool, sitelabels::Bool,
                      arrows::Union{NamedTuple, Nothing}, scale::Float64)::String
    cm = 37.8 * scale                       # pixels per centimeter
    px(p) = (cm * p[1], -cm * p[2])
    radius = 0.4 * cm
    box = [Inf, Inf, -Inf, -Inf]
    function grow!(p, pad)
        box[1] = min(box[1], p[1] - pad); box[2] = min(box[2], p[2] - pad)
        box[3] = max(box[3], p[1] + pad); box[4] = max(box[4], p[2] + pad)
    end
    line(io, p, q, attrs) =
        println(io, "<line x1=\"", _svgnum(p[1]), "\" y1=\"", _svgnum(p[2]), "\" x2=\"",
                _svgnum(q[1]), "\" y2=\"", _svgnum(q[2]), "\" ", attrs, "/>")
    function text(io, p, str, fontsize, side, attrs)
        anchor = side in (:above, :below, :middle) ? "middle" :
                 (side == :left ? "end" : "start")
        dx = side == :left ? -4 * scale : (side == :right ? 4 * scale : 0.0)
        dy = side == :below ? 3 * scale + 0.8 * fontsize :
             (side == :above ? -4 * scale : 0.35 * fontsize)
        println(io, "<text x=\"", _svgnum(p[1] + dx), "\" y=\"", _svgnum(p[2] + dy),
                "\" font-size=\"", _svgnum(fontsize), "\" text-anchor=\"", anchor, "\"",
                isempty(attrs) ? "" : " " * attrs, ">", str, "</text>")
    end
    # A filled arrowhead with its tip at `tip`, pointing away from `from`
    function arrowhead(io, tip, from, color)
        dist = hypot(tip[1] - from[1], tip[2] - from[2])
        u = ((tip[1] - from[1]) / dist, (tip[2] - from[2]) / dist)
        len, half = 7.5 * scale, 3.5 * scale
        b = (tip[1] - len * u[1], tip[2] - len * u[2])
        corners = [tip, (b[1] - half * u[2], b[2] + half * u[1]),
                   (b[1] + half * u[2], b[2] - half * u[1])]
        println(io, "<polygon class=\"arrow\" points=\"",
                join([_svgnum(c[1]) * "," * _svgnum(c[2]) for c in corners], " "),
                "\" fill=\"", color, "\"/>")
    end
    # The point on the line from `p` to `q` just outside the node at `p`
    function outside(p, q)
        dist = hypot(q[1] - p[1], q[2] - p[2])
        return (p[1] + (radius + 2 * scale) * (q[1] - p[1]) / dist,
                p[2] + (radius + 2 * scale) * (q[2] - p[2]) / dist)
    end

    io = IOBuffer()
    links = sort([(node, x) for node in graph.nodes for x in graph[node] if node < x])
    # Links and legs
    println(io, "<g stroke=\"black\" stroke-width=\"", _svgnum(1.5 * scale),
            "\" stroke-linecap=\"round\">")
    for link in links
        line(io, px(nodepos[link[1]]), px(nodepos[link[2]]), "class=\"link\"")
    end
    for node in sort(collect(graph.nodes)), n in nodesites[node]
        p, q = px(nodepos[node]), px(sitepos[n])
        grow!(q, sitelabels ? 0.5 * cm : 0.1 * cm)
        if operator
            line(io, p, q, "class=\"leg\" stroke-width=\"$(_svgnum(4.4 * scale))\"")
            line(io, p, q, "stroke=\"white\" stroke-width=\"$(_svgnum(1.6 * scale))\"")
        else
            line(io, p, q, "class=\"leg\"")
        end
    end
    println(io, "</g>")
    # The directions of the indices: an arrowhead at the end each index points to, i.e., away
    # from the node in whose tensor the index is `Out`
    if !isnothing(arrows)
        for link in links
            to = arrows.links[link]
            from = to == link[1] ? link[2] : link[1]
            p, q = px(nodepos[to]), px(nodepos[from])
            arrowhead(io, outside(p, q), q, "black")
        end
        for node in sort(collect(graph.nodes)), n in nodesites[node]
            p, q = px(nodepos[node]), px(sitepos[n])
            arrows.sites[n] ? arrowhead(io, q, p, "black") :
                              arrowhead(io, outside(p, q), q, "black")
        end
    end
    # The QN index, in the largest free angle around its node
    if !isnothing(qnode)
        p = nodepos[qnode]
        targets = [nodepos[x] for x in graph[qnode]]
        append!(targets, [sitepos[n] for n in nodesites[qnode]])
        e = only(_legs_between(p, targets, [0], 1.0, pi / 3)).second
        a = atan(e[2] - p[2], e[1] - p[1])
        q = px(e)
        grow!(q, 0.6 * cm)
        line(io, px(p), q, "class=\"qn\" stroke=\"$(_SVG_COLORS.qn)\" " *
             "stroke-width=\"$(_svgnum(1.5 * scale))\" stroke-dasharray=\"4,3\"")
        text(io, q, "QN", 9 * scale, _label_side(cos(a), sin(a)),
             "fill=\"$(_SVG_COLORS.qn)\" font-family=\"sans-serif\"")
        if !isnothing(arrows)
            arrows.qn ? arrowhead(io, q, px(p), _SVG_COLORS.qn) :
                        arrowhead(io, outside(px(p), q), q, _SVG_COLORS.qn)
        end
    end
    # Bond dimensions, with a white outline over the link
    if !isnothing(linklabels)
        for link in links
            p, q = px(nodepos[link[1]]), px(nodepos[link[2]])
            mid = ((p[1] + q[1]) / 2, (p[2] + q[2]) / 2)
            text(io, mid, linklabels[link], 8.5 * scale, :middle,
                 "class=\"dim\" font-family=\"sans-serif\" fill=\"#555555\" " *
                 "stroke=\"white\" " *
                 "stroke-width=\"$(_svgnum(3 * scale))\" paint-order=\"stroke\"")
        end
    end
    # Nodes and their labels
    for node in sort(collect(graph.nodes))
        p = px(nodepos[node])
        grow!(p, radius + 2)
        if operator
            side = 0.66 * radius * 2
            println(io, "<rect class=\"node\" x=\"", _svgnum(p[1] - side / 2), "\" y=\"",
                    _svgnum(p[2] - side / 2), "\" width=\"", _svgnum(side), "\" height=\"",
                    _svgnum(side), "\" rx=\"", _svgnum(2 * scale), "\" fill=\"",
                    _SVG_COLORS.operator, "\" stroke=\"black\" stroke-width=\"",
                    _svgnum(1.1 * scale), "\"/>")
        else
            fill = node == center ? _SVG_COLORS.center : _SVG_COLORS.node
            println(io, "<circle class=\"node\" cx=\"", _svgnum(p[1]), "\" cy=\"",
                    _svgnum(p[2]), "\" r=\"", _svgnum(radius), "\" fill=\"", fill,
                    "\" stroke=\"black\" stroke-width=\"", _svgnum(1.1 * scale), "\"/>")
        end
        if nodelabels && !operator
            label = "($(node[1]), $(node[2]))"
            fontsize = min(11.0 * scale, 1.7 * radius / _label_width(label))
            text(io, p, label, fontsize, :middle, "")
        end
    end
    # Site numbers
    if sitelabels
        for node in graph.nodes, n in nodesites[node]
            p, q = nodepos[node], sitepos[n]
            text(io, px(q), string(n), 12 * scale, _label_side(q[1] - p[1], q[2] - p[2]),
                 "class=\"site\"")
        end
    end

    x0, y0 = floor(box[1]), floor(box[2])
    width, height = ceil(box[3] - x0), ceil(box[4] - y0)
    return string("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"", _svgnum(width),
                  "\" height=\"", _svgnum(height), "\" viewBox=\"", _svgnum(x0), " ",
                  _svgnum(y0), " ", _svgnum(width), " ", _svgnum(height),
                  "\" font-family=\"serif\">\n",
                  "<rect x=\"", _svgnum(x0), "\" y=\"", _svgnum(y0), "\" width=\"",
                  _svgnum(width), "\" height=\"", _svgnum(height), "\" fill=\"white\"/>\n",
                  String(take!(io)), "</svg>\n")
end
