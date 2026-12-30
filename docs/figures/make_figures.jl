# Figures of the documentation, as SVG files in docs/src/assets/figures/.
#
#   julia --project=. docs/figures/make_figures.jl
#
# The tree figures are generated from the graphs of TenNetLib itself (`binary_tree_graph`,
# `fork_graph`, ...), so they always show what the code builds. The other figures are the
# TikZ files in docs/figures/src/. Every figure is compiled with `latex` and converted by
# `dvisvgm`; a TeX installation is needed only to remake the figures, not to build the docs.
# The figures of `draw_network` are the SVG images that the function itself returns.

using ITensors, ITensorMPS, TenNetLib, Random

const FIGDIR = @__DIR__
const STYLE = joinpath(FIGDIR, "tnstyle.tex")
const OUTDIR = joinpath(FIGDIR, "..", "src", "assets", "figures")

#################################################################################

const Pos = Dict{LFTNNode, Tuple{Float64, Float64}}

fmt(x::Real) = string(round(x; digits = 3))
nodename(node::LFTNNode) = "n$(node[1])x$(node[2])"

# Sites of each node
function node_sites(graph, site_to_node)
    nodesites = Dict(node => Int[] for node in graph.nodes)
    for (n, node) in site_to_node
        push!(nodesites[node], n)
    end
    foreach(sort!, values(nodesites))
    return nodesites
end

# Positions of a layered tree: site `n` at `x = n`, every node at the mean `x` of the sites
# and the nodes below it, and at the height of its layer
function tree_positions(graph, site_to_node; dy::Float64 = 1.0)::Pos
    nodesites = node_sites(graph, site_to_node)
    pos = Pos()
    for node in sort(collect(graph.nodes))
        xs = Float64[n for n in nodesites[node]]
        append!(xs, [pos[x][1] for x in graph[node] if x[1] < node[1]])
        pos[node] = (sum(xs) / length(xs), dy * node[1])
    end
    return pos
end

# TikZ picture of a network: links, site legs with the site numbers, and the nodes with their
# labels. `sitepos[n]` is the end of the leg of site `n` (default: below its node).
function network_tikz(graph, site_to_node, pos::Pos;
                      sitepos = Dict{Int, Tuple{Float64, Float64}}(),
                      style = Dict{LFTNNode, String}(),
                      nodetext = node -> "\\footnotesize\$($(node[1]),$(node[2]))\$",
                      ghosts = Tuple{Float64, Float64}[],
                      legstyle::String = "leg",
                      sitelabels::Bool = true,
                      extra::String = "", scale = (0.85, 1.4))::String
    io = IOBuffer()
    println(io, "\\begin{tikzpicture}[x = $(scale[1])cm, y = $(scale[2])cm]")
    for p in ghosts
        println(io, "  \\node[ghost] at ($(fmt(p[1])), $(fmt(p[2]))) {};")
    end
    for node in sort(collect(graph.nodes))
        println(io, "  \\coordinate (", nodename(node), ") at (", fmt(pos[node][1]), ", ",
                fmt(pos[node][2]), ");")
    end
    done = Set{Tuple{LFTNNode, LFTNNode}}()
    for node in sort(collect(graph.nodes)), x in sort(collect(graph[node]))
        (x, node) in done && continue
        push!(done, (node, x))
        println(io, "  \\draw[bond] (", nodename(node), ") -- (", nodename(x), ");")
    end
    for (n, node) in sort(collect(site_to_node))
        p = get(sitepos, n, (pos[node][1], pos[node][2] - 0.85))
        anchor = leg_anchor(p[1] - pos[node][1], p[2] - pos[node][2])
        label = sitelabels ? "\$$n\$" : ""
        println(io, "  \\draw[$legstyle] (", nodename(node), ") -- (", fmt(p[1]), ", ", fmt(p[2]),
                ") node[sitelabel, $anchor] {", label, "};")
    end
    for node in sort(collect(graph.nodes))
        println(io, "  \\node[", get(style, node, "tensor"), "] at (", nodename(node), ") {",
                nodetext(node), "};")
    end
    print(io, extra)
    println(io, "\\end{tikzpicture}")
    return String(take!(io))
end

# Where the site number goes at the end of a leg in the direction `(dx, dy)`
function leg_anchor(dx::Real, dy::Real)::String
    abs(dy) >= 0.5 * abs(dx) && return dy > 0 ? "above" : "below"
    return dx > 0 ? "right" : "left"
end

#################################################################################

# Compiles the TikZ picture `body` into `OUTDIR/name.svg`
function make_svg(name::String, body::String)
    mktempdir() do dir
        tex = joinpath(dir, "$name.tex")
        write(tex, """
            \\documentclass[dvisvgm, tikz, border = 3pt]{standalone}
            \\usepackage[T1]{fontenc}
            \\usepackage{lmodern, amsmath, amssymb}
            \\input{$STYLE}
            \\begin{document}
            $body
            \\end{document}
            """)
        cd(dir) do
            run(pipeline(`latex -interaction=nonstopmode -halt-on-error $name.tex`;
                         stdout = devnull))
            run(pipeline(`dvisvgm --no-fonts --zoom=1.1 --bbox=papersize -o $(joinpath(OUTDIR, "$name.svg")) $name.dvi`;
                         stdout = devnull, stderr = devnull))
        end
    end
    println("  ", name, ".svg")
end

#################################################################################
# Generated figures

# Binary trees: every site in one row; a site attached directly to a node of layer 2 gets a
# dashed circle where the code removed the node of layer 1
function bttn_figure(N::Int)
    graph, site_to_node = binary_tree_graph(N)
    pos = tree_positions(graph, site_to_node)
    sitepos = Dict(n => (Float64(n), 0.15) for n in keys(site_to_node))
    # On the leg, at the height of layer 1
    ghosts = Tuple{Float64, Float64}[]
    for (n, node) in site_to_node
        node[1] > 1 || continue
        px, py = pos[node]
        push!(ghosts, (px + (n - px) * (py - 1.0) / (py - 0.15), 1.0))
    end
    return network_tikz(graph, site_to_node, pos; sitepos, ghosts)
end

function bttn_top_figure()
    graph, site_to_node = binary_tree_graph(8; topsites = 1)
    pos = tree_positions(graph, Dict(n => x for (n, x) in site_to_node if n <= 8))
    top = (3, 1)
    pos[top] = ((pos[(2, 1)][1] + pos[(2, 2)][1]) / 2, 3.0)
    sitepos = Dict(n => (Float64(n), 0.15) for n = 1 : 8)
    sitepos[9] = (pos[top][1], 2.3)
    return network_tikz(graph, site_to_node, pos; sitepos, style = Dict(top => "htensor"))
end

function fork_figure()
    graph, site_to_node = fork_graph([4, 4, 4])
    pos = Pos()
    for node in graph.nodes
        pos[node] = (2.4 * (node[2] - 1), -1.9 * (node[1] - 1))
    end
    sitepos = Dict{Int, Tuple{Float64, Float64}}()
    nodesites = node_sites(graph, site_to_node)
    for (node, ns) in nodesites
        x, y = pos[node]
        if node[2] == 1
            # down and to the left, clear of the backbone
            sitepos[only(ns)] = (x - 0.6, y - 0.75)
        elseif length(ns) == 1
            sitepos[only(ns)] = (x, y - 0.8)
        else
            sitepos[ns[1]] = (x - 0.45, y - 0.8)
            sitepos[ns[2]] = (x + 0.45, y - 0.8)
        end
    end
    style = Dict(node => "htensor" for node in graph.nodes if node[2] == 1)
    return network_tikz(graph, site_to_node, pos; sitepos, style, scale = (1.0, 1.0))
end

function star_figure()
    graph, site_to_node = star_graph([3, 3, 3]; centersites = 1)
    center = (4, 1)
    angle = Dict(1 => 150.0, 2 => 30.0, 3 => 270.0)
    pos = Pos(center => (0.0, 0.0))
    for node in graph.nodes
        node == center && continue
        a = deg2rad(angle[node[1]])
        pos[node] = (1.45 * node[2] * cos(a), 1.45 * node[2] * sin(a))
    end
    # Site legs point down; on the arm that goes down, and at the center, they are tilted to
    # stay clear of the links
    sitepos = Dict{Int, Tuple{Float64, Float64}}(1 => (-0.65, -0.85))
    for (node, ns) in node_sites(graph, site_to_node)
        node == center && continue
        x, y = pos[node]
        if length(ns) == 2
            sitepos[ns[1]] = (x - 0.45, y - 0.8)
            sitepos[ns[2]] = (x + 0.45, y - 0.8)
        elseif angle[node[1]] == 270.0
            sitepos[only(ns)] = (x + 0.6, y - 0.6)
        else
            sitepos[only(ns)] = (x, y - 0.85)
        end
    end
    return network_tikz(graph, site_to_node, pos; sitepos, scale = (1.1, 1.1),
                        style = Dict(center => "htensor"))
end

function chain_figure()
    graph, site_to_node = chain_graph(8)
    pos = Pos(node => (1.6 * node[2], 0.0) for node in graph.nodes)
    sitepos = Dict{Int, Tuple{Float64, Float64}}()
    for (node, ns) in node_sites(graph, site_to_node)
        x = pos[node][1]
        if length(ns) == 1
            sitepos[only(ns)] = (x, -0.8)
        else
            sitepos[ns[1]] = (x - 0.4, -0.8)
            sitepos[ns[2]] = (x + 0.4, -0.8)
        end
    end
    return network_tikz(graph, site_to_node, pos; sitepos, scale = (1.3, 1.3))
end

# Default sweep path of a BTTN of 16 sites: the order of the updates inside the nodes, and the
# moves of the orthogonality center between them. With `tdvp = true`, the first half of a
# single-site TDVP sweep: only the moves from an evolved node to a node not yet evolved, which
# carry a backward step of the link (blue).
function sweeppath_figure(; tdvp::Bool = false)
    graph, site_to_node = binary_tree_graph(16)
    psi = random_bttn(siteinds("S=1/2", 16); linkdims = 2)
    path = default_sweeppath(psi)
    pos = tree_positions(graph, site_to_node)
    sitepos = Dict(n => (Float64(n), 0.3) for n in keys(site_to_node))
    order = Dict(node => kk for (kk, node) in enumerate(path))
    evolved = Set{LFTNNode}()
    io = IOBuffer()
    for kk = 1 : length(path) - 1
        push!(evolved, path[kk])
        steps = shortest_path(graph, path[kk], path[kk + 1])
        for jj = 1 : length(steps) - 1
            backward = steps[jj] in evolved && !(steps[jj + 1] in evolved)
            tdvp && !backward && continue
            color = tdvp ? "tnblue" : "tnorange"
            p, q = pos[steps[jj]], pos[steps[jj + 1]]
            println(io, "  \\draw[-{Stealth[length = 1.6mm]}, $color, line width = 1pt, ",
                    "shorten > = 3.8mm, shorten < = 3.8mm, bend left = 25] ",
                    "($(fmt(p[1])), $(fmt(p[2]))) to ($(fmt(q[1])), $(fmt(q[2])));")
        end
    end
    return network_tikz(graph, site_to_node, pos; sitepos, extra = String(take!(io)),
                        nodetext = node -> "\\small\\bfseries $(order[node])",
                        sitelabels = false)
end

# Operators with the structure of a network: squares for the tensors, and a double leg for
# the two indices (in and out) of each site
function bttno_figure()
    graph, site_to_node = binary_tree_graph(8)
    pos = tree_positions(graph, site_to_node)
    sitepos = Dict(n => (Float64(n), 0.15) for n in keys(site_to_node))
    style = Dict(node => "optensor" for node in graph.nodes)
    return network_tikz(graph, site_to_node, pos; sitepos, style, legstyle = "opleg",
                        nodetext = node -> "")
end

function fork_operator_figure()
    graph, site_to_node = fork_graph([3, 3, 3])
    pos = Pos()
    for node in graph.nodes
        pos[node] = (2.2 * (node[2] - 1), -1.6 * (node[1] - 1))
    end
    sitepos = Dict{Int, Tuple{Float64, Float64}}()
    for (node, ns) in node_sites(graph, site_to_node)
        x, y = pos[node]
        if node[2] == 1
            # down and to the left, clear of the backbone
            sitepos[only(ns)] = (x - 0.6, y - 0.75)
        else
            sitepos[ns[1]] = (x - 0.45, y - 0.8)
            sitepos[ns[2]] = (x + 0.45, y - 0.8)
        end
    end
    style = Dict(node => "optensor" for node in graph.nodes)
    return network_tikz(graph, site_to_node, pos; sitepos, style, legstyle = "opleg",
                        nodetext = node -> "", scale = (1.3, 1.3))
end

# A general loop-free network: a node with four links and no site, sites on an inner node
function lftn_example_figure()
    graph = LFTNGraph{LFTNNode}()
    for (a, b) in (((1, 1), (2, 1)), ((1, 2), (2, 1)), ((1, 3), (2, 1)), ((2, 1), (2, 2)))
        addedge!(graph, a, b)
    end
    site_to_node = Dict(1 => (1, 1), 2 => (1, 1), 3 => (1, 2), 4 => (1, 2), 5 => (1, 3),
                     6 => (1, 3), 7 => (2, 2), 8 => (2, 2), 9 => (2, 2))
    pos = Pos((2, 1) => (0.0, 0.0), (1, 1) => (-1.8, -1.2), (1, 2) => (0.0, -1.2),
              (1, 3) => (1.8, -1.2), (2, 2) => (3.4, 0.0))
    sitepos = Dict(1 => (-2.3, -2.2), 2 => (-1.3, -2.2), 3 => (-0.5, -2.2), 4 => (0.5, -2.2),
                   5 => (1.3, -2.2), 6 => (2.3, -2.2), 7 => (2.9, -1.0), 8 => (3.4, -1.0),
                   9 => (3.9, -1.0))
    return network_tikz(graph, site_to_node, pos; sitepos, scale = (1.3, 1.1))
end

#################################################################################

#################################################################################
# Drawings made by `draw_network`, as a user sees them. With `scale = 1.1`, a centimeter of the
# drawing is as large as in the TikZ figures (`dvisvgm --zoom=1.1`), and the nodes and the
# site numbers have the same size.

const DRAWSCALE = 1.1

function make_drawing(name::String, drawing::NetworkDrawing)
    write(joinpath(OUTDIR, "$name.svg"), drawing)
    println("  ", name, ".svg")
end

# The network of the examples in lftn/howto.md: a fork with QNs, then its center moved
function draw_fork_figures()
    Random.seed!(1234)
    s = siteinds("S=1/2", 12; conserve_qns = true)
    phi = random_lftn(s, fork_graph([4, 4, 4])...; linkdims = 32, qn = QN("Sz", 0))
    make_drawing("draw_fork", draw_network(phi; scale = DRAWSCALE))
    orthogonalize!(phi, (3, 3); cutoff = 0.0)
    make_drawing("draw_fork_moved", draw_network(phi; scale = DRAWSCALE))
end

# A graph that no graph function makes, drawn as a tree
function draw_graph_figure()
    graph, site_to_node = binary_tree_graph(8)
    attach_node!(graph, site_to_node, (1, 5), (2, 2); sites = [9, 10])
    attach_chain!(graph, site_to_node, (2, 1), [11, 12, 13, 14]; layer = 4)
    make_drawing("draw_graph", draw_network(graph, site_to_node; scale = DRAWSCALE))
end

# An operator: the Heisenberg chain of 8 sites as a BTTNO
function draw_bttno_figure()
    N = 8
    os = OpStrings()
    for j = 1 : N - 1
        os += 1.0, "Sz" => j, "Sz" => j + 1
        os += 0.5, "S+" => j, "S-" => j + 1
        os += 0.5, "S-" => j, "S+" => j + 1
    end
    H = BTTNO(os, siteinds("S=1/2", N))
    make_drawing("draw_bttno", draw_network(H; scale = DRAWSCALE))
end

#################################################################################

mkpath(OUTDIR)
println("Drawings of draw_network:")
draw_fork_figures()
draw_graph_figure()
draw_bttno_figure()

println("Generated figures:")
for N in (16, 12)
    make_svg("bttn_$N", bttn_figure(N))
end
make_svg("bttn_top", bttn_top_figure())
make_svg("fork", fork_figure())
make_svg("star", star_figure())
make_svg("chain", chain_figure())
make_svg("sweeppath", sweeppath_figure())
make_svg("tdvp_sweep", sweeppath_figure(; tdvp = true))
make_svg("op_bttno", bttno_figure())
make_svg("op_fork", fork_operator_figure())
make_svg("lftn_example", lftn_example_figure())

println("TikZ figures:")
for file in sort(readdir(joinpath(FIGDIR, "src")))
    endswith(file, ".tex") || continue
    make_svg(replace(file, ".tex" => ""), read(joinpath(FIGDIR, "src", file), String))
end
