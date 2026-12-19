# Figures of the documentation, as SVG files in docs/src/assets/figures/.
#
#   julia --project=. docs/figures/make_figures.jl
#
# The tree figures are generated from the graphs of TenNetLib itself (`binary_tree_graph`,
# `fork_graph`, ...), so they always show what the code builds. The other figures are the
# TikZ files in docs/figures/src/. Every figure is compiled with `latex` and converted by
# `dvisvgm`; a TeX installation is needed only to remake the figures, not to build the docs.

using ITensors, ITensorMPS, TenNetLib

const FIGDIR = @__DIR__
const STYLE = joinpath(FIGDIR, "tnstyle.tex")
const OUTDIR = joinpath(FIGDIR, "..", "src", "assets", "figures")

#################################################################################

const Pos = Dict{LFTNNode, Tuple{Float64, Float64}}

fmt(x::Real) = string(round(x; digits = 3))
nodename(node::LFTNNode) = "n$(node[1])x$(node[2])"

# Sites of each node
function node_sites(graph, sitenodes)
    nodesites = Dict(node => Int[] for node in graph.nodes)
    for (n, node) in sitenodes
        push!(nodesites[node], n)
    end
    foreach(sort!, values(nodesites))
    return nodesites
end

# Positions of a layered tree: site `n` at `x = n`, every node at the mean `x` of the sites
# and the nodes below it, and at the height of its layer
function tree_positions(graph, sitenodes; dy::Float64 = 1.0)::Pos
    nodesites = node_sites(graph, sitenodes)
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
function network_tikz(graph, sitenodes, pos::Pos;
                      sitepos = Dict{Int, Tuple{Float64, Float64}}(),
                      style = Dict{LFTNNode, String}(),
                      nodetext = node -> "\$($(node[1]),$(node[2]))\$",
                      ghosts = Tuple{Float64, Float64}[],
                      extra::String = "", scale = (0.62, 1.15))::String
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
    for (n, node) in sort(collect(sitenodes))
        p = get(sitepos, n, (pos[node][1], pos[node][2] - 0.85))
        anchor = leg_anchor(p[1] - pos[node][1], p[2] - pos[node][2])
        println(io, "  \\draw[leg] (", nodename(node), ") -- (", fmt(p[1]), ", ", fmt(p[2]),
                ") node[sitelabel, $anchor] {\$$n\$};")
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
            \\usepackage{amsmath, amssymb}
            \\input{$STYLE}
            \\begin{document}
            $body
            \\end{document}
            """)
        cd(dir) do
            run(pipeline(`latex -interaction=nonstopmode -halt-on-error $name.tex`;
                         stdout = devnull))
            run(pipeline(`dvisvgm --no-fonts --bbox=papersize -o $(joinpath(OUTDIR, "$name.svg")) $name.dvi`;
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
    graph, sitenodes = binary_tree_graph(N)
    pos = tree_positions(graph, sitenodes)
    sitepos = Dict(n => (Float64(n), 0.15) for n in keys(sitenodes))
    # On the leg, at the height of layer 1
    ghosts = Tuple{Float64, Float64}[]
    for (n, node) in sitenodes
        node[1] > 1 || continue
        px, py = pos[node]
        push!(ghosts, (px + (n - px) * (py - 1.0) / (py - 0.15), 1.0))
    end
    return network_tikz(graph, sitenodes, pos; sitepos, ghosts)
end

function bttn_top_figure()
    graph, sitenodes = binary_tree_graph(8; topsites = 1)
    pos = tree_positions(graph, Dict(n => x for (n, x) in sitenodes if n <= 8))
    top = (3, 1)
    pos[top] = ((pos[(2, 1)][1] + pos[(2, 2)][1]) / 2, 3.0)
    sitepos = Dict(n => (Float64(n), 0.15) for n = 1 : 8)
    sitepos[9] = (pos[top][1], 3.85)
    return network_tikz(graph, sitenodes, pos; sitepos, style = Dict(top => "ctensor"))
end

function fork_figure()
    graph, sitenodes = fork_graph([4, 4, 4])
    pos = Pos()
    for node in graph.nodes
        pos[node] = (2.4 * (node[2] - 1), -1.9 * (node[1] - 1))
    end
    sitepos = Dict{Int, Tuple{Float64, Float64}}()
    nodesites = node_sites(graph, sitenodes)
    for (node, ns) in nodesites
        x, y = pos[node]
        if node[2] == 1
            sitepos[only(ns)] = (x - 1.3, y)
        elseif length(ns) == 1
            sitepos[only(ns)] = (x, y - 0.8)
        else
            sitepos[ns[1]] = (x - 0.45, y - 0.8)
            sitepos[ns[2]] = (x + 0.45, y - 0.8)
        end
    end
    style = Dict(node => "ctensor" for node in graph.nodes if node[2] == 1)
    return network_tikz(graph, sitenodes, pos; sitepos, style, scale = (1.0, 1.0))
end

function star_figure()
    graph, sitenodes = star_graph([3, 3, 3]; centersites = 1)
    center = (4, 1)
    angle = Dict(1 => 90.0, 2 => 210.0, 3 => 330.0)
    pos = Pos(center => (0.0, 0.0))
    for node in graph.nodes
        node == center && continue
        a = deg2rad(angle[node[1]])
        pos[node] = (1.7 * node[2] * cos(a), 1.7 * node[2] * sin(a))
    end
    # Site legs: across the arm for one site, outwards for two; labels on the other side
    sitepos = Dict{Int, Tuple{Float64, Float64}}(1 => (0.0, -0.85))
    for (node, ns) in node_sites(graph, sitenodes)
        node == center && continue
        a = angle[node[1]]
        x, y = pos[node]
        legs = length(ns) == 1 ? [a + 90] : [a + 35, a - 35]
        for (n, b) in zip(ns, legs)
            sitepos[n] = (x + 0.85 * cosd(b), y + 0.85 * sind(b))
        end
    end
    return network_tikz(graph, sitenodes, pos; sitepos, scale = (1.0, 1.0),
                        style = Dict(center => "ctensor"))
end

function chain_figure()
    graph, sitenodes = chain_graph(8)
    pos = Pos(node => (1.6 * node[2], 0.0) for node in graph.nodes)
    sitepos = Dict{Int, Tuple{Float64, Float64}}()
    for (node, ns) in node_sites(graph, sitenodes)
        x = pos[node][1]
        if length(ns) == 1
            sitepos[only(ns)] = (x, -0.8)
        else
            sitepos[ns[1]] = (x - 0.4, -0.8)
            sitepos[ns[2]] = (x + 0.4, -0.8)
        end
    end
    return network_tikz(graph, sitenodes, pos; sitepos, scale = (1.0, 1.0))
end

# Default sweep path of a BTTN of 8 sites: the order of the visits inside the nodes, and the
# moves of the orthogonality center
function sweeppath_figure()
    graph, sitenodes = binary_tree_graph(8)
    psi = random_bttn(siteinds("S=1/2", 8); linkdims = 2)
    path = default_sweeppath(psi)
    pos = tree_positions(graph, sitenodes; dy = 1.3)
    sitepos = Dict(n => (Float64(n), 0.35) for n in keys(sitenodes))
    order = Dict(node => kk for (kk, node) in enumerate(path))
    io = IOBuffer()
    for kk = 1 : length(path) - 1
        steps = shortest_path(graph, path[kk], path[kk + 1])
        for jj = 1 : length(steps) - 1
            p, q = pos[steps[jj]], pos[steps[jj + 1]]
            println(io, "  \\draw[-{Stealth[length = 2mm]}, tnorange, line width = 1pt, ",
                    "shorten > = 4.5mm, shorten < = 4.5mm, bend left = 25] ",
                    "($(fmt(p[1])), $(fmt(p[2]))) to ($(fmt(q[1])), $(fmt(q[2])));")
        end
    end
    return network_tikz(graph, sitenodes, pos; sitepos, extra = String(take!(io)),
                        nodetext = node -> "\\normalsize\\bfseries $(order[node])",
                        scale = (0.8, 1.15))
end

#################################################################################

mkpath(OUTDIR)
println("Generated figures:")
for N in (16, 12, 14)
    make_svg("bttn_$N", bttn_figure(N))
end
make_svg("bttn_top", bttn_top_figure())
make_svg("fork", fork_figure())
make_svg("star", star_figure())
make_svg("chain", chain_figure())
make_svg("sweeppath", sweeppath_figure())

println("TikZ figures:")
for file in sort(readdir(joinpath(FIGDIR, "src")))
    endswith(file, ".tex") || continue
    make_svg(replace(file, ".tex" => ""), read(joinpath(FIGDIR, "src", file), String))
end
