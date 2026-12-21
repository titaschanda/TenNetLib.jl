# Drawings of loop-free networks: the layouts of the graph functions are recognized, no two
# links or legs cross and nothing overlaps a node, and the SVG holds every node, link, leg and
# label

include("helpers.jl")

# The sites of each node, from the node of each site
function sites_of_nodes(graph, site_to_node)
    nodesites = Dict(node => Int[] for node in graph.nodes)
    for (n, node) in site_to_node
        push!(nodesites[node], n)
    end
    foreach(sort!, values(nodesites))
    return nodesites
end

layout_of(graph, site_to_node; layout = :auto, root = nothing) =
    TNL._network_layout(graph, sites_of_nodes(graph, site_to_node), layout, root)

# Distance from the point `p` to the segment from `a` to `b`
function segment_distance(p, a, b)
    d = (b[1] - a[1], b[2] - a[2])
    t = clamp(((p[1] - a[1]) * d[1] + (p[2] - a[2]) * d[2]) / max(d[1]^2 + d[2]^2, 1e-12), 0, 1)
    return hypot(p[1] - a[1] - t * d[1], p[2] - a[2] - t * d[2])
end

# Whether the segments `ab` and `cd` cross (touching ends are not counted)
function crossing(a, b, c, d)
    orient(p, q, r) = (q[1] - p[1]) * (r[2] - p[2]) - (q[2] - p[2]) * (r[1] - p[1])
    o1, o2 = orient(a, b, c), orient(a, b, d)
    o3, o4 = orient(c, d, a), orient(c, d, b)
    return o1 * o2 < -1e-9 && o3 * o4 < -1e-9
end

# The problems of a layout: crossings, nodes too close to each other or to links and legs
# that do not touch them, legs too close to each other or to a link of their node
function layout_problems(graph, site_to_node, nodepos, sitepos)
    problems = String[]
    nodes = sort(collect(graph.nodes))
    # (start, end, nodes it touches)
    segs = Tuple{NTuple{2, Float64}, NTuple{2, Float64}, Vector{LFTNNode}, String}[]
    for node in nodes, x in sort(collect(graph[node]))
        node < x && push!(segs, (nodepos[node], nodepos[x], [node, x], "link $node-$x"))
    end
    for (n, node) in site_to_node
        push!(segs, (nodepos[node], sitepos[n], [node], "leg $n"))
    end
    for ii = 1 : length(segs), jj = ii + 1 : length(segs)
        s1, s2 = segs[ii], segs[jj]
        isempty(intersect(s1[3], s2[3])) || continue
        crossing(s1[1], s1[2], s2[1], s2[2]) && push!(problems, "$(s1[4]) crosses $(s2[4])")
    end
    for ii = 1 : length(nodes), jj = ii + 1 : length(nodes)
        a, b = nodepos[nodes[ii]], nodepos[nodes[jj]]
        hypot(a[1] - b[1], a[2] - b[2]) < 0.85 &&
            push!(problems, "nodes $(nodes[ii]) and $(nodes[jj]) overlap")
    end
    for node in nodes, s in segs
        node in s[3] && continue
        segment_distance(nodepos[node], s[1], s[2]) < 0.45 &&
            push!(problems, "$(s[4]) touches node $node")
    end
    ns = sort(collect(keys(site_to_node)))
    for ii = 1 : length(ns), jj = ii + 1 : length(ns)
        a, b = sitepos[ns[ii]], sitepos[ns[jj]]
        hypot(a[1] - b[1], a[2] - b[2]) < 0.4 &&
            push!(problems, "legs $(ns[ii]) and $(ns[jj]) end together")
    end
    # A leg along a link of its node would hide it
    for (n, node) in site_to_node, x in graph[node]
        p, q, r = nodepos[node], sitepos[n], nodepos[x]
        cosine = ((q[1] - p[1]) * (r[1] - p[1]) + (q[2] - p[2]) * (r[2] - p[2])) /
                 (hypot(q[1] - p[1], q[2] - p[2]) * hypot(r[1] - p[1], r[2] - p[2]))
        cosine > cosd(20) && push!(problems, "leg $n lies along the link $node-$x")
    end
    return problems
end

# A random loop-free graph with `numnodes` nodes; every leaf has sites
function random_graph(numnodes::Int)
    graph = LFTNGraph{LFTNNode}()
    addnode!(graph, (1, 1))
    for jj = 2 : numnodes
        addedge!(graph, (1, rand(1 : jj - 1)), (1, jj))
    end
    site_to_node = Dict{Int, LFTNNode}()
    n = 0
    for jj in randperm(numnodes)
        node = (1, jj)
        numsites = length(graph[node]) == 1 ? rand(1 : 3) : rand(0 : 2)
        for _ = 1 : numsites
            site_to_node[n += 1] = node
        end
    end
    return graph, site_to_node
end

count_class(svg, class) = count("class=\"$class\"", svg)

# The bond dimensions written on the links, sorted
written_dims(svg) = sort([parse(Int, m[1]) for m in eachmatch(r"class=\"dim\"[^>]*>(\d+)<", svg)])

@testset "Drawings of networks" begin

    @testset "The graph functions are recognized" begin
        @test layout_of(chain_graph(8)...)[1] == :chain
        @test layout_of(chain_graph(3)...)[1] == :chain
        for N in (5, 8, 12, 16)
            @test layout_of(binary_tree_graph(N)...)[1] == :bttn
        end
        @test layout_of(binary_tree_graph(8; topsites = 2)...)[1] == :bttn
        @test layout_of(binary_tree_graph(4; topsites = 1)...)[1] == :bttn
        @test layout_of(fork_graph([4, 4, 4])...)[1] == :fork
        @test layout_of(fork_graph([2, 1, 3, 4])...)[1] == :fork
        @test layout_of(star_graph([3, 3, 3]; centersites = 1)...)[1] == :star
        @test layout_of(star_graph([2, 3, 2, 3, 2])...)[1] == :star

        # The same graph built by hand
        g = graph_from_edges([((1, jj), (1, jj + 1)) for jj = 1 : 5])
        @test layout_of(g, Dict(n => (1, clamp(n - 1, 1, 6)) for n = 1 : 8))[1] == :chain

        # Changed graphs, or sites in another order, are drawn as trees
        g, sn = fork_graph([4, 4, 4])
        attach_node!(g, sn, (5, 1), (3, 3); sites = [13])
        @test layout_of(g, sn)[1] == :tree
        g, sn = chain_graph(8)
        sn[1], sn[8] = sn[8], sn[1]
        @test layout_of(g, sn)[1] == :tree
        @test layout_of(binary_tree_graph(8)...; layout = :tree)[1] == :tree
    end

    @testset "No crossings and no overlaps" begin
        graphs = Any[chain_graph(N) for N in (2, 3, 4, 8)]
        append!(graphs, [binary_tree_graph(N) for N = 2 : 20])
        append!(graphs, [binary_tree_graph(N; topsites = t) for N in (3, 5, 8, 13) for t in (1, 2)])
        append!(graphs, [fork_graph(a) for a in ([4, 4, 4], [2, 1, 3, 4], [1], [5], [1, 2, 6])])
        append!(graphs, [star_graph(a; centersites = c)
                         for (a, c) in (([3, 3, 3], 1), ([3, 3, 3], 0), ([2, 3, 2, 3, 2], 2),
                                        ([3, 1, 2, 3, 3, 2, 3, 2], 3), ([1, 1], 0), ([4], 2),
                                        ([2, 2, 2, 2], 5))])
        for (g, sn) in graphs, layout in (:auto, :tree)
            _, nodepos, sitepos = layout_of(g, sn; layout)
            @test sort(collect(keys(nodepos))) == sort(collect(g.nodes))
            @test sort(collect(keys(sitepos))) == sort(collect(keys(sn)))
            problems = layout_problems(g, sn, nodepos, sitepos)
            @test isempty(problems)
            isempty(problems) || @info "Layout problems" layout g problems
        end

        Random.seed!(1234)
        for numnodes in repeat([2, 5, 10, 20, 35], inner = 6)
            g, sn = random_graph(numnodes)
            root = rand(collect(g.nodes))
            for r in (nothing, root)
                _, nodepos, sitepos = layout_of(g, sn; layout = :tree, root = r)
                problems = layout_problems(g, sn, nodepos, sitepos)
                @test isempty(problems)
                isempty(problems) || @info "Layout problems" g sn r problems
            end
        end

        # The root is on top, and every other node below its neighbor towards the root
        g, sn = random_graph(15)
        root = first(sort(collect(g.nodes)))
        _, nodepos, _ = layout_of(g, sn; layout = :tree, root)
        distances, parents = bfs(g, root)
        @test all(nodepos[x][2] < nodepos[parents[x]][2] for x in g.nodes if x != root)
    end

    @testset "Networks, operators and graphs" begin
        Random.seed!(1234)
        sites = siteinds("S=1/2", 12; conserve_qns = true)
        psi = random_lftn(sites, fork_graph([4, 4, 4])...; linkdims = 8, qn = QN("Sz", 0))
        svg = draw_network(psi).svg
        numlinks = length(psi.graph.nodes) - 1
        @test startswith(svg, "<svg") && endswith(svg, "</svg>\n")
        @test count_class(svg, "node") == length(psi.graph.nodes) == count("<circle", svg)
        @test count_class(svg, "link") == numlinks
        @test count_class(svg, "leg") == count_class(svg, "site") == 12
        @test count("<text", svg) == count("</text>", svg)
        @test written_dims(svg) == linkdims_of(psi)
        @test count_class(svg, "qn") == 1 && occursin(">QN<", svg)
        @test count(TNL._SVG_COLORS.center, svg) == 1
        @test occursin(">(2, 1)<", svg)

        # The directions of the indices: an arrowhead on every link and leg, at the end that
        # the index points to
        out(ind) = ITensors.dir(ind) == ITensors.Out
        arrows = TNL._index_arrows(psi)
        @test count_class(svg, "arrow") == 12 + numlinks + 1
        @test all(arrows.sites[n] == out(commonind(psi[sitenode(psi, n)], sites[n]))
                  for n = 1 : 12)
        @test all(out(commonind(psi[to == a ? b : a], psi[to])) &&
                  !out(commonind(psi[to], psi[to == a ? b : a])) for ((a, b), to) in arrows.links)
        @test arrows.qn == out(only(filter(hastags("QN"), inds(psi[qnnode(psi)]))))
        _, nodepos, sitepos = TNL._network_layout(psi.graph, psi.nodesites, :auto, nothing)
        tip(p) = "points=\"$(TNL._svgnum(37.8 * p[1])),$(TNL._svgnum(-37.8 * p[2])) "
        # The site indices point out of their nodes: the tips are at the ends of the legs
        @test all(n -> occursin(tip(sitepos[n]), svg), 1 : 12)
        # A link: the tip just outside the node it points to
        for ((a, b), to) in arrows.links
            from = to == a ? b : a
            p, q = nodepos[to], nodepos[from]
            dist = hypot(q[1] - p[1], q[2] - p[2])
            r = 0.4 + 2 / 37.8
            @test occursin(tip((p[1] + r * (q[1] - p[1]) / dist, p[2] + r * (q[2] - p[2]) / dist)),
                           svg)
        end
        @test count("fill=\"$(TNL._SVG_COLORS.qn)\"/>", svg) == 1     # the QN arrow is red
        @test count_class(draw_network(psi; arrows = false).svg, "arrow") == 0

        # A dense network, its orthogonality center moved, and the options
        sites = siteinds("S=1", 9)
        psi = random_bttn(sites; linkdims = 3)
        oc = first(filter(!=(orthocenter(psi)), sort(collect(psi.graph.nodes))))
        orthogonalize!(psi, oc)
        svg = draw_network(psi).svg
        @test count_class(svg, "qn") == 0 && count_class(svg, "arrow") == 0
        _, nodepos, _ = TNL._network_layout(psi.graph, psi.nodesites, :auto, nothing)
        m = match(Regex("cx=\"([-.\\d]+)\" cy=\"([-.\\d]+)\" r=\"[.\\d]+\" fill=\"" *
                        TNL._SVG_COLORS.center), svg)
        @test parse(Float64, m[1]) ≈ 37.8 * nodepos[oc][1] atol = 0.1
        @test parse(Float64, m[2]) ≈ -37.8 * nodepos[oc][2] atol = 0.1
        svg = draw_network(psi; nodelabels = false, sitelabels = false, linkdims = false).svg
        @test count_class(svg, "site") == count_class(svg, "dim") == 0
        @test !occursin(">(1, 1)<", svg)
        @test count_class(svg, "leg") == 9
        small, large = draw_network(psi).svg, draw_network(psi; scale = 2).svg
        width(s) = parse(Float64, match(r"width=\"([\d.]+)\"", s)[1])
        @test 1.9 < width(large) / width(small) < 2.1

        # An operator with QNs: squares and double legs, no orthogonality center, no arrows
        os = OpStrings()
        for j = 1 : 7
            os += 1.0, "Sz" => j, "Sz" => j + 1
        end
        sites = siteinds("S=1/2", 8; conserve_qns = true)
        H = LFTNO(os, sites, star_graph([3, 3, 2])...)
        svg = draw_network(H).svg
        @test count("<rect class=\"node\"", svg) == length(H.graph.nodes)
        @test count("<circle", svg) == 0
        @test count_class(svg, "leg") == 8
        @test written_dims(svg) == linkdims_of(H)
        @test count_class(svg, "qn") == 0 && !occursin(TNL._SVG_COLORS.center, svg)
        @test count_class(svg, "arrow") == 0
        # `arrows` does not apply to an operator, and is ignored
        @test draw_network(H; arrows = false).svg == svg

        # A graph: no bond dimensions
        g, sn = binary_tree_graph(8; topsites = 1)
        svg = draw_network(g, sn).svg
        @test count_class(svg, "dim") == 0 && count_class(svg, "site") == 9
        @test count_class(svg, "link") == length(g.nodes) - 1
    end

    @testset "Display, files and errors" begin
        d = draw_network(fork_graph([3, 3])...)
        @test d isa NetworkDrawing
        @test repr(MIME("image/svg+xml"), d) == d.svg
        @test showable(MIME("image/svg+xml"), d)
        @test occursin("NetworkDrawing", sprint(show, d))
        @test occursin("NetworkDrawing", repr(MIME("text/plain"), d))
        mktempdir() do dir
            file = joinpath(dir, "fork.svg")
            write(file, d)
            @test read(file, String) == d.svg
        end

        g, sn = chain_graph(6)
        @test_throws "`layout` must be" draw_network(g, sn; layout = :radial)
        @test_throws "is not in the graph" draw_network(g, sn; layout = :tree, root = (5, 5))
        @test_throws "`scale` must be positive" draw_network(g, sn; scale = 0)
        loop = copy(g)
        addedge!(loop, (1, 1), (1, 4))
        @test_throws "not connected or has loops" draw_network(loop, sn)
        @test_throws "is not in the graph" draw_network(g, Dict(1 => (1, 1), 2 => (7, 7)))
        @test_throws MethodError draw_network(g, sn; colour = :red)
        # Options that do not apply to a graph are ignored
        @test draw_network(g, sn; linkdims = false, arrows = false).svg ==
              draw_network(g, sn).svg
    end
end
