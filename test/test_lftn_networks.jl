# Loop-free networks: graphs, generators, types, orthogonality, overlaps and sums, against
# the exact state vectors; the operators on other graphs, their compression and errors

include("helpers.jl")

# Graphs other than the binary tree, with the node of each site and the number of sites
function other_graphs()
    star = (graph_from_edges([((1, k), (2, 1)) for k = 1 : 4]),
            Dict(jj => (1, (jj + 1) ÷ 2) for jj = 1 : 8), 8)
    chain = (graph_from_edges([((1, jj), (1, jj + 1)) for jj = 1 : 5]),
             Dict(jj => (1, clamp(jj - 1, 1, 6)) for jj = 1 : 8), 8)
    uneven = (graph_from_edges([((1, 1), (2, 1)), ((1, 2), (2, 1)), ((1, 3), (2, 1)),
                                ((2, 1), (2, 2))]),
              Dict(1 => (1, 1), 2 => (1, 1), 3 => (1, 2), 4 => (1, 2), 5 => (2, 1),
                   6 => (1, 3), 7 => (1, 3), 8 => (2, 2), 9 => (2, 2)), 9)
    return [("star", star...), ("chain", chain...), ("uneven", uneven...)]
end

@testset "Loop-free networks" begin

    @testset "Ready-made graphs and building blocks" begin
        Random.seed!(1234)
        g, sn = binary_tree_graph(8; topsites = 2)
        @test g[(3, 1)] == Set([(2, 1), (2, 2)]) && !isneighbor(g, (2, 1), (2, 2))
        @test sn[9] == sn[10] == (3, 1)
        g, sn = fork_graph([4, 4, 4])
        @test sort(collect(g.nodes)) == [(aa, jj) for aa = 1 : 3 for jj = 1 : 3]
        @test [sn[n] for n = 1 : 4] == [(1, 1), (1, 2), (1, 3), (1, 3)]
        @test isneighbor(g, (1, 1), (2, 1)) && isneighbor(g, (2, 1), (3, 1))
        g, sn = fork_graph([3, 2, 3])
        @test sn[4] == sn[5] == (2, 1)
        g, sn = star_graph([3, 3, 3]; centersites = 1)
        @test sn[1] == (4, 1) && length(g[(4, 1)]) == 3
        @test [sn[n] for n = 2 : 4] == [(1, 1), (1, 2), (1, 2)]
        g, sn = chain_graph(8)
        @test [sn[n] for n = 1 : 8] ==
              [(1, 1), (1, 1), (1, 2), (1, 3), (1, 4), (1, 5), (1, 6), (1, 6)]
        @test all(jj -> isneighbor(g, (1, jj), (1, jj + 1)), 1 : 5)

        g, sn = binary_tree_graph(8)
        attach_node!(g, sn, (1, 5), (2, 2); sites = [9])
        @test sn[9] == (1, 5) && isneighbor(g, (1, 5), (2, 2))
        @test attach_chain!(g, sn, (2, 1), [10, 11, 12, 13]; layer = 4) ==
              [(4, 1), (4, 2), (4, 3)]
        @test isneighbor(g, (2, 1), (4, 1)) && sn[12] == sn[13] == (4, 3)
        @test attach_chain!(g, sn, (4, 3), [14]; layer = 4) == [(4, 4)]
        insert_node!(g, sn, (3, 1), (2, 1), (2, 2); sites = [15])
        @test !isneighbor(g, (2, 1), (2, 2)) && sn[15] == (3, 1)
        @test !has_cycle(g) && length(sn) == 15

        @test_throws ErrorException attach_node!(g, sn, (1, 5), (2, 2))
        @test_throws ErrorException attach_node!(g, sn, (9, 9), (8, 8))
        @test_throws ErrorException attach_node!(g, sn, (0, 3), (2, 2))
        @test_throws ErrorException attach_node!(g, sn, (9, 9), (2, 2); sites = [1])
        @test_throws ErrorException attach_node!(g, sn, (9, 9), (2, 2); sites = [16, 16])
        @test_throws ErrorException insert_node!(g, sn, (9, 9), (1, 1), (1, 2))
        @test_throws ErrorException attach_chain!(g, sn, (2, 1), Int[]; layer = 5)
        @test_throws ErrorException attach_chain!(g, sn, (2, 1), [16]; layer = 0)
        @test_throws ErrorException fork_graph(Int[])
        @test_throws ErrorException fork_graph([2, 0])
        @test_throws ErrorException star_graph([2]; centersites = -1)
        @test_throws ErrorException chain_graph(1)
        @test_throws ErrorException binary_tree_graph(8; topsites = -1)

        # Lookups in graphs and networks
        g, sn = binary_tree_graph(8)
        @test getnodes(g) == g.nodes && getnodes(g) !== g.nodes
        dist, parent = bfs(g, (1, 1))
        @test dist[(1, 1)] == 0 && dist[(2, 1)] == 1 && dist[(1, 4)] == 3
        @test parent[(2, 1)] == (1, 1)
        @test nextnode_in_path(g, (1, 1), (1, 4)) == (2, 1)
        @test nextnode_in_path(g, (1, 1), (1, 4), 2) == (2, 2)
        psi = random_bttn(siteinds("S=1/2", 8); linkdims = 2)
        @test issetequal(findnodes(psi, siteinds(psi)[1 : 4]), unique(sitenodes(psi, 1 : 4)))
        @test length(unique(sitenodes(psi, 1 : 4))) == 2

        # Default binary trees: three legs per node; the sweep path visits each node once,
        # each node after a neighbor
        for N = 4 : 40
            g, sn = binary_tree_graph(N)
            @test all(n -> length(g[n]) + count(==(n), values(sn)) == 3, g.nodes)
            path = default_sweeppath(random_bttn(siteinds("S=1/2", N); linkdims = 2))
            @test length(path) == length(g.nodes) && issetequal(path, g.nodes)
            @test all(k -> any(j -> isneighbor(g, path[j], path[k]), 1 : k - 1), 2 : length(path))
        end
    end

    @testset "Random networks" begin
        N = 8
        sq = siteinds("S=1/2", N; conserve_qns = true)
        se = siteinds("Electron", 6; conserve_qns = true)
        fg, fs = fork_graph([3, 3, 2])
        fg6, fs6 = fork_graph([2, 2, 2])
        for seed = 1 : 4, ld in (1, 2, 3)
            Random.seed!(seed)
            for (p, ok) in ((random_bttn(sq; linkdims = ld, qn = QN("Sz", 0)), QN("Sz", 0)),
                            (random_lftn(sq, fg, fs; linkdims = ld, qn = QN("Sz", 2)), QN("Sz", 2)),
                            (random_lftn(se, fg6, fs6; linkdims = ld,
                                         qn = QN(("Nf", 6, -1), ("Sz", 0))), nothing))
                @test abs(norm(p) - 1) < 1e-12
                @test abs(norm(statevector(p)) - 1) < 1e-10
                @test maxlinkdim(p) <= ld
                @test orthocenter(p) in p.graph.nodes
                # Every weight in the sector of the network
                if isnothing(ok)
                    sde = removeqns.(se)
                    w = charge_weights(statevector(p), sde, collect(1 : 6), electron_number)
                    @test abs(get(w, 6, 0.0) - 1) < 1e-10
                    w = charge_weights(statevector(p), sde, collect(1 : 6), electron_spin)
                    @test abs(get(w, 0, 0.0) - 1) < 1e-10
                    @test TNL._global_qn(p) == QN(("Nf", 6, -1), ("Sz", 0))
                else
                    w = charge_weights(statevector(p), removeqns.(sq), collect(1 : N), spin_charge)
                    @test abs(get(w, val(ok, "Sz"), 0.0) - 1) < 1e-10
                    @test TNL._global_qn(p) == ok
                end
            end
        end
        # Larger bond dimensions still reach linkdims, within the sectors
        p = random_bttn(sq; linkdims = 8, qn = QN("Sz", 0))
        @test 4 < maxlinkdim(p) <= 8
        @test maxlinkdim(random_bttn(removeqns.(sq); linkdims = 8)) == 8
        # Errors and warnings
        @test_throws ErrorException random_bttn(sq; linkdims = 4, qn = QN("Sz", 20))
        @test_throws ErrorException random_bttn(sq; linkdims = 4, qn = QN("Sz", 1))
        g = graph_from_edges([((1, 1), (3, 1)), ((3, 1), (1, 2))])
        sn = Dict(jj => (jj <= 4 ? (1, 1) : (1, 2)) for jj = 1 : 8)
        @test_logs (:warn, r"has only 2 legs") match_mode=:any random_lftn(sq, g, sn;
                                                                           linkdims = 4,
                                                                           qn = QN("Sz", 0))
        leafy = graph_from_edges([((1, k), (2, 1)) for k = 1 : 5])
        @test_throws ErrorException random_lftn(sq, leafy, Dict(jj => (1, (jj + 1) ÷ 2)
                                                                 for jj = 1 : N);
                                                linkdims = 4, qn = QN("Sz", 0))
        reserved = graph_from_edges([((0, 1), (1, 1))])
        @test_throws ErrorException random_lftn(sq, reserved,
                                                Dict(jj => (jj <= 4 ? (0, 1) : (1, 1))
                                                     for jj = 1 : N);
                                                linkdims = 4, qn = QN("Sz", 0))
        # The cap of each link before the reduction to linkdims: at every node, the product of
        # the caps of its links (all but the smallest, for a node without sites) and of its
        # site dimensions fits in an Int
        for (g, sn) in (star_graph([31, 31, 31, 31]), fork_graph([20, 20, 20]),
                        star_graph([3, 3, 3]; centersites = 3))
            for sitetype in ("S=1/2", "Electron")
                s = siteinds(sitetype, length(sn); conserve_qns = true)
                for node in g.nodes
                    sitedims = prod(big(dim(s[n])) for (n, x) in sn if x == node; init = big(1))
                    caps = sort([big(TNL._qn_link_cap(s, g, sn, node, x)) for x in g[node]])
                    linkprod = sitedims == 1 ? prod(caps[2 : end]; init = big(1)) : prod(caps)
                    @test linkprod * sitedims < typemax(Int)
                end
            end
        end
        # A node of degree four limits only its own links
        g, sn = star_graph([31, 31, 31, 31])
        s = siteinds("S=1/2", length(sn); conserve_qns = true)
        center = only(filter(n -> length(g[n]) == 4, g.nodes))
        @test TNL._qn_link_cap(s, g, sn, center, first(g[center])) == 1 << 20
        leaf = first(filter(n -> length(g[n]) == 1, g.nodes))
        @test TNL._qn_link_cap(s, g, sn, leaf, only(g[leaf])) == 1 << 30
        g, sn = binary_tree_graph(N)
        @test TNL._qn_link_cap(sq, g, sn, (1, 1), (2, 1)) == 1 << 30
    end

    @testset "Types and lookups (qn = $qn)" for qn in (true, false)
        Random.seed!(1234)
        N = 10
        s = siteinds("S=1/2", N; conserve_qns = qn)
        psi = random_bttn(s; linkdims = 4, qn = QN("Sz", 0))
        @test psi isa BTTN && psi isa AbstractLFTN
        @test numlayers(psi) == 3
        @test default_sweeppath(psi)[1] == (numlayers(psi), 1)
        lpsi = LFTN(psi)
        @test lpsi isa LFTN && lpsi.tensors == psi.tensors
        @test BTTN(lpsi) isa BTTN && numlayers(BTTN(lpsi)) == numlayers(psi)
        @test issetequal(default_sweeppath(lpsi), getgraph(psi).nodes)
        # A star is a loop-free network, but not a binary tree
        g = graph_from_edges([((1, k), (2, 1)) for k = 1 : 5])
        star = random_lftn(s, g, Dict(jj => (1, (jj + 1) ÷ 2) for jj = 1 : N);
                           linkdims = 4, qn = QN("Sz", 0))
        @test_throws ErrorException BTTN(star)
        # The same graph as a binary tree, but the layers are not labelled from the bottom
        g2 = graph_from_edges([((1, 1), (1, 2)), ((2, 1), (1, 1)), ((2, 2), (1, 1)),
                               ((2, 3), (1, 2)), ((2, 4), (1, 2))])
        s8 = siteinds("S=1/2", 8; conserve_qns = qn)
        @test_throws ErrorException BTTN(random_lftn(s8, g2, Dict(jj => (2, (jj + 1) ÷ 2)
                                                                  for jj = 1 : 8);
                                                     linkdims = 4, qn = QN("Sz", 0)))
        # Lookups
        @test all(hasnode(psi, x) for x in getgraph(psi).nodes)
        @test !hasnode(psi, (9, 9))
        @test all(n in nodesites(psi, sitenode(psi, n)) for n = 1 : N)
        @test sitenodes(psi, 1 : N) == [sitenode(psi, n) for n = 1 : N]
        @test sitenode(psi, 3) == findnode(psi, siteind(psi, 3))
        top = ((numlayers(psi), 1), (numlayers(psi), 2))
        @test linkind(psi, top...) == commonind(psi[top[1]], psi[top[2]])
        leaf = first(sort(collect(getgraph(psi).nodes)))
        @test leaf[1] == 1
        @test_throws ErrorException linkind(psi, leaf, top[2])
        @test qn ? hastags(only(filter(hastags("QN"), inds(psi[qnnode(psi)]))), "QN") :
            isnothing(qnnode(psi))
        @test length(psi) == numsites(psi) == N
        @test siteinds(psi) == s
    end

    @testset "Site and link indices" begin
        s = siteinds("S=1/2", 5)
        g, sn = chain_graph(5)
        p = random_lftn(s, g, sn; linkdims = 2)
        t = copy(p.tensors)
        t[sn[5]] *= onehot(s[1] => 1)
        @test_throws "More than one tensor" LFTN(s, g, t, orthocenter(p))
        @test_throws "distinct" random_lftn([s[1:4]; s[1]], g, sn; linkdims = 2)
        @test_throws "distinct" LFTN([s[1:4]; s[1]], g, p.tensors, orthocenter(p))
        t = copy(p.tensors)
        i = Index(2, "extra")
        # The index on one node, on two nodes that are not neighbors, then on three nodes
        for (node, msg) in ((sn[1], "neither a site nor a link"),
                            (sn[5], "not neighbors"),
                            (sn[3], "more than two tensors"))
            t[node] *= onehot(i => 1)
            @test_throws msg LFTN(s, g, t, orthocenter(p))
        end
        @test_throws "reserved" attach_node!(g, sn, LFTNNode(), sn[1]; sites = [6])
        g2 = LFTNGraph{LFTNNode}()
        addnode!(g2, LFTNNode())
        sn2 = Dict(n => LFTNNode() for n = 1 : 5)
        @test_throws "reserved" random_lftn(s, g2, sn2; linkdims = 2)

        b = random_bttn(s[1:4]; linkdims = 2)
        t = copy(b.tensors)
        t[(1, 1)] *= onehot(i => 1)
        @test_throws "neither a site nor a link" BTTN(b.sites, b.graph, t, orthocenter(b))
    end

    @testset "The LFTN constructor checks the structure" begin
        Random.seed!(1234)
        s = siteinds("S=1/2", 8; conserve_qns = true)
        psi = random_bttn(s; linkdims = 2, qn = QN("Sz", 0))
        p = LFTN(psi.sites, copy(psi.graph), copy(psi.tensors), orthocenter(psi))
        @test norm(statevector(p) - statevector(psi)) < 1e-12
        @test p.nodesites == psi.nodesites
        @test_throws ErrorException LFTN(psi.sites, copy(psi.graph),
                                         Dict(k => v for (k, v) in psi.tensors if k != (2, 1)),
                                         orthocenter(psi))
        g2 = copy(psi.graph)
        removeedge!(g2, (1, 1), (2, 1))
        @test_throws ErrorException LFTN(psi.sites, g2, copy(psi.tensors), orthocenter(psi))
        @test_throws ErrorException LFTN(psi.sites, copy(psi.graph), copy(psi.tensors), (9, 9))
        # Two leaves under different parents exchanged
        t = copy(psi.tensors)
        t[(1, 1)], t[(1, 3)] = t[(1, 3)], t[(1, 1)]
        @test_throws ErrorException LFTN(psi.sites, copy(psi.graph), t, orthocenter(psi))
        # A tensor on a node outside of the graph
        t = copy(psi.tensors)
        t[(7, 7)] = ITensor(1.0)
        @test_throws ErrorException LFTN(psi.sites, copy(psi.graph), t, orthocenter(psi))
        # Without the dummy QN index
        t = copy(psi.tensors)
        q = only(filter(hastags("QN"), inds(t[qnnode(psi)])))
        t[qnnode(psi)] = t[qnnode(psi)] * onehot(dag(q) => 1)
        @test_throws ErrorException LFTN(psi.sites, copy(psi.graph), t, orthocenter(psi))
        # The same checks for a BTTN
        @test BTTN(psi.sites, copy(psi.graph), copy(psi.tensors), orthocenter(psi)) isa BTTN
        @test_throws ErrorException BTTN(psi.sites, copy(psi.graph), copy(psi.tensors), (9, 9))
        @test_throws ErrorException BTTN(psi.sites, copy(psi.graph), t, orthocenter(psi))
    end

    @testset "Orthogonality center, QN node and normalization (qn = $qn)" for qn in (true, false)
        Random.seed!(1234)
        s = siteinds("S=1/2", 10; conserve_qns = qn)
        psi = random_bttn(s; linkdims = 4, qn = QN("Sz", 0))
        v = statevector(psi)
        for node in getgraph(psi).nodes
            p = copy(psi)
            orthogonalize!(p, node)
            @test orthocenter(p) == node
            @test norm(statevector(p) - v) < 1e-12
            @test abs(norm(p[node]) - 1) < 1e-12
        end
        leaf = minimum(getgraph(psi).nodes)
        p = copy(psi)
        orthogonalize!(p, leaf; full = true)
        @test orthocenter(p) == leaf && norm(statevector(p) - v) < 1e-12
        # Truncation of the links on the way
        p = copy(psi)
        orthogonalize!(p, leaf; maxdim = 2)
        @test dim(linkind(p, leaf, only(getgraph(p)[leaf]))) <= 2
        # normalize!
        p = 3.0 * copy(psi)
        @test abs(norm(p) - 3) < 1e-12
        normalize!(p)
        @test norm(statevector(p) - v) < 1e-12
        if qn
            # move_qnnode!: the state does not change, the dummy index moves
            p = copy(psi)
            move_qnnode!(p, leaf)
            @test qnnode(p) == leaf && norm(statevector(p) - v) < 1e-12
            @test orthocenter(p) == orthocenter(psi)
        else
            @test_throws ErrorException move_qnnode!(copy(psi), leaf)
        end
    end

    @testset "Overlaps, norms and sums" begin
        Random.seed!(1234)
        g, sn = fork_graph([3, 3, 3])
        s = siteinds("S=1/2", 9; conserve_qns = true)
        mk() = random_lftn(s, g, sn; linkdims = 4, qn = QN("Sz", 1))
        p1, p2, p3 = mk(), mk(), mk()
        v1, v2, v3 = statevector(p1), statevector(p2), statevector(p3)
        other = random_lftn(s, g, sn; linkdims = 4, qn = QN("Sz", 3))
        @test abs(inner(p1, p2) - dot(v1, v2)) < 1e-12
        @test abs(inner(p2, p1) - conj(inner(p1, p2))) < 1e-12
        @test inner(other, p1) == 0
        q = copy(p1)
        q.orthocenter = LFTNNode()
        @test abs(norm(q) - norm(v1)) < 1e-12
        # The dummy QN index on another node of one of them
        move_qnnode!(p2, first(setdiff(p2.graph.nodes, [qnnode(p1)])))
        @test abs(inner(p1, p2) - dot(v1, v2)) < 1e-12
        r = +(p1, 0.5 * p2, p3)
        @test relerr(statevector(r), v1 + 0.5 * v2 + v3) < 1e-10
        @test typeof(r) == typeof(p1)
        @test relerr(statevector(p1 - p2), v1 - v2) < 1e-10
        @test relerr(statevector(-p1), -v1) < 1e-12
        @test norm(statevector(p1 - p1)) < 1e-10
        q = copy(p1)
        q += p2
        @test relerr(statevector(q), v1 + v2) < 1e-10
        q = copy(p1)
        q -= p2
        @test relerr(statevector(q), v1 - v2) < 1e-10
        q = copy(p1)
        add!(q, p2; maxdim = 2)
        @test maxlinkdim(q) <= 2
        @test maxlinkdim(-(p1, p2; maxdim = 2)) <= 2
        # Dense networks
        sd = removeqns.(s)
        d1, d2 = random_lftn(sd, g, sn; linkdims = 3), random_lftn(sd, g, sn; linkdims = 3)
        @test relerr(statevector(d1 + d2), statevector(d1) + statevector(d2)) < 1e-10
        # Errors: another sector, another graph, with and without QNs
        @test_throws ErrorException p1 + other
        @test_throws ErrorException p1 + d1
        @test_throws ErrorException inner(p1, d1)
        @test_throws ErrorException p1 + random_bttn(s; linkdims = 3, qn = QN("Sz", 1))
        @test_throws ErrorException inner(p1, random_bttn(s; linkdims = 3, qn = QN("Sz", 1)))
    end

    @testset "Operators on other graphs" begin
        Random.seed!(1234)
        for (name, g, sn, N) in other_graphs()
            s = siteinds("S=1/2", N; conserve_qns = true)
            terms = long_range(N)
            H = LFTNO(opstrings(terms), s, g, sn)
            @test H isa LFTNO && H isa AbstractLFTNO
            psi = random_lftn(s, g, sn; linkdims = 4, qn = QN("Sz", isodd(N) ? 1 : 0))
            v = statevector(psi)
            @test abs(inner(psi, H, psi) - dot(v, exact_matrix(terms, removeqns.(s)) * v)) < 1e-10
        end
        g, sn, N = other_graphs()[1][2 : 4]
        @test LFTNO(opstrings(long_range(N)), siteinds("S=1/2", N; conserve_qns = true),
                    g, sn).root == (2, 1)
        # The root is the central node used by the sweeps: of two, the smaller one
        g, sn = fork_graph([8, 8])
        @test LFTNO(opstrings(long_range(16)), siteinds("S=1/2", 16), g, sn).root == (1, 1) ==
              first(default_sweeppath(random_lftn(siteinds("S=1/2", 16), g, sn; linkdims = 2)))
        # A QN operator on a network without QNs raises an error
        g, sn, N = other_graphs()[3][2 : 4]
        s = siteinds("S=1/2", N; conserve_qns = true)
        H = LFTNO(opstrings(long_range(N)), s, g, sn)
        psi = random_lftn(removeqns.(s), g, sn; linkdims = 4)
        @test_throws "Only one of the network and the operator has QNs" inner(psi, H, psi)
        @test_throws "Only one of the network and the operator has QNs" apply(H, psi)
        @test_throws "Only one of the network and the operator has QNs" StateEnvs(psi, H)
    end

    @testset "Operators: compression, structure and errors" begin
        Random.seed!(1234)
        N = 24
        s = siteinds("S=1/2", N; conserve_qns = true)
        os = opstrings(long_range(N))
        Hexact = BTTNO(os, s; cutoff = 0.0)
        H = BTTNO(os, s)
        Hsmall = BTTNO(os, s; maxdim = 10)
        @test maxlinkdim(H) < maxlinkdim(Hexact) < 3 * N ÷ 2 + 2
        @test maxlinkdim(Hsmall) <= 12
        psi = random_bttn(s; linkdims = 6, qn = QN("Sz", 0))
        @test abs(inner(psi, H, psi) - inner(psi, Hexact, psi)) < 1e-8
        @test abs(inner(psi, Hsmall, psi) - inner(psi, Hexact, psi)) < 1e-2

        s = siteinds("S=1/2", 8; conserve_qns = true)
        os = opstrings(long_range(8))
        H = BTTNO(os, s)
        psi = random_bttn(s; linkdims = 4, qn = QN("Sz", 0))
        @test numsites(H) == 8 && numlayers(H) == numlayers(psi)
        @test getgraph(H) == getgraph(psi)
        @test all(nodesites(H, x) == nodesites(psi, x) for x in getgraph(psi).nodes)
        @test hastags(linkind(H, (1, 1), (2, 1)), "Link")
        @test_throws ErrorException linkind(H, (1, 1), (1, 2))
        @test H.root == (numlayers(H), 1)
        # Another structure, other sites, terms that change the QNs, sites out of range
        g, sn = fork_graph([4, 4])
        chain = random_lftn(s, g, sn; linkdims = 4, qn = QN("Sz", 0))
        @test_throws ErrorException inner(chain, H, chain)
        @test_throws ErrorException apply(H, chain)
        @test_throws ErrorException apply(H, psi; alg = "fit")
        @test_throws ErrorException BTTNO(opstrings([(1.0, [("S+", 1)])]), s)
        @test_throws ErrorException BTTNO(opstrings([(1.0, [("Sz", 9)])]), s)
        g, sn, N = other_graphs()[1][2 : 4]
        @test_throws ErrorException LFTNO(os, s, g, Dict(jj => (1, 1) for jj = 1 : N - 1))
        @test_throws ErrorException LFTNO(os, s, g, Dict(jj => (5, 5) for jj = 1 : N))
        loop = graph_from_edges([((1, 1), (1, 2)), ((1, 2), (1, 3)), ((1, 3), (1, 1))])
        @test_throws ErrorException LFTNO(os, s, loop, Dict(jj => (1, 1) for jj = 1 : N))
        apart = graph_from_edges([((1, 1), (1, 2)), ((1, 3), (1, 4))])
        @test_throws ErrorException LFTNO(os, s, apart, Dict(jj => (1, 1) for jj = 1 : N))
        leafy = graph_from_edges([((1, k), (2, 1)) for k = 1 : 5])
        @test_throws ErrorException LFTNO(os, s, leafy, sn)
        # A dense operator on a network with QNs
        psi = random_lftn(s, g, sn; linkdims = 4, qn = QN("Sz", 0))
        Hd = LFTNO(os, removeqns.(s), g, sn)
        @test_throws "Only one of the network and the operator has QNs" inner(psi, Hd, psi)
        @test_throws "Only one of the network and the operator has QNs" apply(Hd, psi)
        # Two networks of which only one has QNs
        pdense = random_lftn(removeqns.(s), g, sn; linkdims = 4)
        @test_throws "`inner()`: Only one of the networks has QNs" inner(psi, pdense)
        @test_throws "`+()`: Only one of the networks has QNs" psi + pdense
        @test_throws "`inner()`: Only one of the networks has QNs" inner(psi, LFTNO(os, psi), pdense)
    end
end
