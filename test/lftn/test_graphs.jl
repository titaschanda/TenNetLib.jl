include("common.jl")

# Networks on graphs other than the default binary tree. The first one also gives its own
# sweep path; the others use the default one.
function dfs_path(g, root)
    path = LFTNNode[]
    seen = Set{LFTNNode}()
    function visit(n)
        push!(path, n)
        push!(seen, n)
        for m in sort(collect(g[n]))
            m in seen || visit(m)
        end
    end
    visit(root)
    return path
end

function check_graph(N::Int, terms, g, sitenodes; ownpath::Bool = false)
    Random.seed!(1234)
    sd = siteinds("S=1/2", N)
    e_ed, v = ed_lowest(terms, sd; sector = [("Sz", 0.0)])
    zz = ed_expect(v[:, 1], [(1.0, [("Sz", 1), ("Sz", N)])], sd)
    for useqn in (true, false)
        s = siteinds("S=1/2", N; conserve_qns = useqn)
        psi0 = random_lftn(s, g, sitenodes; linkdims = 4, qn = QN("Sz", 0))
        @test psi0 isa LFTN
        path = ownpath ? dfs_path(g, first(sort(collect(g.nodes)))) : default_sweeppath(psi0)
        en, psi = dmrg1(psi0, coupling_model(terms, s), test_params(); sweeppath = path,
                        outputlevel = 0)
        if useqn
            @test abs(en - e_ed[1]) < ETOL
            @test abs(measure(psi, ["Sz" => 1, "Sz" => N]) - zz) < 1e-6
        else
            # Dense: the lowest level overall is the Sz = 0 singlet
            @test abs(en - e_ed[1]) < ETOL
        end
    end
end

@testset "Custom graphs" begin
    @testset "Star: four nodes with two sites each around one centre" begin
        g = graph_from_edges([((1, k), (2, 1)) for k = 1 : 4])
        check_graph(8, heisenberg(8), g, Dict(jj => (1, (jj + 1) ÷ 2) for jj = 1 : 8); ownpath = true)
    end
    @testset "Chain of nodes, one site per inner node" begin
        g = graph_from_edges([((1, jj), (1, jj + 1)) for jj = 1 : 5])
        sn = Dict(jj => (1, clamp(jj - 1, 1, 6)) for jj = 1 : 8)
        check_graph(8, heisenberg(8), g, sn)
    end
    @testset "Uneven tree with a site on the centre" begin
        g = graph_from_edges([((1, 1), (2, 1)), ((1, 2), (2, 1)), ((1, 3), (2, 1))])
        sn = Dict(1 => (1, 1), 2 => (1, 1), 3 => (1, 2), 4 => (1, 2), 5 => (2, 1),
                  6 => (1, 3), 7 => (1, 3), 8 => (1, 3), 9 => (1, 3), 10 => (1, 3))
        check_graph(10, heisenberg(10; J2 = 0.3), g, sn)
    end
    @testset "Node with two legs gives a warning" begin
        g = graph_from_edges([((1, 1), (3, 1)), ((3, 1), (1, 2))])
        sn = Dict(jj => (jj <= 4 ? (1, 1) : (1, 2)) for jj = 1 : 8)
        s = siteinds("S=1/2", 8; conserve_qns = true)
        @test_logs (:warn, r"has only 2 legs") match_mode=:any random_lftn(s, g, sn; linkdims = 4, qn = QN("Sz", 0))
    end
    @testset "Ready-made graphs: binary tree with a top node, fork, star, chain" begin
        g, sn = binary_tree_graph(8; topsites = 2)
        @test g[(3, 1)] == Set([(2, 1), (2, 2)]) && !isneighbor(g, (2, 1), (2, 2))
        @test sn[9] == sn[10] == (3, 1)
        check_graph(10, heisenberg(10; J2 = 0.3), g, sn)

        g, sn = fork_graph([4, 4, 4])
        @test sort(collect(g.nodes)) == [(aa, jj) for aa = 1 : 3 for jj = 1 : 3]
        @test [sn[n] for n = 1 : 4] == [(1, 1), (1, 2), (1, 3), (1, 3)]
        @test isneighbor(g, (1, 1), (2, 1)) && isneighbor(g, (2, 1), (3, 1))
        g, sn = fork_graph([3, 2, 3])
        @test sn[4] == sn[5] == (2, 1)
        check_graph(8, heisenberg(8), g, sn)

        g, sn = star_graph([3, 3, 3]; centersites = 1)
        @test sn[1] == (4, 1) && length(g[(4, 1)]) == 3
        @test [sn[n] for n = 2 : 4] == [(1, 1), (1, 2), (1, 2)]

        g, sn = chain_graph(8)
        @test [sn[n] for n = 1 : 8] ==
              [(1, 1), (1, 1), (1, 2), (1, 3), (1, 4), (1, 5), (1, 6), (1, 6)]
        @test all(jj -> isneighbor(g, (1, jj), (1, jj + 1)), 1 : 5)
    end

    @testset "Building blocks and errors" begin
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
    end

    @testset "Default graphs: three legs per node, path visits each node once" begin
        for N = 4 : 40
            g, sn = binary_tree_graph(N)
            @test all(n -> length(g[n]) + count(==(n), values(sn)) == 3, g.nodes)
            s = siteinds("S=1/2", N)
            path = default_sweeppath(random_bttn(s; linkdims = 2))
            @test length(path) == length(g.nodes) && issetequal(path, g.nodes)
        end
    end
end
