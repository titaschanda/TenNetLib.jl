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
