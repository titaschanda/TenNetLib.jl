# Loop-free networks: DMRG on graphs other than the binary tree and with other sweep paths,
# against exact diagonalization

include("helpers.jl")

# A depth-first path from `root`
function dfs_path(g::LFTNGraph{LFTNNode}, root::LFTNNode)::Vector{LFTNNode}
    path = LFTNNode[]
    function visit(n, parent)
        push!(path, n)
        for m in sort(collect(g[n]))
            m != parent && visit(m, n)
        end
    end
    visit(root, LFTNNode())
    return path
end

@testset "Loop-free networks: DMRG on other graphs" begin

    @testset "Other graphs and sweep paths ($name)" for (name, edges, sn, N, ownpath) in
        (("star, own path", [((1, k), (2, 1)) for k = 1 : 4],
          Dict(jj => (1, (jj + 1) ÷ 2) for jj = 1 : 8), 8, true),
         ("chain", [((1, jj), (1, jj + 1)) for jj = 1 : 5],
          Dict(jj => (1, clamp(jj - 1, 1, 6)) for jj = 1 : 8), 8, false),
         ("site on the center", [((1, 1), (2, 1)), ((1, 2), (2, 1)), ((1, 3), (2, 1))],
          Dict(1 => (1, 1), 2 => (1, 1), 3 => (1, 2), 4 => (1, 2), 5 => (2, 1),
               6 => (1, 3), 7 => (1, 3), 8 => (1, 3), 9 => (1, 3), 10 => (1, 3)), 10, false))

        Random.seed!(1234)
        g = graph_from_edges(edges)
        terms = heisenberg(N; J2 = 0.3)
        s = siteinds("S=1/2", N; conserve_qns = true)
        e, v = exact_lowest(terms, removeqns.(s); sector = [("Sz", 0.0)])
        psi0 = random_lftn(s, g, sn; linkdims = 4, qn = QN("Sz", 0))
        @test psi0 isa LFTN
        path = ownpath ? dfs_path(g, minimum(g.nodes)) : default_sweeppath(psi0)
        en, psi = ground_state(psi0, coupling_model(terms, s); sweeppath = path)
        @test abs(en - e[1]) < ETOL
        @test fidelity(statevector(psi), v[:, 1]) > 1 - 1e-6
    end

end
