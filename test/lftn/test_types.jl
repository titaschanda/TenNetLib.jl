include("common.jl")

# The network types, their conversions and the functions that look into them
@testset "Types and lookups" begin
    Random.seed!(1234)
    N = 10
    terms = heisenberg(N; J2 = 0.3)
    for useqn in (true, false)
        s = siteinds("S=1/2", N; conserve_qns = useqn)
        H = coupling_model(terms, s)
        psi = random_bttn(s; linkdims = 4, qn = QN("Sz", 0))

        @testset "BTTN and LFTN (qn=$useqn)" begin
            @test psi isa BTTN && psi isa AbstractLFTN
            @test numlayers(psi) == 3
            @test default_sweeppath(psi)[1] == (numlayers(psi), 1)
            lpsi = LFTN(psi)
            @test lpsi isa LFTN && lpsi.tensors == psi.tensors
            bpsi = BTTN(lpsi)
            @test bpsi isa BTTN && numlayers(bpsi) == numlayers(psi)
            @test issetequal(default_sweeppath(lpsi), getgraph(psi).nodes)
            # A star is a loop-free network, but not a binary tree
            g = graph_from_edges([((1, k), (2, 1)) for k = 1 : 5])
            star = random_lftn(s, g, Dict(jj => (1, (jj + 1) ÷ 2) for jj = 1 : N);
                               linkdims = 4, qn = QN("Sz", 0))
            @test_throws ErrorException BTTN(star)
            # Same graph, but the layers are not labelled from the bottom
            g2 = graph_from_edges([((1, 1), (1, 2)), ((2, 1), (1, 1)), ((2, 2), (1, 1)),
                                   ((2, 3), (1, 2)), ((2, 4), (1, 2))])
            sn2 = Dict(jj => (2, (jj + 1) ÷ 2) for jj = 1 : 8)
            s8 = siteinds("S=1/2", 8; conserve_qns = useqn)
            @test_throws ErrorException BTTN(random_lftn(s8, g2, sn2; linkdims = 4,
                                                         qn = QN("Sz", 0)))
        end

        @testset "Lookups (qn=$useqn)" begin
            @test all(hasnode(psi, x) for x in getgraph(psi).nodes)
            @test !hasnode(psi, (9, 9))
            @test all(n in nodesites(psi, sitenode(psi, n)) for n = 1 : N)
            @test sitenodes(psi, 1 : N) == [sitenode(psi, n) for n = 1 : N]
            @test sitenode(psi, 3) == findnode(psi, siteind(psi, 3))
            top = ((numlayers(psi), 1), (numlayers(psi), 2))
            @test linkind(psi, top...) == commonind(psi[top[1]], psi[top[2]])
            leaf = first(sort(collect(getgraph(psi).nodes)))
            @test leaf[1] == 1 && hasnode(psi, leaf)
            @test_throws ErrorException linkind(psi, leaf, top[2])
            @test useqn ? hastags(only(filter(hastags("QN"), inds(psi[qnnode(psi)]))), "QN") :
                isnothing(qnnode(psi))
            @test length(psi) == numsites(psi) == N
        end

        @testset "orthogonalize! and move_center! (qn=$useqn)" begin
            en, psi = dmrg1(psi, H, test_params(); outputlevel = 0)
            zz = measure(psi, ["Sz" => 1, "Sz" => N])
            for node in getgraph(psi).nodes
                p = copy(psi)
                orthogonalize!(p, node)
                @test orthocenter(p) == node
                @test abs(measure(p, ["Sz" => 1, "Sz" => N]) - zz) < 1e-10
            end
            p = copy(psi)
            leaf = first(sort(collect(getgraph(psi).nodes)))
            orthogonalize!(p, leaf; full = true)
            @test orthocenter(p) == leaf
            @test abs(measure(p, ["Sz" => 1, "Sz" => N]) - zz) < 1e-10

            # The environment at the center gives the energy, wherever the center is
            sysenv = StateEnvs(psi, H)
            @test sysenv isa StateEnvs{<:AbstractLFTNProjEnv}
            for node in getgraph(psi).nodes
                move_center!(sysenv, node)
                phi = sysenv.psi[node]
                @test abs(scalar(dag(phi) * product(sysenv, phi)) - en) < 1e-10
            end
            move_center!(sysenv, leaf; recalcEnv = true)
            phi = sysenv.psi[leaf]
            @test abs(scalar(dag(phi) * product(sysenv, phi)) - en) < 1e-10

            # The MPS methods do not accept a tree
            @test_throws MethodError fullsweep!(sysenv, eig_solver, 1, SweepData())
            @test_throws MethodError TDVPEngine(sysenv)
        end
    end
end
