include("common.jl")

# Graphs other than the binary tree, with the node of each site
function lftno_graphs()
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

@testset "LFTNO" begin
    @testset "Same energies as CouplingModel at every center" begin
        Random.seed!(1234)
        for (name, g, sn, N) in lftno_graphs()
            s = siteinds("S=1/2", N; conserve_qns = true)
            terms = long_range(N)
            H = LFTNO(opstrings(terms), s, g, sn; cutoff = 0.0)
            @test H isa LFTNO && H isa AbstractLFTNO
            psi = random_lftn(s, g, sn; linkdims = 4, qn = QN("Sz", isodd(N) ? 1 : 0))
            @test max_energy_difference(psi, coupling_model(terms, s), H) < 1e-12
            oc = orthocenter(psi)
            se = StateEnvs(psi, coupling_model(terms, s))
            @test abs(inner(psi, H, psi) - scalar(dag(psi[oc]) * product(se, psi[oc]))) < 1e-12
            @test abs(inner(psi, LFTNO(opstrings(terms), psi), psi) - inner(psi, H, psi)) < 1e-12
        end
        # Dense, and complex fermions
        g, sn, N = lftno_graphs()[3][2:4]
        s = siteinds("S=1/2", N)
        psi = random_lftn(s, g, sn; linkdims = 4)
        H = LFTNO(opstrings(long_range(N)), s, g, sn; cutoff = 0.0)
        @test max_energy_difference(psi, coupling_model(long_range(N), s), H) < 1e-12
        s = siteinds("Fermion", N; conserve_qns = true)
        psi = random_lftn(s, g, sn; linkdims = 4, qn = QN(("Nf", 4, -1)))
        H = LFTNO(opstrings(complex_fermions(N)), s, g, sn; cutoff = 0.0)
        @test eltype(H[H.root]) <: Complex
        @test max_energy_difference(psi, coupling_model(complex_fermions(N), s), H) < 1e-12
    end

    @testset "Root, BTTN and BTTNO" begin
        g, sn, N = lftno_graphs()[1][2:4]
        s = siteinds("S=1/2", N; conserve_qns = true)
        @test LFTNO(opstrings(long_range(N)), s, g, sn).root == (2, 1)

        s = siteinds("S=1/2", 8; conserve_qns = true)
        psi = random_bttn(s; linkdims = 4, qn = QN("Sz", 0))
        os = opstrings(long_range(8))
        Hb = BTTNO(os, psi)
        Hl = LFTNO(os, psi)
        @test Hb isa AbstractLFTNO && Hl isa LFTNO
        @test Hb.root == (numlayers(Hb), 1)
        @test abs(inner(psi, Hb, psi) - inner(psi, Hl, psi)) < 1e-12
        @test StateEnvs(psi, Hl).PH isa ProjLFTNO
    end

    @testset "Ground state" begin
        Random.seed!(1234)
        g, sn, N = lftno_graphs()[3][2:4]
        terms = long_range(N)
        e_ed, _ = ed_lowest(terms, siteinds("S=1/2", N); sector = [("Sz", 0.5)])
        s = siteinds("S=1/2", N; conserve_qns = true)
        psi0 = random_lftn(s, g, sn; linkdims = 4, qn = QN("Sz", 1))
        en, psi = ground_state(psi0, LFTNO(opstrings(terms), s, g, sn))
        @test abs(en - e_ed[1]) < ETOL
        @test psi isa LFTN
    end

    @testset "Errors" begin
        g, sn, N = lftno_graphs()[1][2:4]
        s = siteinds("S=1/2", N; conserve_qns = true)
        os = opstrings(long_range(N))
        @test_throws ErrorException LFTNO(os, s, g, Dict(jj => (1, 1) for jj = 1 : N - 1))
        @test_throws ErrorException LFTNO(os, s, g, Dict(jj => (5, 5) for jj = 1 : N))
        loop = graph_from_edges([((1, 1), (1, 2)), ((1, 2), (1, 3)), ((1, 3), (1, 1))])
        @test_throws ErrorException LFTNO(os, s, loop, Dict(jj => (1, 1) for jj = 1 : N))
        apart = graph_from_edges([((1, 1), (1, 2)), ((1, 3), (1, 4))])
        @test_throws ErrorException LFTNO(os, s, apart, Dict(jj => (1, 1) for jj = 1 : N))
        bad = OpStrings()
        bad += 1.0, "S+" => 1
        @test_throws ErrorException LFTNO(bad, s, g, sn)
        psi = random_bttn(s; linkdims = 4, qn = QN("Sz", 0))
        @test_throws ErrorException StateEnvs(psi, LFTNO(os, s, g, sn))
        # A leaf without sites
        leafy = graph_from_edges([((1, k), (2, 1)) for k = 1 : 5])
        @test_throws ErrorException LFTNO(os, s, leafy, sn)
        @test_throws ErrorException random_lftn(s, leafy, sn; linkdims = 4, qn = QN("Sz", 0))
        # A dense operator on a QN network
        psi = random_lftn(s, g, sn; linkdims = 4, qn = QN("Sz", 0))
        Hd = LFTNO(os, removeqns.(s), g, sn)
        @test_throws ErrorException StateEnvs(psi, Hd)
        @test_throws ErrorException inner(psi, Hd, psi)
        @test_throws ErrorException apply(Hd, psi)
    end

    @testset "QN operator on a dense network" begin
        Random.seed!(1234)
        g, sn, N = lftno_graphs()[3][2:4]
        s = siteinds("S=1/2", N; conserve_qns = true)
        sd = removeqns.(s)
        terms = long_range(N)
        H = LFTNO(opstrings(terms), s, g, sn)
        psi = random_lftn(sd, g, sn; linkdims = 4)
        @test max_energy_difference(psi, coupling_model(terms, sd), H) < 1e-12
        @test abs(inner(psi, H, psi) - inner(psi, LFTNO(opstrings(terms), psi), psi)) < 1e-12
        @test abs(inner(psi, apply(H, psi; cutoff = 0.0)) - inner(psi, H, psi)) < 1e-10
    end
end
