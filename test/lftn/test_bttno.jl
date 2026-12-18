include("common.jl")

# Energy at the center, for every center of the sweep path, from both StateEnvs
function max_energy_difference(psi, H1, H2)
    se1 = StateEnvs(psi, H1)
    se2 = StateEnvs(psi, H2)
    energy(se, node) = (phi = se.psi[node];
                        scalar(dag(phi) * product(se, phi)) / norm(phi)^2)
    worst = 0.0
    for node in default_sweeppath(psi)
        move_center!(se1, node)
        move_center!(se2, node)
        worst = max(worst, abs(energy(se1, node) - energy(se2, node)))
    end
    return worst
end

function hubbard(N::Int)
    t = Any[]
    for jj = 1 : N - 1, (cd, c) in (("Cdagup", "Cup"), ("Cdagdn", "Cdn"))
        push!(t, (-1.0, [(cd, jj), (c, jj + 1)]), (-1.0, [(cd, jj + 1), (c, jj)]))
    end
    for jj = 1 : N
        push!(t, (4.0, [("Nupdn", jj)]))
    end
    return t
end

@testset "BTTNO" begin
    @testset "Same energies as CouplingModel at every center" begin
        Random.seed!(1234)
        cases = [("S=1/2", 8, long_range(8), QN("Sz", 0), true),
                 ("S=1/2", 8, long_range(8), QN("Sz", 0), false),
                 ("S=1/2", 7, long_range(7), QN("Sz", 1), true),
                 ("S=1/2", 3, long_range(3), QN("Sz", 1), true),
                 ("Fermion", 8, complex_fermions(8), QN(("Nf", 4, -1)), true),
                 ("Fermion", 8, complex_fermions(8), QN(("Nf", 4, -1)), false),
                 ("Electron", 6, hubbard(6), QN(("Nf", 6, -1), ("Sz", 0)), true)]
        for (sitetype, N, terms, qn, useqn) in cases
            s = siteinds(sitetype, N; conserve_qns = useqn)
            H = BTTNO(opstrings(terms), s; cutoff = 0.0)
            psi = random_bttn(s; linkdims = 4, qn = qn)
            @test max_energy_difference(psi, coupling_model(terms, s), H) < 1e-12
            oc = orthocenter(psi)
            se = StateEnvs(psi, coupling_model(terms, s))
            e = scalar(dag(psi[oc]) * product(se, psi[oc]))
            @test abs(inner(psi, H, psi) - e) < 1e-12
            @test (eltype(H[(numlayers(H), 1)]) <: Complex) == (sitetype == "Fermion")
        end
    end

    @testset "Compression" begin
        Random.seed!(1234)
        N = 32
        s = siteinds("S=1/2", N; conserve_qns = true)
        os = opstrings(long_range(N))
        Hexact = BTTNO(os, s; cutoff = 0.0)
        H = BTTNO(os, s)
        Hsmall = BTTNO(os, s; maxdim = 10)
        @test maxlinkdim(H) < maxlinkdim(Hexact) < 3 * N ÷ 2 + 2
        @test maxlinkdim(Hsmall) <= 12
        psi = random_bttn(s; linkdims = 6, qn = QN("Sz", 0))
        nrm = norm(psi[orthocenter(psi)])^2
        @test abs(inner(psi, H, psi) - inner(psi, Hexact, psi)) / nrm < 1e-8
        @test abs(inner(psi, Hsmall, psi) - inner(psi, Hexact, psi)) / nrm < 1e-2
    end

    @testset "Structure and lookups" begin
        s = siteinds("S=1/2", 8; conserve_qns = true)
        os = opstrings(long_range(8))
        H = BTTNO(os, s)
        psi = random_bttn(s; linkdims = 4, qn = QN("Sz", 0))
        @test numsites(H) == 8 && numlayers(H) == numlayers(psi)
        @test getgraph(H) == getgraph(psi)
        @test all(nodesites(H, x) == nodesites(psi, x) for x in getgraph(psi).nodes)
        @test BTTNO(os, psi)[(1, 1)] isa ITensor
        @test hastags(linkind(H, (1, 1), (2, 1)), "OpLink")
        @test_throws ErrorException linkind(H, (1, 1), (1, 2))
        @test StateEnvs(psi, H).PH isa ProjBTTNO
        @test StateEnvs(psi, H, [psi]; weight = 1.0).PH isa LFTNProjPenalty{ProjBTTNO}
    end

    @testset "Errors" begin
        s = siteinds("S=1/2", 8; conserve_qns = true)
        os = opstrings(long_range(8))
        H = BTTNO(os, s)
        # Another structure: a chain of nodes
        g = graph_from_edges([((1, 1), (1, 2)), ((1, 2), (1, 3)), ((1, 3), (1, 4))])
        chain = random_lftn(s, g, Dict(jj => (1, (jj + 1) ÷ 2) for jj = 1 : 8);
                            linkdims = 4, qn = QN("Sz", 0))
        @test_throws ErrorException StateEnvs(chain, H)
        @test_throws ErrorException inner(chain, H, chain)
        # The environment must be at the orthogonality center
        psi = random_bttn(s; linkdims = 4, qn = QN("Sz", 0))
        se = StateEnvs(psi, H)
        product(se, se.psi[orthocenter(se.psi)])
        other = first(getgraph(se.psi)[orthocenter(se.psi)])
        orthogonalize!(se.psi, other)
        @test_throws ErrorException product(se, se.psi[other])
        # Other sites
        s2 = siteinds("S=1/2", 8; conserve_qns = true)
        @test_throws ErrorException StateEnvs(random_bttn(s2; linkdims = 4, qn = QN("Sz", 0)), H)
        # A term that does not conserve the QNs, and a site out of range
        bad = OpStrings()
        bad += 1.0, "S+" => 1
        @test_throws ErrorException BTTNO(bad, s)
        bad = OpStrings()
        bad += 1.0, "Sz" => 9
        @test_throws ErrorException BTTNO(bad, s)
    end
end
