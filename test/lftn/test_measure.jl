include("common.jl")

# Expectation values against the exact ground state
@testset "Measurements" begin
    @testset "Fermions: strings, operator order, two operators on one site" begin
        Random.seed!(1234)
        N = 8
        terms = complex_fermions(N)
        sd = siteinds("Fermion", N)
        _, v = ed_lowest(terms, sd; sector = [("N", 4.0)])
        v = v[:, 1]
        ex(ops) = ed_expect(v, [(1.0, ops)], sd)

        s = siteinds("Fermion", N; conserve_qns = true)
        _, psi = ground_state(random_bttn(s; linkdims = 4, qn = QN(("Nf", 4, -1))), coupling_model(terms, s))

        @test maximum(abs.(measure(psi, "N") - [ex([("N", jj)]) for jj = 1 : N])) < 1e-6
        @test maximum(abs(measure(psi, ["Cdag" => ii, "C" => jj]) - ex([("Cdag", ii), ("C", jj)]))
                      for ii = 1 : N for jj = 1 : N if ii != jj) < 1e-6
        @test abs(measure(psi, ["C" => 2, "Cdag" => 5]) - ex([("C", 2), ("Cdag", 5)])) < 1e-6
        @test abs(measure(psi, ["Cdag" => 1, "Cdag" => 3, "C" => 6, "C" => 8]) -
                  ex([("Cdag", 1), ("Cdag", 3), ("C", 6), ("C", 8)])) < 1e-6
        @test abs(measure(psi, ["Cdag" => 3, "N" => 3, "C" => 6]) -
                  ex([("Cdag", 3), ("N", 3), ("C", 6)])) < 1e-6
        @test abs(measure(Float64, psi, "N", 3) - real(ex([("N", 3)]))) < 1e-6
    end
    @testset "Spins: QN and dense, names and ITensors" begin
        N = 8
        terms = heisenberg(N)
        sd = siteinds("S=1/2", N)
        _, v = ed_lowest(terms, sd; sector = [("Sz", 0.0)])
        v = v[:, 1]
        ex(ops) = ed_expect(v, [(1.0, ops)], sd)
        for useqn in (true, false)
            Random.seed!(1234)
            s = siteinds("S=1/2", N; conserve_qns = useqn)
            _, psi = ground_state(random_bttn(s; linkdims = 4, qn = QN("Sz", 0)), coupling_model(terms, s))
            @test abs(measure(psi, ["Sz" => 1, "Sz" => N]) - ex([("Sz", 1), ("Sz", N)])) < 1e-6
            @test abs(measure(psi, ["S+" => 2, "S-" => 7]) - ex([("S+", 2), ("S-", 7)])) < 1e-6
            s1 = removeqns(s[1])
            s6 = removeqns(s[6])
            @test abs(measure(psi, [op("Sx", s1), op("Sx", s6)]) - ex([("Sx", 1), ("Sx", 6)])) < 1e-6
            @test abs(measure(psi, op("Sz", s[3])) - ex([("Sz", 3)])) < 1e-6
            @test length(measure(Float64, psi, "Sz"; sites = 2 : 4)) == 3
        end
    end
end
