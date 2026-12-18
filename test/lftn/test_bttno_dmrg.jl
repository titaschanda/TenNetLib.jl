include("common.jl")

@testset "BTTNO: DMRG" begin
    @testset "Ground and excited states against exact diagonalization" begin
        Random.seed!(1234)
        N = 8
        terms = long_range(N)
        sd = siteinds("S=1/2", N)
        e_ed, _ = ed_lowest(terms, sd; sector = [("Sz", 0.0)], nev = 2)
        s = siteinds("S=1/2", N; conserve_qns = true)
        H = BTTNO(opstrings(terms), s)
        en, psi = ground_state(random_bttn(s; linkdims = 4, qn = QN("Sz", 0)), H)
        @test abs(en - e_ed[1]) < ETOL
        en1, _ = dmrg1(random_bttn(s; linkdims = 4, qn = QN("Sz", 0)), H, [psi], test_params();
                       weight = 10.0, outputlevel = 0)
        @test abs(en1 - e_ed[2]) < 1e-7
    end

    @testset "Complex fermions" begin
        Random.seed!(1234)
        N = 8
        terms = complex_fermions(N)
        sd = siteinds("Fermion", N)
        e_ed, _ = ed_lowest(terms, sd; sector = [("N", 4.0)])
        s = siteinds("Fermion", N; conserve_qns = true)
        H = BTTNO(opstrings(terms), s)
        en, _ = ground_state(random_bttn(s; linkdims = 4, qn = QN(("Nf", 4, -1))), H)
        @test abs(en - e_ed[1]) < ETOL
    end
end
