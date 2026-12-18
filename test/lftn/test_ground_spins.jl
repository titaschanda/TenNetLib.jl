include("ground_common.jl")

@testset "Ground states: spins" begin
    @testset "Heisenberg S=1/2, N=8" begin
        check_ground("S=1/2", 8, heisenberg(8), QN("Sz", 0), [("Sz", 0.0)])
    end
    @testset "Heisenberg S=1/2, odd N=7, 2Sz=3 (QN only)" begin
        Random.seed!(1234)
        s = siteinds("S=1/2", 7; conserve_qns = true)
        e_ed, _ = ed_lowest(heisenberg(7), siteinds("S=1/2", 7); sector = [("Sz", 1.5)])
        en, _ = ground_state(random_bttn(s; linkdims = 4, qn = QN("Sz", 3)), coupling_model(heisenberg(7), s))
        @test abs(en - e_ed[1]) < ETOL
    end
    @testset "Heisenberg S=1, N=6" begin
        check_ground("S=1", 6, heisenberg(6), QN("Sz", 0), [("Sz", 0.0)])
    end
    @testset "J1-J2 plus all-to-all 1/r^2 SzSz, N=10" begin
        N = 10
        terms = vcat(heisenberg(N; J2 = 0.5),
                     [(1.0 / (jj - ii)^2, [("Sz", ii), ("Sz", jj)]) for ii = 1 : N for jj = ii+3 : N])
        check_ground("S=1/2", N, terms, QN("Sz", 0), [("Sz", 0.0)])
    end
    @testset "Transverse-field Ising, N=9 (dense)" begin
        Random.seed!(1234)
        N = 9
        terms = vcat([(-4.0, [("Sz", jj), ("Sz", jj+1)]) for jj = 1 : N-1],
                     [(-1.8, [("Sx", jj)]) for jj = 1 : N])
        s = siteinds("S=1/2", N)
        e_ed, _ = ed_lowest(terms, s)
        en, _ = ground_state(random_bttn(s; linkdims = 4), coupling_model(terms, s))
        @test abs(en - e_ed[1]) < ETOL
    end
end
