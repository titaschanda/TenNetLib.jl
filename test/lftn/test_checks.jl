include("common.jl")

# Options, errors, warnings and copies
@testset "Checks" begin
    Random.seed!(1234)
    N = 8
    s = siteinds("S=1/2", N; conserve_qns = true)
    H = coupling_model(heisenberg(N), s)
    e_ed, _ = ed_lowest(heisenberg(N), siteinds("S=1/2", N); sector = [("Sz", 0.0)])
    psi0 = random_bttn(s; linkdims = 4, qn = QN("Sz", 0))
    path = default_sweeppath(psi0)
    P(; kw...) = DMRGParams(; kw...)

    @testset "Errors" begin
        @test_throws ErrorException dmrg1(psi0, H, P(maxdim = [8], nsweeps = [1], noise = 1e-3);
                                          outputlevl = 0)
        @test_throws ErrorException dmrg1(psi0, H, P(maxdim = [8], nsweeps = [1], noise = 1e-3);
                                          maxdim = 8, outputlevel = 0)
        @test_throws ErrorException dmrg1(psi0, H, P(maxdim = [8], nsweeps = [1], noise = 1e-3);
                                          sweeppath = path[1:2], outputlevel = 0)
        @test_throws ErrorException dmrg1(psi0, H, P(maxdim = [8], nsweeps = [1], noise = 1e-3);
                                          sweeppath = [(9, 9)], outputlevel = 0)
        @test_throws ErrorException random_bttn(s; linkdims = 4, qn = QN("Sz", 20))
        @test_throws ErrorException random_bttn(s; linkdims = 4, qn = QN("Sz", 1))
        @test_throws ErrorException StateEnvs(psi0, coupling_model(heisenberg(N),
                                                                      siteinds("S=1/2", N; conserve_qns = true)))
        @test_throws ErrorException P(maxdim = [8, 16], nsweeps = [1])
        @test_throws ErrorException measure(psi0, [op("Sz", siteinds("S=1/2", 1)[1])])
    end

    @testset "Warnings" begin
        @test_logs (:warn, r"without noise") match_mode=:any dmrg1(psi0, H,
                                                                   P(maxdim = [16], nsweeps = [1]);
                                                                   outputlevel = 0)
    end

    @testset "Options" begin
        # Truncation with noise
        psi32 = random_bttn(s; linkdims = 32, qn = QN("Sz", 0))
        _, psi = dmrg1(psi32, H, P(maxdim = [8], nsweeps = [2], noise = 1e-4); outputlevel = 0)
        @test maxlinkdim(psi) <= 8
        # Early stop
        sysenv = StateEnvs(psi0, H)
        sw = dmrg!(sysenv, P(maxdim = [16], nsweeps = [30], noise = 1e-3, disable_noise_after = 4);
                   outputlevel = 0, energyErrGoal = 1e-10)
        @test sw.sweepcount < 30
        @test abs(sw.energy[end] - e_ed[1]) < ETOL
        # Non-Hermitian solver and integer noise
        en, _ = dmrg1(psi0, H, P(maxdim = [16, 16], nsweeps = [4, 4], noise = [1, 0],
                                 noisedecay = 1000); outputlevel = 0, ishermitian = false)
        @test en isa ComplexF64
        @test abs(en - e_ed[1]) < 1e-6
        # Largest eigenvalue of -H is minus the ground-state energy of H
        Hneg = coupling_model([(-c, o) for (c, o) in heisenberg(N)], s)
        en, _ = ground_state(psi0, Hneg; solver_which_eigenvalue = :LR)
        @test abs(en + e_ed[1]) < ETOL
    end

    @testset "Copies" begin
        sysenv = StateEnvs(psi0, H)
        t0 = copy(psi0[path[1]])
        dmrg!(sysenv, P(maxdim = [16], nsweeps = [2], noise = 1e-3); outputlevel = 0)
        @test norm(psi0[path[1]] - t0) == 0
        p1 = getpsi(sysenv)
        t1 = copy(p1[path[1]])
        dmrg!(sysenv, P(maxdim = [16], nsweeps = [2]); outputlevel = 0)
        @test norm(p1[path[1]] - t1) == 0
    end
end
