# MPS: ground and excited states with DMRG, Global Subspace Expansion, options and errors,
# against exact diagonalization

include("helpers.jl")

@testset "MPS: DMRG" begin
    N = 8
    neel = [isodd(n) ? "Up" : "Dn" for n = 1 : N]
    half = [isodd(n) ? "Occ" : "Emp" for n = 1 : N]
    # Site type, terms, sector of the ground state and a state in it
    models = [("S=1/2", heisenberg(N; J2 = 0.3), [("Sz", 0.0)], neel),
              ("Fermion", complex_fermions(N), [("N", N / 2)], half)]

    @testset "Ground and excited states ($sitetype, qn = $qn)" for
        (sitetype, terms, sector, state) in models, qn in (true, false)

        Random.seed!(1234)
        s = siteinds(sitetype, N; conserve_qns = qn)
        sd = removeqns.(s)
        e, v = exact_lowest(terms, sd; sector = qn ? sector : [], nev = 2)
        psi0 = qn ? random_mps(s, state; linkdims = 4) : random_mps(s; linkdims = 4)
        H = coupling_model(terms, s)
        en, psi = dmrg2(psi0, H, dmrg_params(); outputlevel = 0)
        @test abs(en - e[1]) < ETOL
        @test fidelity(statevector(psi), v[:, 1]) > 1 - 1e-6
        en, _ = dmrg1(psi0, H, dmrg_params(); outputlevel = 0)
        @test abs(en - e[1]) < ETOL
        if qn
            en, _ = dmrg2(psi0, H, [psi], dmrg_params(); weight = 10.0, outputlevel = 0)
            @test abs(en - e[2]) < ETOL
            # The other forms of the Hamiltonian
            k = length(terms) ÷ 2
            for H2 in (MPO(opstrings(terms), s),
                       MPO[MPO(opsum(terms[1 : k]), s), MPO(opsum(terms[k + 1 : end]), s)])
                en, _ = dmrg2(psi0, H2, dmrg_params(); outputlevel = 0)
                @test abs(en - e[1]) < ETOL
                en, _ = dmrg1(psi0, H2, [psi], dmrg_params(); weight = 10, outputlevel = 0)
                @test abs(en - e[2]) < ETOL
            end
        end
    end

    @testset "dmrg!, dmrg and dynamic sweeps" begin
        Random.seed!(1234)
        terms = heisenberg(N; J2 = 0.3)
        s = siteinds("S=1/2", N; conserve_qns = true)
        e, _ = exact_lowest(terms, removeqns.(s); sector = [("Sz", 0.0)], nev = 2)
        psi0 = random_mps(s, neel; linkdims = 4)
        H = MPO(opsum(terms), s)
        for ns in (1, 2)
            sysenv = StateEnvs(psi0, H)
            sw = dmrg!(sysenv, dmrg_params(), ns; outputlevel = 0)
            @test abs(sw.energy[end] - e[1]) < ETOL
            @test sw.sweepcount == sum(dmrg_params().nsweeps)
            @test length(sw.maxtruncerr) == sw.sweepcount
            en, psi = TNL.dmrg(psi0, H, dmrg_params(), ns; outputlevel = 0)
            @test abs(en - e[1]) < ETOL
            sw = dmrg!(StateEnvs(psi0, H, [psi]; weight = 10.0), dmrg_params(), ns; outputlevel = 0)
            @test abs(sw.energy[end] - e[2]) < ETOL
        end
        # Dynamic sweeps with eig_solver: two-site updates until the bonds are large enough
        sysenv = StateEnvs(MPS(s, neel), H)
        sw = SweepData()
        for k = 1 : 8
            dynamic_fullsweep!(sysenv, eig_solver, sw; maxdim = 32, cutoff = 1e-14,
                               outputlevel = 0)
        end
        @test abs(sw.energy[end] - e[1]) < ETOL
        # fullsweep! returns the changes of the energy and of the entropy
        r = fullsweep!(sysenv, eig_solver, 2, sw; maxdim = 32, outputlevel = 0)
        @test keys(r) == (:energy_change, :entropy_change)
        dE, dS = r
        @test abs(dE) < 1e-8 && abs(dS) < 1e-6
    end

    @testset "Global Subspace Expansion" begin
        Random.seed!(1234)
        terms = heisenberg(N; J2 = 0.3)
        s = siteinds("S=1/2", N; conserve_qns = true)
        H = MPO(opsum(terms), s)
        # The state does not change; the bonds grow by at most extension_maxdim
        psi = MPS(s, neel)
        v0 = statevector(psi)
        krylov_extend!(psi, H; extension_applyH_maxdim = 16, extension_maxdim = 2)
        @test 1 < maxlinkdim(psi) <= 3
        @test fidelity(statevector(psi), v0) > 1 - 1e-10
        psi = MPS(s, neel)
        krylov_extend!(psi, H; extension_applyH_maxdim = 16)
        @test maxlinkdim(psi) > 3
        # In a StateEnvs, with every form of the Hamiltonian and with a penalty state
        for Hx in (H, coupling_model(terms, s), MPO[H, MPO(opsum([(0.1, [("Sz", 1)])]), s)])
            sysenv = StateEnvs(MPS(s, neel), Hx, [random_mps(s, neel; linkdims = 2)];
                               weight = 1.0)
            krylov_extend!(sysenv; extension_applyH_maxdim = 16, extension_maxdim = 4,
                           outputlevel = 0)
            @test 1 < maxlinkdim(sysenv.psi) <= 5
            @test fidelity(statevector(sysenv.psi), v0) > 1 - 1e-10
        end
        # Single-site DMRG without noise cannot leave a product state; after GSE it can
        e0 = exact_lowest(terms, removeqns.(s); sector = [("Sz", 0.0)])[1][1]
        stuck = @test_logs (:warn, r"without noise") match_mode=:any dmrg!(
            StateEnvs(MPS(s, neel), H), DMRGParams(; maxdim = [16], nsweeps = [2]), 1;
            outputlevel = 0).energy[end]
        # Two-site updates grow the bonds without noise: no warning
        @test_logs min_level=Base.CoreLogging.Warn dmrg!(
            StateEnvs(MPS(s, neel), H), DMRGParams(; maxdim = [16], nsweeps = [1]), 2;
            outputlevel = 0)
        sysenv = StateEnvs(MPS(s, neel), H)
        for k = 1 : 3
            krylov_extend!(sysenv; extension_applyH_maxdim = 16, extension_maxdim = 4,
                           outputlevel = 0)
            dmrg!(sysenv, DMRGParams(; maxdim = [16], nsweeps = [2]), 1; outputlevel = 0)
        end
        egse = dmrg!(sysenv, DMRGParams(; maxdim = [16], nsweeps = [1]), 1;
                     outputlevel = 0).energy[end]
        @test egse < stuck - 0.5 && egse > e0 - 1e-10
        # extension_cutoff = 0 on a converged state: the state and its canonical form are kept
        _, gs = dmrg2(MPS(s, neel), H, DMRGParams(; maxdim = [16], nsweeps = [6],
                                                  cutoff = 1e-14); outputlevel = 0)
        g0 = copy(gs)
        krylov_extend!(gs, H; extension_cutoff = 0.0, extension_applyH_maxdim = 32)
        @test abs(abs(inner(g0, gs)) - 1) < 1e-10
        @test abs(norm(gs[orthocenter(gs)]) - sqrt(real(inner(gs, gs)))) < 1e-10
        # A degenerate group of weights is not split: a whole multiplet can be added
        _, gs = dmrg2(MPS(s, neel), H, DMRGParams(; maxdim = [4], nsweeps = [6], cutoff = 1e-12);
                      outputlevel = 0)
        d0 = maxlinkdim(gs)
        krylov_extend!(gs, H; extension_applyH_maxdim = 16, extension_maxdim = 1)
        @test d0 < maxlinkdim(gs) <= d0 + 5
    end

    @testset "Options and errors" begin
        Random.seed!(1234)
        s = siteinds("S=1/2", N; conserve_qns = true)
        H = MPO(opsum(heisenberg(N)), s)
        sysenv = StateEnvs(MPS(s, neel), H)
        p = DMRGParams(; maxdim = [8], nsweeps = [1])
        @test_throws ErrorException dmrg!(sysenv, p, 2; outputlevl = 0)
        @test_throws ErrorException dmrg!(sysenv, p, 2; maxdim = 8, outputlevel = 0)
        @test_throws ErrorException dmrg!(sysenv, p, 2; time_step = 0.1, outputlevel = 0)
        @test_throws ErrorException fullsweep!(sysenv, eig_solver, 2, SweepData();
                                               reverse_step = true, outputlevel = 0)
        # exp_solver needs a time step
        @test_throws ErrorException fullsweep!(sysenv, exp_solver, 2, SweepData();
                                               outputlevel = 0)
        @test_throws ErrorException dynamic_fullsweep!(sysenv, exp_solver, SweepData();
                                                       outputlevel = 0)
        # Options that would have no effect
        @test_throws ErrorException dmrg!(sysenv, p, 2; extension_maxdim = 8, outputlevel = 0)
        @test_throws ErrorException dmrg!(sysenv, p, 2; extendat = 2, outputlevel = 0)
        @test_throws "`fullsweep!()`: `extendat` is an option of the dynamic sweeps only" (
            fullsweep!(sysenv, eig_solver, 2, SweepData(); extendat = 2, outputlevel = 0))
        @test_throws "`fullsweep!()`: `extension_maxdim` is an option of `krylov_extend!`" (
            fullsweep!(sysenv, eig_solver, 2, SweepData(); extension_maxdim = 2,
                       outputlevel = 0))
        @test_throws "`fullsweep!()`: `weight` needs penalty states" (
            fullsweep!(sysenv, eig_solver, 2, SweepData(); weight = 2.0, outputlevel = 0))
        # A user-defined solver may have an option of its own called `weight`
        mysolver(env, phi, t; weight = 1.0, kwargs...) = eig_solver(env, phi, t; kwargs...)
        sw = SweepData()
        fullsweep!(sysenv, mysolver, 2, sw; weight = 0.3, maxdim = 8, outputlevel = 0)
        @test sw.sweepcount == 1
        @test_throws "`dmrg2()`: `weight` needs penalty states" dmrg2(MPS(s, neel), H, p;
                                                                       weight = 10.0,
                                                                       outputlevel = 0)
        @test_throws "`dmrg1()`: `weight` needs penalty states" dmrg1(MPS(s, neel), H, p;
                                                                       weight = 10,
                                                                       outputlevel = 0)
        # Penalty states without `weight`, or with a weight that is not positive
        @test_throws "`dmrg2()`: Penalty states need `weight`" dmrg2(MPS(s, neel), H,
                                                                      [MPS(s, neel)], p;
                                                                      outputlevel = 0)
        @test_throws "`dmrg1()`: `weight` must be > 0" dmrg1(MPS(s, neel), H, [MPS(s, neel)], p;
                                                             weight = -1, outputlevel = 0)
        msg = "`update_position!()`: `noise` must be zero with `reverse_step = true`"
        @test_throws msg fullsweep!(sysenv, exp_solver, 2, SweepData(); time_step = -0.1im,
                                    noise = 1e-3, outputlevel = 0)
        @test_throws ErrorException DMRGParams(; maxdim = [8, 16], nsweeps = [1])
        @test_throws "`StateEnvs()`: `weight` must be > 0" StateEnvs(MPS(s, neel), H,
                                                                     [MPS(s, neel)]; weight = 0.0)
        @test_throws ErrorException StateEnvs(MPS(s, neel),
                                              coupling_model(heisenberg(N),
                                                             siteinds("S=1/2", N)))
        # One site
        s1 = siteinds("S=1/2", 1)
        one = StateEnvs(MPS(s1, ["Up"]), MPO(opstrings([(1.0, [("Sz", 1)])]), s1))
        @test_throws ErrorException fullsweep!(one, eig_solver, 1, SweepData(); outputlevel = 0)
        @test_throws ErrorException dynamic_fullsweep!(one, eig_solver, SweepData();
                                                       outputlevel = 0)
        # A copy of the StateEnvs, and the state given by the user, do not change
        psi0 = random_mps(s, neel; linkdims = 4)
        t0 = [copy(psi0[n]) for n = 1 : N]
        sysenv = StateEnvs(psi0, H)
        se2 = copy(sysenv)
        dmrg!(sysenv, p, 2; outputlevel = 0)
        @test all(norm(psi0[n] - t0[n]) == 0 for n = 1 : N)
        @test all(norm(se2.psi[n] - t0[n]) == 0 for n = 1 : N)
    end
end
