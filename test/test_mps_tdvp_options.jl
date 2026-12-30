# MPS: TDVP after Global Subspace Expansion, extendat, updateH!, penalty states, imaginary
# time and errors, against exact time evolution

include("helpers.jl")

@testset "MPS: TDVP, options" begin
    N = 8
    dt = 0.05
    numsteps = 6
    neel = [isodd(n) ? "Up" : "Dn" for n = 1 : N]
    terms = heisenberg_field(N)

    @testset "One-site TDVP after Global Subspace Expansion" begin
        Random.seed!(1234)
        s = siteinds("S=1/2", N; conserve_qns = true)
        sd = removeqns.(s)
        v0 = statevector(MPS(s, neel))
        e0 = real(expectation(v0, terms, sd))
        engine = TDVPEngine(MPS(s, neel), coupling_model(terms, s))
        krylov_extend!(engine; extension_krylovdim = 4, extension_maxdim = 8, outputlevel = 0)
        @test maxlinkdim(getpsi(engine)) > 1
        @test fidelity(statevector(getpsi(engine)), v0) > 1 - 1e-10
        for ii = 1 : 4
            ii == 3 && krylov_extend!(engine; extension_applyH_maxdim = typemax(Int),
                                      extension_maxdim = 8, outputlevel = 0)
            tdvpsweep!(engine, -im * dt; nsite = 1, maxdim = 64, cutoff = 0.0, outputlevel = 0)
        end
        # The energy and the norm are conserved
        @test maximum(abs.(sweepdata(engine).energy .- e0)) < 1e-8
        @test abs(norm(getpsi(engine)) - 1) < 1e-10
    end

    @testset "extendat" begin
        s = siteinds("S=1/2", N; conserve_qns = true)
        H = MPO(opsum(terms), s)
        engine = TDVPEngine(MPS(s, neel), H)
        @test_throws ErrorException tdvpsweep!(engine, -im * dt; extendat = 0, outputlevel = 0)
        @test_throws ErrorException tdvpsweep!(engine, -im * dt; extendat = -2, outputlevel = 0)
        @test_throws ErrorException tdvpsweep!(engine, -im * dt; nsite = 2, extendat = 3,
                                               outputlevel = 0)
        # -1: no expansion, not even at the first sweep; the default: at the first sweep
        out = printed(() -> tdvpsweep!(engine, -im * dt; extendat = -1, maxdim = 16,
                                       cutoff = 1e-12))
        @test !occursin("Global Subspace Expansion", out)
        @test sweepcount(engine) == 1
        out = printed(() -> tdvpsweep!(TDVPEngine(MPS(s, neel), H), -im * dt; maxdim = 16,
                                       cutoff = 1e-12))
        @test occursin("Global Subspace Expansion", out)
    end

    @testset "Time-dependent Hamiltonian with updateH!" begin
        Random.seed!(1234)
        s = siteinds("S=1/2", N; conserve_qns = true)
        sd = removeqns.(s)
        v = statevector(MPS(s, neel))
        engine = TDVPEngine(MPS(s, neel), coupling_model(heisenberg_field(N; h = 0.0), s))
        for ii = 1 : numsteps
            h = 0.2 * ii
            updateH!(engine, coupling_model(heisenberg_field(N; h = h), s))
            tdvpsweep!(engine, -im * dt; nsite = 2, maxdim = 64, cutoff = 1e-12, outputlevel = 0)
            v = exp(-im * dt * exact_matrix(heisenberg_field(N; h = h), sd)) * v
        end
        @test norm(statevector(getpsi(engine)) - v) < 3e-4
    end

    @testset "Penalty states" begin
        # With full bond dimensions, one-site TDVP of H + w |M><M| is exact
        Random.seed!(1234)
        s = siteinds("S=1/2", N; conserve_qns = true)
        sd = removeqns.(s)
        psi0 = full_mps(s)
        M = random_mps(s, neel; linkdims = 2)
        vm = statevector(M)
        Hx = exact_matrix(terms, sd) + 2.0 * vm * vm'
        engine = TDVPEngine(psi0, MPO(opsum(terms), s), [M]; weight = 2)
        for ii = 1 : numsteps
            tdvpsweep!(engine, -im * dt; nsite = 1, cutoff = 0.0, outputlevel = 0)
        end
        @test norm(statevector(getpsi(engine)) -
                   exp(-im * dt * numsteps * Hx) * statevector(psi0)) < 1e-8
    end

    @testset "Imaginary time" begin
        Random.seed!(1234)
        s = siteinds("S=1/2", N; conserve_qns = true)
        sd = removeqns.(s)
        e, _ = exact_lowest(terms, sd; sector = [("Sz", 0.0)])
        H = MPO(opsum(terms), s)
        engine = TDVPEngine(MPS(s, neel), H)
        for ii = 1 : 30
            tdvpsweep!(engine, -0.5; nsite = 2, maxdim = 64, cutoff = 1e-12, outputlevel = 0)
        end
        @test abs(getenergy(engine) - e[1]) < 1e-5
        # Without normalization, the energy is that of the normalized state
        engine = TDVPEngine(MPS(s, neel), H)
        for ii = 1 : 3
            tdvpsweep!(engine, -0.1; nsite = 2, maxdim = 64, cutoff = 1e-12, normalize = false,
                       outputlevel = 0)
        end
        psi = getpsi(engine)
        @test abs(norm(psi) - 1) > 1e-3
        @test abs(getenergy(engine) - real(inner(psi', H, psi)) / norm(psi)^2) < 1e-8
    end

    @testset "Errors" begin
        s = siteinds("S=1/2", N; conserve_qns = true)
        engine = TDVPEngine(MPS(s, neel), MPO(opsum(terms), s))
        @test_throws ErrorException tdvpsweep!(engine, -im * dt; solver = eig_solver,
                                               outputlevel = 0)
        @test_throws ErrorException tdvpsweep!(engine, -im * dt; nsite = 3, outputlevel = 0)
        @test_throws ErrorException tdvpsweep!(engine, -im * dt; nsite = 2,
                                               reverse_step = false, outputlevel = 0)
        @test_throws ErrorException tdvpsweep!(engine, -im * dt; nsite = 2, time_step = 0.1,
                                               outputlevel = 0)
        @test_throws ErrorException tdvpsweep!(engine, -im * dt; nsite = 2,
                                               dynamic_threshold = 1e-6, outputlevel = 0)
        @test_throws ErrorException tdvpsweep!(engine, -im * dt; nsite = 1,
                                               extension_maxdim = 4, outputlevel = 0)
        @test_throws "`tdvpsweep!()`: `eigthreshold` has no effect with a time step" (
            tdvpsweep!(engine, -im * dt; eigthreshold = 1e-8, outputlevel = 0))
        msg = "`tdvpsweep!()`: `noise` cannot be used in time evolution"
        @test_throws msg tdvpsweep!(engine, -im * dt; nsite = 2, noise = 1e-4, outputlevel = 0)
        @test_throws msg tdvpsweep!(engine, -im * dt; noise = -1e-4, outputlevel = 0)
        # The sweeps refuse it too, as they evolve backward with a time step
        msg = "`noise` must be zero with `reverse_step = true`"
        @test_throws "`update_position!()`: $msg" update_position!(
            engine.sysenv, exp_solver, 1, 2, "left"; time_step = -0.5im * dt, noise = 1e-4)
        @test_throws "`dynamic_fullsweep!()`: $msg" dynamic_fullsweep!(
            engine.sysenv, exp_solver, engine.swdata; time_step = -0.5im * dt, noise = -1e-4,
            outputlevel = 0)
        # A sweep that stops with an error is not counted
        @test sweepcount(engine) == 0
    end

    @testset "Copies that the sweeps leave unchanged" begin
        # The state given to the engine and a copy taken with `getpsi` do not change when the
        # sweeps go on (the copies share the tensors of the state)
        Random.seed!(1234)
        s = siteinds("S=1/2", N; conserve_qns = true)
        saved(p) = [copy(p[n]) for n = 1 : length(p)]
        unchanged(p, t) = all(norm(p[n] - t[n]) == 0 for n = 1 : length(p))
        for (nsite, tau) in (("dynamic", -im * dt), ("dynamic", -0.2), (1, -im * dt),
                             (2, -im * dt))
            psi0 = random_mps(s, neel; linkdims = 4)
            t0 = saved(psi0)
            engine = TDVPEngine(psi0, coupling_model(terms, s))
            ext = nsite == "dynamic" ? 2 : nothing
            tdvpsweep!(engine, tau; nsite, maxdim = 6, cutoff = 1e-12, extendat = ext,
                       outputlevel = 0)
            psi = getpsi(engine)
            t1 = saved(psi)
            for k = 1 : 3
                tdvpsweep!(engine, tau; nsite, maxdim = 6, cutoff = 1e-12, extendat = ext,
                           outputlevel = 0)
            end
            @test unchanged(psi0, t0)
            @test unchanged(psi, t1)
        end
    end
end
