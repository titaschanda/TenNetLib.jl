# Loop-free networks: single-site TDVP of fermions, with truncated bonds, after Global Subspace
# Expansion, with updateH!, in imaginary time and with other sweep paths

include("helpers.jl")

@testset "Loop-free networks: TDVP" begin
    N = 8
    dt = 0.05
    terms = heisenberg(N; J2 = 0.3)
    os = opstrings(terms)
    sq = siteinds("S=1/2", N; conserve_qns = true)
    sd = removeqns.(sq)
    Hd = exact_matrix(terms, sd)
    Hq = CouplingModel(os, sq)
    fg, fs = fork_graph([3, 3, 2])

    @testset "Complex fermions" begin
        Random.seed!(1234)
        s = siteinds("Fermion", N; conserve_qns = true)
        H = coupling_model(complex_fermions(N), s)
        psi = random_lftn(s, fg, fs; linkdims = 16, qn = QN(("Nf", 4, -1)))
        v0 = statevector(psi)
        engine = TDVPEngine(psi, H)
        # Every field of the environment has a concrete type, also for complex terms
        @test concrete_fields(engine.sysenv.PH; inner = (:tensors,))
        for k = 1 : 4
            tdvpsweep!(engine, -im * dt; outputlevel = 0)
        end
        Hf = exact_matrix(complex_fermions(N), removeqns.(s))
        @test norm(statevector(getpsi(engine)) - exp(-im * 4dt * Hf) * v0) < 1e-8
    end

    @testset "Truncated bonds: the energy and the norm are conserved" begin
        Random.seed!(1234)
        psi = normalize!(random_bttn(sq; linkdims = 3, qn = QN("Sz", 0)))
        v0 = statevector(psi)
        engine = TDVPEngine(psi, Hq)
        for k = 1 : 6
            tdvpsweep!(engine, -im * 0.1; outputlevel = 0)
        end
        @test maximum(abs.(sweepdata(engine).energy .- real(dot(v0, Hd * v0)))) < 1e-8
        @test abs(norm(statevector(getpsi(engine))) - 1) < 1e-10
        # The bond dimensions do not change
        @test linkdims_of(getpsi(engine)) == linkdims_of(psi)
    end

    @testset "Second order in the time step, with truncated bonds" begin
        # The error with respect to a run with a much smaller step falls by 4 when the step is
        # halved; the bonds are truncated, so the evolution is not exact
        Random.seed!(1234)
        psi0 = normalize!(random_bttn(sq; linkdims = 3, qn = QN("Sz", 0)))
        function evolve(d)
            engine = TDVPEngine(psi0, Hq)
            for k = 1 : round(Int, 0.4 / d)
                tdvpsweep!(engine, -im * d; outputlevel = 0)
            end
            return statevector(getpsi(engine))
        end
        ref = evolve(0.4 / 64)
        e1 = norm(evolve(0.1) - ref)
        e2 = norm(evolve(0.05) - ref)
        @test 3.5 < e1 / e2 < 4.6
        @test norm(ref - exp(-0.4im * Hd) * statevector(psi0)) > 0.01
    end

    @testset "Global Subspace Expansion, then evolution" begin
        Random.seed!(1234)
        engine = TDVPEngine(random_bttn(sq; linkdims = 2, qn = QN("Sz", 0)), Hq)
        v0 = statevector(getpsi(engine))
        krylov_extend!(engine; extension_applyH_maxdim = 16, extension_maxdim = 4, outputlevel = 0)
        p1 = getpsi(engine)
        @test fidelity(statevector(p1), v0) > 1 - 1e-10
        @test 2 < maxlinkdim(p1) <= 6
        e0 = real(dot(v0, Hd * v0)) / norm(v0)^2
        for k = 1 : 3
            tdvpsweep!(engine, -im * 0.1; outputlevel = 0)
        end
        @test maximum(abs.(sweepdata(engine).energy .- e0)) < 1e-8
        # The sweeps keep the added states
        @test linkdims_of(getpsi(engine)) == linkdims_of(p1)
    end

    @testset "Time-dependent Hamiltonian with updateH!" begin
        Random.seed!(1234)
        psi = normalize!(random_bttn(sq; linkdims = 16, qn = QN("Sz", 0)))
        H2 = CouplingModel(opstrings([(2c, o) for (c, o) in terms]), sq)
        engine = TDVPEngine(psi, Hq)
        for k = 1 : 2
            tdvpsweep!(engine, -im * dt; outputlevel = 0)
        end
        updateH!(engine, H2)
        for k = 1 : 2
            tdvpsweep!(engine, -im * dt; outputlevel = 0)
        end
        ve = exp(-2im * dt * 2Hd) * exp(-2im * dt * Hd) * statevector(psi)
        @test norm(statevector(getpsi(engine)) - ve) < 1e-8
        @test abstime(engine) ≈ 4dt
    end

    @testset "Imaginary time" begin
        Random.seed!(1234)
        e, _ = exact_lowest(terms, sd; sector = [("Sz", 0.0)])
        engine = TDVPEngine(random_bttn(sq; linkdims = 16, qn = QN("Sz", 0)), Hq)
        for k = 1 : 40
            tdvpsweep!(engine, -1.0; outputlevel = 0)
        end
        @test abs(getenergy(engine) - e[1]) < 1e-8
    end

    @testset "Sweep paths and errors" begin
        Random.seed!(1234)
        psi = normalize!(random_bttn(sq; linkdims = 16, qn = QN("Sz", 0)))
        v0 = statevector(psi)
        # Another path, in which every node after the first is a neighbor of an earlier one
        root = (1, 1)
        path = LFTNNode[root]
        while length(path) < length(psi.graph.nodes)
            for node in path, x in sort(collect(psi.graph[node]))
                x in path || push!(path, x)
            end
        end
        engine = TDVPEngine(psi, Hq)
        for k = 1 : 2
            tdvpsweep!(engine, -im * dt; sweeppath = path, outputlevel = 0)
        end
        @test norm(statevector(getpsi(engine)) - exp(-im * 2dt * Hd) * v0) < 1e-8
        # Errors
        @test_throws ErrorException tdvpsweep!(engine, -im * dt; nsite = 2)
        @test_throws ErrorException tdvpsweep!(engine, -im * dt; nsite = "dynamic")
        @test_throws ErrorException tdvpsweep!(engine, -im * dt; solver = eig_solver)
        @test_throws ErrorException tdvpsweep!(engine, -im * dt; reverse_step = false,
                                               outputlevel = 0)
        @test_throws ErrorException tdvpsweep!(engine, -im * dt; time_step = 0.1, outputlevel = 0)
        @test_throws ErrorException tdvpsweep!(engine, -im * dt; sweeppath = [path; root],
                                               outputlevel = 0)
        leaves = sort(filter(n -> n[1] == 1, collect(psi.graph.nodes)))
        @test_throws ErrorException tdvpsweep!(engine, -im * dt;
                                               sweeppath = [leaves; setdiff(path, leaves)],
                                               outputlevel = 0)
        @test_throws ErrorException getentropy(engine)
        @test_throws "`tdvpsweep!()`: `noise` cannot be used in time evolution" tdvpsweep!(
            engine, -im * dt; noise = 1e-3, outputlevel = 0)
        @test_throws "`fullsweep!()`: `noise` cannot be used with `time_step`" fullsweep!(
            engine.sysenv, exp_solver, engine.swdata; time_step = -0.5im * dt, noise = 1e-3,
            outputlevel = 0)
        # A sweep that stops with an error is not counted
        @test sweepcount(engine) == 2
    end
end
