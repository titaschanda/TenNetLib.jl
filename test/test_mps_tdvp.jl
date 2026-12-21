# MPS: TDVP against exact time evolution, with every form of the Hamiltonian

include("helpers.jl")

@testset "MPS: TDVP" begin
    N = 8
    dt = 0.05
    numsteps = 6
    neel = [isodd(n) ? "Up" : "Dn" for n = 1 : N]
    terms = heisenberg_field(N)

    @testset "Real time ($nsite, qn = $qn, $form)" for
        (nsite, qn, form) in ((2, true, "MPO"), (2, false, "CouplingModel"),
                              (2, true, "Vector{MPO}"), ("dynamic", true, "CouplingModel"),
                              ("dynamic", false, "MPO"))

        Random.seed!(1234)
        s = siteinds("S=1/2", N; conserve_qns = qn)
        sd = removeqns.(s)
        psi0 = MPS(s, neel)
        v0 = statevector(psi0)
        exact = exp(-im * dt * numsteps * exact_matrix(terms, sd)) * v0
        k = length(terms) ÷ 2
        H = form == "MPO" ? MPO(opsum(terms), s) :
            form == "CouplingModel" ? coupling_model(terms, s) :
            MPO[MPO(opsum(terms[1 : k]), s), MPO(opsum(terms[k + 1 : end]), s)]
        engine = TDVPEngine(psi0, H)
        for ii = 1 : numsteps
            tdvpsweep!(engine, -im * dt; nsite = nsite, maxdim = 64, cutoff = 1e-12,
                       extendat = nsite == "dynamic" ? 3 : nothing, outputlevel = 0)
        end
        psi = getpsi(engine)
        # The error of the second-order integrator, about 1e-4 at this step
        @test norm(statevector(psi) - exact) < 5e-4
        @test abs(abstime(engine) - numsteps * dt) < 1e-12
        @test sweepcount(engine) == numsteps
        @test length(sweepdata(engine).energy) == numsteps
        # The energy is conserved
        e0 = real(expectation(v0, terms, sd))
        @test maximum(abs.(sweepdata(engine).energy .- e0)) < 1e-6
        @test abs(getenergy(engine) - e0) < 1e-6
        @test 0 <= sweeperror(engine) <= totalerror(engine) < 1e-6
        @test maxchi(engine) == maxlinkdim(psi) <= 64
        # The entropy recorded at the middle bond during the last sweep
        @test abs(getentropy(engine) - entanglement_entropy(psi, N ÷ 2)) < 1e-6
    end

    @testset "Second order in the time step, with truncated bonds" begin
        # Below the full bond dimensions, the evolution stays on the manifold of the state and
        # differs from the exact one. The integrator converges to it as dt^2: the error with
        # respect to a run with a much smaller step falls by 4 when the step is halved.
        Random.seed!(1234)
        s = siteinds("S=1/2", N; conserve_qns = true)
        psi0 = random_mps(s, neel; linkdims = 4)
        H = MPO(opsum(terms), s)
        function evolve(d)
            engine = TDVPEngine(psi0, H)
            for ii = 1 : round(Int, 0.4 / d)
                tdvpsweep!(engine, -im * d; nsite = 1, cutoff = 0.0, outputlevel = 0)
            end
            return statevector(getpsi(engine))
        end
        ref = evolve(0.4 / 64)
        e1 = norm(evolve(0.1) - ref)
        e2 = norm(evolve(0.05) - ref)
        @test 3.5 < e1 / e2 < 4.6
        # The manifold is far from the exact evolution
        @test norm(ref - exp(-0.4im * exact_matrix(terms, removeqns.(s))) * statevector(psi0)) > 0.01
    end

    @testset "One-site TDVP with full bond dimensions is exact (qn = $qn, $form)" for
        (qn, form) in ((true, "MPO"), (true, "CouplingModel"), (false, "CouplingModel"))

        Random.seed!(1234)
        s = siteinds("S=1/2", N; conserve_qns = qn)
        sd = removeqns.(s)
        psi0 = full_mps(s)
        v0 = statevector(psi0)
        exact = exp(-im * dt * numsteps * exact_matrix(terms, sd)) * v0
        H = form == "MPO" ? MPO(opsum(terms), s) : coupling_model(terms, s)
        engine = TDVPEngine(psi0, H)
        for ii = 1 : numsteps
            tdvpsweep!(engine, -im * dt; nsite = 1, cutoff = 0.0, outputlevel = 0)
        end
        @test norm(statevector(getpsi(engine)) - exact) < 1e-8
    end

end
