# Loop-free networks: dmrg!, its sweep data and its options, against exact diagonalization

include("helpers.jl")

@testset "Loop-free networks: dmrg! and its options" begin

    @testset "Noisy sweep with unbounded maxdim" begin
        Random.seed!(1234)
        s = siteinds("S=1/2", 4)
        sysenv = StateEnvs(random_bttn(s; linkdims = 2), coupling_model(heisenberg(4), s))
        dims = Int[]
        function record_dim(env, phi, t; maxdim, kwargs...)
            push!(dims, maxdim)
            return 0.0, phi
        end
        fullsweep!(sysenv, record_dim, SweepData(); noise = 1e-3, expand_dim = 2,
                   outputlevel = 0)
        @test !isempty(dims) && all(==(typemax(Int)), dims)
        empty!(dims)
        fullsweep!(sysenv, record_dim, SweepData(); maxdim = typemax(Int) - 1,
                   noise = 1e-3, expand_dim = 2, outputlevel = 0)
        @test extrema(dims) == (typemax(Int) - 1, typemax(Int))
    end

    @testset "dmrg! and its sweep data" begin
        Random.seed!(1234)
        N = 8
        terms = heisenberg(N)
        s = siteinds("S=1/2", N; conserve_qns = true)
        e, _ = exact_lowest(terms, removeqns.(s); sector = [("Sz", 0.0)])
        sysenv = StateEnvs(random_bttn(s; linkdims = 4, qn = QN("Sz", 0)), coupling_model(terms, s))
        sw = dmrg!(sysenv, dmrg_params(); outputlevel = 0)
        @test abs(sw.energy[end] - e[1]) < ETOL
        @test sw.sweepcount == sum(dmrg_params().nsweeps)
        @test length(sw.maxchi) == length(sw.energy) == length(sw.maxtruncerr) == sw.sweepcount
        @test sw.maxchi[end] == maxlinkdim(sysenv.psi)
        # Early stop at the energy goal
        sysenv = StateEnvs(random_bttn(s; linkdims = 4, qn = QN("Sz", 0)), coupling_model(terms, s))
        sw = dmrg!(sysenv, DMRGParams(; maxdim = [16], nsweeps = [30], noise = 1e-3,
                                      disable_noise_after = 4);
                   outputlevel = 0, energy_err_goal = 1e-10)
        @test sw.sweepcount < 30 && abs(sw.energy[end] - e[1]) < ETOL
        # A non-Hermitian solver gives a complex energy
        en, _ = dmrg1(random_bttn(s; linkdims = 4, qn = QN("Sz", 0)), coupling_model(terms, s),
                      DMRGParams(; maxdim = [16, 16], nsweeps = [4, 4], noise = [1, 0],
                                 noisedecay = 1000); outputlevel = 0, ishermitian = false)
        @test en isa ComplexF64 && abs(en - e[1]) < 1e-6
        # The largest eigenvalue of -H is minus the ground-state energy of H
        en, _ = ground_state(random_bttn(s; linkdims = 4, qn = QN("Sz", 0)),
                             coupling_model([(-c, o) for (c, o) in terms], s);
                             solver_which_eigenvalue = :LR)
        @test abs(en + e[1]) < ETOL
        # Truncation by the noisy sweeps of a network of larger bond dimension
        _, psi = dmrg1(random_bttn(s; linkdims = 32, qn = QN("Sz", 0)), coupling_model(terms, s),
                       DMRGParams(; maxdim = [8], nsweeps = [2], noise = 1e-4); outputlevel = 0)
        @test maxlinkdim(psi) <= 8
        # A network without QNs needs a CouplingModel without QNs
        @test_throws "Only one of the network and the `CouplingModel` has QNs" ground_state(
            random_bttn(removeqns.(s); linkdims = 4), coupling_model(terms, s))
    end
end
