include(joinpath("lftn", "common.jl"))

function mps_vector(psi::MPS, sd::Vector{<:Index})::Vector
    T = ITensor(1.0)
    for n = 1 : length(psi)
        T *= removeqns(psi[n])
    end
    C = combiner(sd...)
    return Array(T * C, combinedind(C))
end

# |<a|b>| / (|a| |b|)
fidelity(a, b) = abs(dot(a, b)) / (norm(a) * norm(b))

# Heisenberg chain with a field `h` on site 1
function field_terms(N::Int, h::Float64)
    terms = heisenberg(N; J2 = 0.2)
    push!(terms, (h, [("Sz", 1)]))
    return terms
end

@testset "MPS: TDVP" begin
    N = 8
    dt = 0.05
    numsteps = 10
    neel = [isodd(n) ? "Up" : "Dn" for n = 1 : N]
    # The same sites with and without QNs, so that states can be compared with exact ones
    sq = siteinds("S=1/2", N; conserve_qns = true)
    sd = removeqns.(sq)

    @testset "Real time against exact evolution ($nsite, qn = $useqn, $form)" for
        (nsite, useqn, form) in ((2, true, "MPO"), (2, false, "CouplingModel"),
                                 ("dynamic", true, "CouplingModel"))

        Random.seed!(1234)
        terms = field_terms(N, 0.7)
        s = useqn ? sq : sd
        psi0 = MPS(s, neel)
        exact = exp(-im * dt * numsteps * ed_matrix(terms, sd)) * mps_vector(psi0, sd)
        H = form == "MPO" ? MPO(opsum(terms), s) : coupling_model(terms, s)
        begin
            engine = TDVPEngine(psi0, H)
            for ii = 1 : numsteps
                if nsite == "dynamic"
                    tdvpsweep!(engine, -im * dt; nsite = nsite, maxdim = 64,
                               cutoff = 1e-12, extendat = 5)
                else
                    tdvpsweep!(engine, -im * dt; nsite = nsite, maxdim = 64, cutoff = 1e-12)
                end
            end
            @test fidelity(mps_vector(getpsi(engine), sd), exact) > 1 - 1e-6
            @test abs(abstime(engine) - numsteps * dt) < 1e-12
            @test sweepcount(engine) == numsteps
            @test length(sweepdata(engine).energy) == numsteps
            @test abs(getenergy(engine) -
                      real(ed_expect(exact, terms, sd)) / norm(exact)^2) < 1e-6
            @test 0 <= sweeperror(engine) <= totalerror(engine) < 1e-6
            @test maxchi(engine) <= 64
            @test abs(getentropy(engine) - entropy(getpsi(engine), N ÷ 2)) < 1e-6
        end
    end

    @testset "One-site TDVP after a global subspace expansion" begin
        Random.seed!(1234)
        terms = field_terms(N, 0.7)
        s = sq
        psi0 = MPS(s, neel)
        engine = TDVPEngine(psi0, coupling_model(terms, s))
        @test maxlinkdim(getpsi(engine)) == 1
        krylov_extend!(engine; extension_krylovdim = 4, outputlevel = 0)
        @test maxlinkdim(getpsi(engine)) > 1
        # The expansion does not change the state
        @test fidelity(mps_vector(getpsi(engine), sd), mps_vector(psi0, sd)) > 1 - 1e-10
        # Very large `maxdim` in the application of `H`
        krylov_extend!(engine; extension_applyH_maxdim = typemax(Int), outputlevel = 0)
        @test fidelity(mps_vector(getpsi(engine), sd), mps_vector(psi0, sd)) > 1 - 1e-10
    end

    @testset "Time-dependent Hamiltonian with updateH!" begin
        Random.seed!(1234)
        s = sq
        psi0 = MPS(s, neel)
        v = mps_vector(psi0, sd)
        engine = TDVPEngine(psi0, coupling_model(field_terms(N, 0.0), s))
        for ii = 1 : numsteps
            h = 0.2 * ii
            updateH!(engine, coupling_model(field_terms(N, h), s))
            tdvpsweep!(engine, -im * dt; nsite = 2, maxdim = 64, cutoff = 1e-12)
            v = exp(-im * dt * ed_matrix(field_terms(N, h), sd)) * v
        end
        @test fidelity(mps_vector(getpsi(engine), sd), v) > 1 - 1e-6
    end

    @testset "Imaginary time without normalization" begin
        Random.seed!(1234)
        terms = field_terms(N, 0.7)
        e_ed, _ = ed_lowest(terms, sd; sector = [("Sz", 0.0)])
        s = sq
        H = MPO(opsum(terms), s)
        engine = TDVPEngine(MPS(s, neel), H)
        for ii = 1 : 5
            tdvpsweep!(engine, -0.1; nsite = 2, maxdim = 64, cutoff = 1e-12,
                       normalize = false)
        end
        psi = getpsi(engine)
        @test abs(norm(psi) - 1) > 1e-3
        # The energy is that of the normalized state
        @test abs(getenergy(engine) - real(inner(psi', H, psi)) / norm(psi)^2) < 1e-8
        @test getenergy(engine) > e_ed[1] - 1e-8
    end
end
