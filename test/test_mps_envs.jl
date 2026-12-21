# MPS: the environments of every form of the Hamiltonian, measurements and applyH, against
# the exact state vectors

include("helpers.jl")

import TenNetLib: nsite, set_nsite!

# A user-defined environment: another environment shifted by a constant
struct ShiftedEnv{E} <: AbstractProjEnv
    PH::E
    shift::Float64
end
Base.length(P::ShiftedEnv) = length(P.PH)
Base.copy(P::ShiftedEnv) = ShiftedEnv(copy(P.PH), P.shift)
nsite(P::ShiftedEnv) = nsite(P.PH)
set_nsite!(P::ShiftedEnv, n::Int) = (set_nsite!(P.PH, n); P)
position!(P::ShiftedEnv, psi::MPS, pos::Int) = (position!(P.PH, psi, pos); P)
invalidate_env!(P::ShiftedEnv, first::Int, last::Int) = (invalidate_env!(P.PH, first, last); P)
product(P::ShiftedEnv, v::ITensor) = product(P.PH, v) + P.shift * v

# The energy of the effective Hamiltonian at every position, for one-site and two-site
# environments: the largest difference from `eref`
function worst_energy(sysenv, eref::Float64)::Float64
    N = length(sysenv)
    worst = 0.0
    for ns in (1, 2), pos = 1 : N - ns + 1
        set_nsite!(sysenv, ns)
        move_center!(sysenv, pos)
        position!(sysenv, pos)
        phi = ns == 1 ? sysenv.psi[pos] : sysenv.psi[pos] * sysenv.psi[pos + 1]
        e = real(scalar(dag(phi) * product(sysenv, phi))) / norm(phi)^2
        worst = max(worst, abs(e - eref))
    end
    return worst
end

@testset "MPS: environments and measurements" begin
    N = 8
    neel = [isodd(n) ? "Up" : "Dn" for n = 1 : N]
    half = [isodd(n) ? "Occ" : "Emp" for n = 1 : N]
    # Site type, terms, sector of the ground state and a state in it
    models = [("S=1/2", heisenberg(N; J2 = 0.3), [("Sz", 0.0)], neel),
              ("Fermion", complex_fermions(N), [("N", N / 2)], half)]

    @testset "Environments: energy at every position ($sitetype, qn = $qn)" for
        (sitetype, terms, _, state) in models, qn in (true, false)

        Random.seed!(1234)
        s = siteinds(sitetype, N; conserve_qns = qn)
        sd = removeqns.(s)
        psi = random_mps(s, state; linkdims = 4)
        v = statevector(psi)
        E = real(expectation(v, terms, sd))
        M = random_mps(s, state; linkdims = 2)
        Epen = E + 2.0 * abs2(dot(statevector(M), v)) / norm(v)^2
        k = length(terms) ÷ 2
        forms = Any[("CouplingModel", coupling_model(terms, s)),
                    ("MPO", MPO(opstrings(terms), s)),
                    ("Vector{MPO}", MPO[MPO(opsum(terms[1 : k]), s),
                                        MPO(opsum(terms[k + 1 : end]), s)])]
        # Objects with and without QNs cannot be mixed (only `measure` mixes them)
        if qn
            pd = random_mps(sd, state; linkdims = 2)
            @test_throws "Only one of the MPS and the `MPO` has QNs" StateEnvs(
                psi, MPO(opstrings(terms), sd))
            @test_throws "Only one of the MPS and the `MPO` has QNs" StateEnvs(pd, forms[2][2])
            @test_throws "Only one of the MPS and the `CouplingModel` has QNs" StateEnvs(
                pd, forms[1][2])
            @test_throws "Only one of the MPS and the `CouplingModel` has QNs" applyH(
                forms[1][2], pd)
            @test_throws "Only one of the MPS and a penalty state has QNs" StateEnvs(
                psi, forms[2][2], [pd]; weight = 2)
            @test_throws "Only one of the MPS and the `MPO` has QNs" krylov_extend!(
                copy(pd), forms[2][2]; extension_maxdim = 2)
            # Environments given directly, penalty environments and sums of MPOs
            Hm, Hmd = forms[2][2], MPO(opstrings(terms), sd)
            msg = "Only one of the MPS and the environment has QNs"
            @test_throws msg StateEnvs(pd, ProjMPO(Hm))
            @test_throws "Only one of the Hamiltonian and a penalty state has QNs" StateEnvs(
                pd, ProjMPO(Hm), [pd]; weight = 2)
            @test_throws msg updateH!(StateEnvs(psi, ProjMPO(Hm)), ProjMPO(Hmd))
            @test_throws msg krylov_extend!(copy(pd), ProjMPO(Hm); extension_maxdim = 2)
            @test_throws msg applyH(ProjMPO(Hm), pd)
            @test_throws msg applyH(ProjPenalty(Hm, [psi]; weight = 1), pd)
            @test_throws "Only one of the Hamiltonian and a penalty state has QNs" ProjPenalty(
                Hm, [pd]; weight = 1)
            @test_throws "Only some of the MPOs have QNs" CouplingModel(Hm, Hmd)
            @test_throws "Only some of the MPOs have QNs" ProjMPOSum2([Hm, Hmd])
            @test StateEnvs(psi, ProjMPO(Hm)) isa StateEnvs
        end
        for (name, H) in forms
            @test worst_energy(StateEnvs(psi, H), E) < 1e-10
            @test worst_energy(StateEnvs(psi, H, [M]; weight = 2.0), Epen) < 1e-10
        end
        # Every field of the environment of a `CouplingModel` and of the penalty environment
        # has a concrete type (or a union of concrete types); `weight` may be any real number
        P = StateEnvs(psi, coupling_model(terms, s)).PH
        @test concrete_fields(P)
        @test typeof(copy(P)) == typeof(P)
        Pp = StateEnvs(psi, coupling_model(terms, s), [M]; weight = 2).PH
        @test concrete_fields(Pp)
        @test concrete_fields(Pp.PH)
        @test Pp.weight === 2.0
        @test typeof(copy(Pp)) == typeof(Pp)
        # `ProjPenalty` built directly: `weight` has no default, and must be positive
        @test_throws UndefKeywordError ProjPenalty(MPO(opsum(terms), s), [M])
        @test_throws "`ProjPenalty()`: `weight` must be > 0" ProjPenalty(MPO(opsum(terms), s), [M];
                                                                       weight = -1)
        @test ProjPenalty(MPO(opsum(terms), s), [M]; weight = 3).weight === 3.0
        # updateH! with penalty states and an integer weight. The new environment has the
        # type of the old one: penalty states cannot be added to a `StateEnvs` without them
        @test_throws "`StateEnvs` was created with" updateH!(
            StateEnvs(psi, coupling_model(terms, s)), coupling_model(terms, s), [M]; weight = 2)
        se = StateEnvs(psi, coupling_model(terms, s), [M]; weight = 1.0)
        updateH!(se, coupling_model(terms, s), [M]; weight = 2)
        @test se.PH.weight === 2.0
        @test worst_energy(se, Epen) < 1e-10
        # A user-defined environment, alone and with a penalty state
        P = ShiftedEnv(ProjMPO(MPO(opsum(terms), s)), 0.7)
        @test worst_energy(StateEnvs(psi, P), E + 0.7) < 1e-10
        @test worst_energy(StateEnvs(psi, P, [M]; weight = 2.0), Epen + 0.7) < 1e-10
        # The environment of another state: its environments are not used
        other = StateEnvs(random_mps(s, state; linkdims = 4), coupling_model(terms, s))
        fullsweep!(other, eig_solver, 2, SweepData(); maxdim = 8, outputlevel = 0)
        sysenv = StateEnvs(psi, getenv(other))
        set_nsite!(sysenv, 2)
        position!(sysenv, 1)
        phi = sysenv.psi[1] * sysenv.psi[2]
        @test abs(real(scalar(dag(phi) * product(sysenv, phi))) / norm(phi)^2 - E) < 1e-10
        # updateH! with another Hamiltonian: twice the terms
        updateH!(sysenv, coupling_model([(2c, o) for (c, o) in terms], s))
        @test worst_energy(sysenv, 2E) < 1e-10
        @test_throws ErrorException updateH!(sysenv, MPO(opsum(terms), s))
    end

    @testset "A user-defined environment in DMRG and in dynamic sweeps" begin
        Random.seed!(1234)
        terms = heisenberg(N; J2 = 0.3)
        s = siteinds("S=1/2", N; conserve_qns = true)
        e, _ = exact_lowest(terms, removeqns.(s); sector = [("Sz", 0.0)])
        P = ShiftedEnv(ProjMPO(MPO(opsum(terms), s)), 0.7)
        p = DMRGParams(; maxdim = [16, 32], nsweeps = [4, 4], cutoff = 1e-14)
        sw = dmrg!(StateEnvs(random_mps(s, neel; linkdims = 4), P), p, 2; outputlevel = 0)
        @test abs(sw.energy[end] - (e[1] + 0.7)) < ETOL
        # Without applyH, no Global Subspace Expansion; the dynamic sweeps start with two-site
        # updates instead
        @test_throws ErrorException krylov_extend!(StateEnvs(MPS(s, neel), P); outputlevel = 0)
        sysenv = StateEnvs(MPS(s, neel), P)
        sw = SweepData()
        for k = 1 : 8
            dynamic_fullsweep!(sysenv, eig_solver, sw; maxdim = 32, cutoff = 1e-14,
                               outputlevel = 0)
        end
        @test abs(sw.energy[end] - (e[1] + 0.7)) < ETOL
        # One environment in two StateEnvs: each uses its own copy
        Pm = ProjMPO(MPO(opsum(terms), s))
        pA = random_mps(s, neel; linkdims = 4)
        pB = random_mps(s, neel; linkdims = 4)
        seA = StateEnvs(pA, Pm)
        seB = StateEnvs(pB, Pm)
        fullsweep!(seA, eig_solver, 2, SweepData(); maxdim = 8, outputlevel = 0)
        @test worst_energy(seB, real(expectation(statevector(pB), terms, removeqns.(s)))) < 1e-10
        # An environment of another number of sites
        s6 = siteinds("S=1/2", N - 2; conserve_qns = true)
        @test_throws ErrorException StateEnvs(MPS(s6, neel[1 : N - 2]), Pm)
    end

    @testset "Threaded loops over the terms" begin
        Random.seed!(1234)
        terms = heisenberg(N; J2 = 0.3)
        s = siteinds("S=1/2", N; conserve_qns = true)
        psi = random_mps(s, neel; linkdims = 4)
        v = statevector(psi)
        try
            using_threaded_loop(true)
            @test using_threaded_loop()
            H = coupling_model(terms, s; chunksize = 2)
            @test worst_energy(StateEnvs(psi, H), real(expectation(v, terms, removeqns.(s)))) <
                  1e-10
            @test relerr(statevector(applyH(H, psi; maxdim = typemax(Int))),
                         exact_matrix(terms, removeqns.(s)) * v) < 1e-8
        finally
            using_threaded_loop(false)
        end
        @test !using_threaded_loop()
    end

    # 2Sz = 0, and 2Sz = 2 with one more spin up
    @testset "Measurements on random states (qn = $qn, $(count(==("Up"), state)) up)" for
        (qn, state) in ((true, neel), (false, neel), (true, [n <= N ÷ 2 + 1 ? "Up" : "Dn" for n = 1 : N]))

        Random.seed!(1234)
        s = siteinds("S=1/2", N; conserve_qns = qn)
        sd = removeqns.(s)
        psi = random_mps(s, state; linkdims = 6)
        v = statevector(psi)
        ex(ops) = expectation(v, [(1.0, ops)], sd)
        @test maximum(abs.(measure(psi, "Sz") - [ex([("Sz", jj)]) for jj = 1 : N])) < 1e-10
        @test measure(Float64, psi, "Sz"; sites = 2 : 4) ≈ real([ex([("Sz", jj)]) for jj = 2 : 4])
        @test abs(measure(psi, "Sz", 3) - ex([("Sz", 3)])) < 1e-10
        @test abs(measure(psi, ["Sz" => 1, "Sz" => 5]) - ex([("Sz", 1), ("Sz", 5)])) < 1e-10
        @test abs(measure(psi, ["S+" => 6, "S-" => 2]) - ex([("S+", 6), ("S-", 2)])) < 1e-10
        @test abs(measure(psi, op("Sz", s[4])) - ex([("Sz", 4)])) < 1e-10
        # Operators as ITensors without QNs on a state with QNs
        @test abs(measure(psi, [op("Sx", sd[2]), op("Sx", sd[7])]) -
                  ex([("Sx", 2), ("Sx", 7)])) < 1e-10
        # Entropy and spectrum at every bond, from the Schmidt values of the vector
        for b = 1 : N - 1
            p = schmidt_weights(v, sd, collect(1 : b))
            @test abs(entanglement_entropy(copy(psi), b) - entropy_of(p)) < 1e-10
            spec = sort(bond_spectrum(copy(psi), b); rev = true)
            @test norm(spec - p[1 : length(spec)]) < 1e-10
            if qn
                w = charge_weights(v, sd, collect(1 : b), spin_charge)
                wb = Dict{Int, Float64}()
                for (q, e) in bond_spectrum(copy(psi), b; by_charge = true)
                    wb[val(q, "Sz")] = get(wb, val(q, "Sz"), 0.0) + sum(e)
                end
                @test all(abs(get(wb, q, 0.0) - x) < 1e-10 for (q, x) in w)
            end
        end
        @test length(entanglement_entropy(psi)) == N - 1
        @test length(bond_spectrum(psi; bonds = [2, 4])) == 2
        @test_throws ErrorException entanglement_entropy(psi, 0)
        @test_throws ErrorException bond_spectrum(psi, N)
        qn || @test_throws ErrorException bond_spectrum(psi, 2; by_charge = true)
    end

    @testset "Measurements of fermions" begin
        Random.seed!(1234)
        s = siteinds("Fermion", N; conserve_qns = true)
        sd = removeqns.(s)
        psi = random_mps(s, half; linkdims = 6)
        v = statevector(psi)
        ex(ops) = expectation(v, [(1.0, ops)], sd)
        # Jordan-Wigner strings, operators in and out of order, two on one site
        for ops in (["Cdag" => 2, "C" => 6], ["C" => 6, "Cdag" => 2],
                    ["Cdag" => 1, "Cdag" => 3, "C" => 6, "C" => 8], ["Cdag" => 3, "N" => 3, "C" => 6])
            @test abs(measure(psi, ops) - ex([(o.first, o.second) for o in ops])) < 1e-10
        end
        @test maximum(abs.(measure(psi, "N") - [ex([("N", jj)]) for jj = 1 : N])) < 1e-10
    end

    @testset "applyH" begin
        Random.seed!(1234)
        terms = heisenberg(N; J2 = 0.3)
        for qn in (true, false)
            s = siteinds("S=1/2", N; conserve_qns = qn)
            sd = removeqns.(s)
            psi = random_mps(s, neel; linkdims = 4)
            ex = exact_matrix(terms, sd) * statevector(psi)
            k = length(terms) ÷ 2
            Hs = MPO[MPO(opsum(terms[1 : k]), s), MPO(opsum(terms[k + 1 : end]), s)]
            # A CouplingModel, and the environments of a vector of MPOs and of one MPO
            for H in (coupling_model(terms, s), StateEnvs(psi, Hs).PH,
                      StateEnvs(psi, MPO(opsum(terms), s)).PH)
                @test relerr(statevector(applyH(H, psi; maxdim = typemax(Int))), ex) < 1e-8
                @test maxlinkdim(applyH(H, psi; maxdim = 4)) <= 4
            end
        end
    end

end
