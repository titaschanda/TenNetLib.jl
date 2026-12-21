# Loop-free networks: applyH, Global Subspace Expansion, measurements, local updates, options
# and errors, and copies that the sweeps leave unchanged, against the exact state vectors

include("helpers.jl")

# An environment whose `applyH` returns a network without QNs
struct DenseResultEnv <: AbstractLFTNProjEnv end
TenNetLib.applyH(P::DenseResultEnv, phi::AbstractLFTN; kwargs...) = TNL._dense(phi)

# An environment that defines `applyH` only for a `BTTN`
struct BTTNOnlyEnv <: AbstractLFTNProjEnv
    H::BTTNO
end
TenNetLib.applyH(P::BTTNOnlyEnv, phi::BTTN; kwargs...) = apply(P.H, phi; kwargs...)

@testset "Loop-free networks: applyH, GSE, measurements, options" begin
    N = 8
    terms = heisenberg(N; J2 = 0.3)
    os = opstrings(terms)
    sq = siteinds("S=1/2", N; conserve_qns = true)
    sd = removeqns.(sq)
    Hd = exact_matrix(terms, sd)
    Hq = CouplingModel(os, sq)
    fg, fs = fork_graph([3, 3, 2])
    dmrgp(; kw...) = DMRGParams(; kw...)

    @testset "applyH" begin
        Random.seed!(1234)
        psi = random_bttn(sq; linkdims = 4, qn = QN("Sz", 0))
        M = normalize!(random_bttn(sq; linkdims = 4, qn = QN("Sz", 0)))
        v = statevector(psi)
        vm = statevector(M)
        ex = Hd * v
        @test relerr(statevector(applyH(Hq, psi; maxdim = 256)), ex) < 1e-10
        @test relerr(statevector(applyH(LFTNProjCouplingModel(psi, Hq), psi; maxdim = 256)), ex) <
              1e-10
        @test relerr(statevector(applyH(ProjLFTNO(psi, LFTNO(os, psi)), psi; maxdim = 256)), ex) <
              1e-10
        P = LFTNProjPenalty(psi, LFTNProjCouplingModel(psi, Hq), [M]; weight = 2.0)
        @test relerr(statevector(applyH(P, psi; maxdim = 256)), ex + 2.0 * dot(vm, v) * vm) < 1e-9
        @test TNL._has_applyH(P, psi)
        @test !TNL._has_applyH(ShiftedTreeEnv(LFTNProjCouplingModel(psi, Hq), 1.0), psi)
        # A long-range model on a dense fork network, with a compressed operator
        lr = long_range(N)
        pf = random_lftn(sd, fg, fs; linkdims = 4)
        exf = exact_matrix(lr, sd) * statevector(pf)
        Hlr = CouplingModel(opstrings(lr), sd)
        @test relerr(statevector(applyH(Hlr, pf; maxdim = 256)), exf) < 1e-10
        @test relerr(statevector(applyH(Hlr, pf; maxdim = 256, operator_cutoff = 1e-10)), exf) < 1e-4
        # The operator kept by the environment gives the same result
        Pc = LFTNProjCouplingModel(psi, Hq)
        a = statevector(applyH(Pc, psi; maxdim = 256))
        @test !isnothing(Pc.opcache)
        @test relerr(statevector(applyH(Pc, psi; maxdim = 256)), a) < 1e-12
        @test relerr(statevector(applyH(Pc, psi; maxdim = 256, cache_operator = false)), a) < 1e-12
        @test isnothing(Pc.opcache)
        # A network with another structure
        @test_throws ErrorException applyH(LFTNProjCouplingModel(random_bttn(sd; linkdims = 2),
                                                                 Hlr), pf)
        # Objects with and without QNs cannot be mixed: an environment, a `CouplingModel` or
        # penalty states with QNs and a network without, and the other way round
        Pq = LFTNProjCouplingModel(psi, Hq)
        pd = random_bttn(sd; linkdims = 2)
        @test_throws "Only one of the network and the environment has QNs" applyH(Pq, pd)
        @test_throws "Only one of the network and the `CouplingModel` has QNs" applyH(Hq, pd)
        @test_throws "Only one of the network and the `CouplingModel` has QNs" applyH(
            CouplingModel(os, sd), psi)
        @test_throws "Only one of the network and the environment has QNs" applyH(P, pd)
        @test_throws "Only one of the network and the `CouplingModel` has QNs" krylov_extend!(
            copy(pd), Hq; extension_maxdim = 2)
        # A `CouplingModel` whose terms were changed by hand
        Cd = CouplingModel(os, sd)
        Cd.terms[2][first(keys(Cd.terms[2]))] = first(values(Hq.terms[2]))
        @test_throws "Only one of the network and some terms of the `CouplingModel` at site 2" applyH(
            Cd, pd)
        @test_throws "Only one of the network and some terms of the `CouplingModel` at site 2" StateEnvs(
            pd, Cd)
        # The result of a user-defined `applyH` must have the QN status of the network
        @test_throws "Only one of the network and the result of `applyH` has QNs" krylov_extend!(
            copy(psi), DenseResultEnv(); extension_maxdim = 2, outputlevel = 0)
        # A user-defined `applyH` for the type of the network only (here `BTTN`)
        P1 = BTTNOnlyEnv(BTTNO(os, psi))
        @test TNL._has_applyH(P1, psi) && !TNL._has_applyH(P1, LFTN(psi))
        @test isnothing(krylov_extend!(copy(psi), P1; extension_maxdim = 2, outputlevel = 0))
    end

    @testset "Global Subspace Expansion" begin
        Random.seed!(1234)
        Hcm_d = CouplingModel(os, sd)
        for (psi, H) in ((random_bttn(sq; linkdims = 2, qn = QN("Sz", 0)), Hq),
                         (random_lftn(sd, fg, fs; linkdims = 1), Hcm_d),
                         (random_bttn(sd; linkdims = 2), Hcm_d))
            v0 = statevector(psi)
            # The state does not change; the links grow by about extension_maxdim
            p = copy(psi)
            krylov_extend!(p, H; extension_applyH_maxdim = 16, extension_maxdim = 3)
            @test maxlinkdim(psi) < maxlinkdim(p) <= maxlinkdim(psi) + 3
            @test fidelity(statevector(p), v0) > 1 - 1e-10
            # In a StateEnvs, with each environment; sweeps without noise then lower the energy
            for env in (H, LFTNO(os, psi))
                sysenv = StateEnvs(psi, env)
                krylov_extend!(sysenv; extension_applyH_maxdim = 16, extension_maxdim = 4,
                               outputlevel = 0)
                @test fidelity(statevector(sysenv.psi), v0) > 1 - 1e-10
                # The operator kept by a CouplingModel has the QNs of the network
                if env isa CouplingModel
                    @test siteinds(last(sysenv.PH.opcache)) == siteinds(psi)
                    @test hasqns(last(sysenv.PH.opcache)) == hasqns(psi)
                    @test concrete_fields(sysenv.PH)
                end
                sw = SweepData()
                for k = 1 : 4
                    fullsweep!(sysenv, eig_solver, sw; maxdim = 16, outputlevel = 0)
                end
                vv = statevector(sysenv.psi)
                @test abs(sw.energy[end] - real(dot(vv, Hd * vv)) / norm(vv)^2) < 1e-10
                @test all(<=(1e-10), diff(sw.energy))
            end
        end
        # With penalty states
        psi = random_bttn(sq; linkdims = 2, qn = QN("Sz", 0))
        M = normalize!(random_bttn(sq; linkdims = 2, qn = QN("Sz", 0)))
        se = StateEnvs(psi, Hq, [M]; weight = 1.0)
        v0 = statevector(se.psi)
        krylov_extend!(se; extension_applyH_maxdim = 16, extension_maxdim = 3, outputlevel = 0)
        @test maxlinkdim(se.psi) <= maxlinkdim(psi) + 3
        @test fidelity(statevector(se.psi), v0) > 1 - 1e-10
        # The operator of a CouplingModel is kept for the next expansions
        sysenv = StateEnvs(psi, Hq)
        krylov_extend!(sysenv; extension_applyH_maxdim = 16, extension_maxdim = 2, outputlevel = 0)
        op1 = last(sysenv.PH.opcache)
        krylov_extend!(sysenv; extension_applyH_maxdim = 16, extension_maxdim = 2, outputlevel = 0)
        @test last(sysenv.PH.opcache) === op1
        krylov_extend!(sysenv; extension_applyH_maxdim = 16, extension_maxdim = 2,
                       extension_applyH_operator_cutoff = 1e-12, outputlevel = 0)
        @test last(sysenv.PH.opcache) !== op1
        krylov_extend!(sysenv; extension_applyH_maxdim = 16, extension_maxdim = 2,
                       extension_applyH_cache_operator = false, outputlevel = 0)
        @test isnothing(sysenv.PH.opcache)
        # extension_cutoff = 0: the state and its canonical form are kept
        p = random_bttn(sq; linkdims = 2, qn = QN("Sz", 0))
        v0 = statevector(p)
        krylov_extend!(p, Hq; extension_cutoff = 0.0, extension_applyH_maxdim = 16,
                       extension_maxdim = 8)
        @test fidelity(statevector(p), v0) > 1 - 1e-10
        @test abs(norm(p[orthocenter(p)]) - norm(statevector(p))) < 1e-10
        # A group of degenerate weights is not split
        i = Index([QN("Sz", 1) => 1, QN("Sz", -1) => 1]; tags = "i")
        j = Index([QN("Sz", 1) => 1, QN("Sz", -1) => 1]; tags = "j")
        A = ITensor(i, dag(j))
        A[i => 1, j => 1] = 1.0
        A[i => 2, j => 2] = 1.0
        @test dim(TNL._gse_new_states(A, [i], 1e-12, 1, ts"Link")[2]) == 2
        @test dim(TNL._gse_new_states(A, [i], 1e-12, 2, ts"Link")[2]) == 2
        A[i => 2, j => 2] = 0.5
        @test dim(TNL._gse_new_states(A, [i], 1e-12, 1, ts"Link")[2]) == 1
        sysenv = StateEnvs(random_bttn(sq; linkdims = 4, qn = QN("Sz", 0)), Hq)
        for k = 1 : 4
            fullsweep!(sysenv, eig_solver, SweepData(); outputlevel = 0)
        end
        d0 = maxlinkdim(sysenv.psi)
        krylov_extend!(sysenv; extension_applyH_maxdim = 16, extension_maxdim = 1, outputlevel = 0)
        @test d0 < maxlinkdim(sysenv.psi) <= d0 + 5
        # A user-defined environment without applyH
        @test_throws ErrorException krylov_extend!(StateEnvs(psi, ShiftedTreeEnv(
            LFTNProjCouplingModel(psi, Hq), 1.0)); outputlevel = 0)
    end

    @testset "Measurements on random networks ($name)" for (name, qn, mk) in
        (("fork, QN", true, s -> random_lftn(s, fg, fs; linkdims = 6, qn = QN("Sz", 0))),
         ("fork, dense", false, s -> random_lftn(s, fg, fs; linkdims = 6)),
         ("BTTN, QN, 2Sz = 2, dummy index on a leaf", true,
          s -> move_qnnode!(random_bttn(s; linkdims = 6, qn = QN("Sz", 2)), (1, 4))))
        Random.seed!(1234)
        s = qn ? sq : sd
        psi = mk(s)
        v = statevector(psi)
        ex(ops) = expectation(v, [(1.0, ops)], sd)
        @test maximum(abs.(measure(copy(psi), "Sz") - [ex([("Sz", jj)]) for jj = 1 : N])) < 1e-10
        @test measure(Float64, copy(psi), "Sz"; sites = 2 : 4) ≈
              real([ex([("Sz", jj)]) for jj = 2 : 4])
        @test abs(measure(copy(psi), ["Sz" => 1, "Sz" => N]) - ex([("Sz", 1), ("Sz", N)])) < 1e-10
        @test abs(measure(copy(psi), ["S+" => 7, "S-" => 2]) - ex([("S+", 7), ("S-", 2)])) < 1e-10
        @test abs(measure(copy(psi), op("Sz", s[3])) - ex([("Sz", 3)])) < 1e-10
        @test abs(measure(copy(psi), [op("Sx", sd[1]), op("Sx", sd[6])]) -
                  ex([("Sx", 1), ("Sx", 6)])) < 1e-10
        # Entropy and spectrum at every link, from the Schmidt values of the vector
        for link in TNL._lftn_links(psi)
            A = side_sites(psi, link)
            p = schmidt_weights(v, sd, A)
            @test abs(entanglement_entropy(copy(psi), link) - entropy_of(p)) < 1e-10
            @test abs(entanglement_entropy(copy(psi), LFTNLink(link.second, link.first)) - entropy_of(p)) <
                  1e-10
            spec = sort(bond_spectrum(copy(psi), link); rev = true)
            @test norm(spec - p[1 : length(spec)]) < 1e-10
            # The charges of the sites on the side of `link.first`, for both orientations
            qn || continue
            for l in (link, LFTNLink(link.second, link.first))
                w = charge_weights(v, sd, side_sites(psi, l), spin_charge)
                wb = Dict{Int, Float64}()
                for (q, e) in bond_spectrum(copy(psi), l; by_charge = true)
                    wb[val(q, "Sz")] = get(wb, val(q, "Sz"), 0.0) + sum(e)
                end
                @test all(abs(get(wb, q, 0.0) - x) < 1e-10 for (q, x) in w)
                @test all(abs(get(w, q, 0.0) - x) < 1e-10 for (q, x) in wb)
            end
        end
        S = entanglement_entropy(copy(psi))
        @test length(S) == length(psi.graph.nodes) - 1
        link = first(keys(S))
        @test length(bond_spectrum(copy(psi))) == length(S)
        @test_throws ErrorException entanglement_entropy(copy(psi), LFTNLink((1, 1), (3, 1)))
        @test_throws ErrorException entanglement_entropy(copy(psi), LFTNLink((0, 1), (1, 1)))
        qn || @test_throws ErrorException bond_spectrum(copy(psi), link; by_charge = true)
    end

    @testset "Measurements of fermions" begin
        Random.seed!(1234)
        s = siteinds("Fermion", N; conserve_qns = true)
        psi = random_lftn(s, fg, fs; linkdims = 6, qn = QN(("Nf", 4, -1)))
        v = statevector(psi)
        ex(ops) = expectation(v, [(1.0, ops)], removeqns.(s))
        @test maximum(abs.(measure(copy(psi), "N") - [ex([("N", jj)]) for jj = 1 : N])) < 1e-10
        @test maximum(abs(measure(copy(psi), ["Cdag" => ii, "C" => jj]) -
                          ex([("Cdag", ii), ("C", jj)])) for ii = 1 : N for jj = 1 : N if ii != jj) <
              1e-10
        for ops in (["C" => 2, "Cdag" => 5], ["Cdag" => 1, "Cdag" => 3, "C" => 6, "C" => 8],
                    ["Cdag" => 3, "N" => 3, "C" => 6])
            @test abs(measure(copy(psi), ops) - ex([(o.first, o.second) for o in ops])) < 1e-10
        end
        @test abs(measure(Float64, copy(psi), "N", 3) - real(ex([("N", 3)]))) < 1e-10
    end

    @testset "Entropy does not truncate the network" begin
        # After GSE, the added states have zero weight. Moving the center by QR keeps them,
        # except in the QN sectors without any weight; a truncation would leave only the
        # Schmidt rank of each link.
        Random.seed!(1234)
        psi = random_bttn(sq; linkdims = 2, qn = QN("Sz", 0))
        krylov_extend!(psi, Hq; extension_applyH_maxdim = 16, extension_maxdim = 4)
        links = TNL._lftn_links(psi)
        ranks = [count(>(1e-20), bond_spectrum(copy(psi), l)) for l in links]
        v = statevector(psi)
        entanglement_entropy(psi)
        bond_spectrum(psi, LFTNLink((1, 1), (2, 1)); by_charge = true)
        @test sum(dim(commonind(psi[l.first], psi[l.second])) for l in links) > sum(ranks) + 4
        @test norm(statevector(psi) - v) < 1e-10
    end

    @testset "Local updates, truncation errors and linkwise_maxdim" begin
        Random.seed!(1234)
        psi = random_bttn(sq; linkdims = 4, qn = QN("Sz", 0))
        sysenv = StateEnvs(psi, Hq)
        energy, err = update_position!(sysenv, eig_solver, (1, 1); maxdim = 8)
        @test err == 0.0
        v = statevector(sysenv.psi)
        @test abs(energy - real(dot(v, Hd * v)) / norm(v)^2) < 1e-10
        @test orthocenter(sysenv.psi) == (1, 1)
        sw = SweepData()
        for k = 1 : 3
            fullsweep!(sysenv, eig_solver, sw; maxdim = 4, noise = 1e-3, cutoff = 1e-12,
                       outputlevel = 0)
        end
        @test length(sw.maxtruncerr) == 3 && any(>(0.0), sw.maxtruncerr)
        @test maxlinkdim(sysenv.psi) <= 4
        # A link with a smaller maxdim keeps it
        link = LFTNLink((1, 1), (2, 1))
        sysenv = StateEnvs(random_bttn(sq; linkdims = 4, qn = QN("Sz", 0)), Hq)
        for k = 1 : 4
            fullsweep!(sysenv, eig_solver, SweepData(); maxdim = 8, noise = 1e-3,
                       linkwise_maxdim = Dict(link => 2), outputlevel = 0)
        end
        @test dim(linkind(sysenv.psi, link.first, link.second)) <= 2
        @test maxlinkdim(sysenv.psi) > 4
    end

    @testset "Options, errors, warnings and copies" begin
        Random.seed!(1234)
        psi0 = random_bttn(sq; linkdims = 4, qn = QN("Sz", 0))
        path = default_sweeppath(psi0)
        p1 = dmrgp(maxdim = [8], nsweeps = [1], noise = 1e-3)
        @test_throws ErrorException dmrg1(psi0, Hq, p1; outputlevl = 0)
        @test_throws ErrorException dmrg1(psi0, Hq, p1; maxdim = 8, outputlevel = 0)
        @test_throws ErrorException dmrg1(psi0, Hq, p1; time_step = 0.1, outputlevel = 0)
        @test_throws ErrorException dmrg1(psi0, Hq, p1; sweeppath = path[1 : 2], outputlevel = 0)
        @test_throws ErrorException dmrg1(psi0, Hq, p1; sweeppath = [path; path[1]],
                                          outputlevel = 0)
        @test_throws ErrorException dmrg1(psi0, Hq, p1; sweeppath = [(9, 9)], outputlevel = 0)
        @test_throws ErrorException fullsweep!(StateEnvs(psi0, Hq), eig_solver, SweepData();
                                               time_step = 0.1, outputlevel = 0)
        @test_throws ErrorException fullsweep!(StateEnvs(psi0, Hq), exp_solver, SweepData();
                                               outputlevel = 0)
        # Options that would have no effect
        @test_throws ErrorException dmrg1(psi0, Hq, p1; extension_maxdim = 8, outputlevel = 0)
        @test_throws "`dmrg1()`: `weight` needs penalty states" dmrg1(psi0, Hq, p1; weight = 10,
                                                                      outputlevel = 0)
        @test_throws "`dmrg1()`: Penalty states need `weight`" dmrg1(psi0, Hq, [psi0], p1;
                                                                     outputlevel = 0)
        @test_throws ErrorException tdvpsweep!(TDVPEngine(psi0, Hq), -0.1im; extension_maxdim = 8,
                                               outputlevel = 0)
        @test_throws ErrorException measure(psi0, [op("Sz", siteinds("S=1/2", 1)[1])])
        @test_logs (:warn, r"without noise") match_mode=:any dmrg1(psi0, Hq,
                                                                   dmrgp(maxdim = [16], nsweeps = [1]);
                                                                   outputlevel = 0)
    end

    @testset "Copies that the sweeps leave unchanged" begin
        # Copies of a network share its tensors. Neither the state given to `StateEnvs` nor a
        # copy taken with `getpsi` may change when the sweeps go on, so the sweeps, and
        # `normalize!`, replace tensors instead of changing them in place.
        Random.seed!(1234)
        saved(p) = Dict(node => copy(t) for (node, t) in p.tensors)
        unchanged(p, s) = all(norm(p[node] - s[node]) == 0 for node in keys(s))
        for psi0 in (random_bttn(sq; linkdims = 4, qn = QN("Sz", 0)),
                     random_lftn(sq, fg, fs; linkdims = 4, qn = QN("Sz", 0)))
            s0 = saved(psi0)
            sysenv = StateEnvs(psi0, Hq)
            dmrg!(sysenv, dmrgp(maxdim = [16], nsweeps = [2], noise = 1e-3); outputlevel = 0)
            dmrg!(sysenv, dmrgp(maxdim = [16], nsweeps = [1]); outputlevel = 0)
            @test unchanged(psi0, s0)
            psi = getpsi(sysenv)
            s1 = saved(psi)
            dmrg!(sysenv, dmrgp(maxdim = [16], nsweeps = [2]); outputlevel = 0)
            @test unchanged(psi, s1)
        end
        # `normalize!` of a copy leaves the network it was copied from unchanged
        psi = 2.0 * random_bttn(sq; linkdims = 4, qn = QN("Sz", 0))
        s = saved(psi)
        phi = normalize!(copy(psi))
        @test unchanged(psi, s)
        @test norm(phi) ≈ 1.0 && norm(psi) ≈ 2.0
    end
end
