# Loop-free networks: environments, updateH!, applyH, Global Subspace Expansion, measurements,
# local updates, options and errors, against the exact state vectors

include("helpers.jl")

# The largest difference from `eref` of the energy at the center, for every center
function worst_energy(sysenv::StateEnvs, eref::Float64)::Float64
    worst = 0.0
    for node in default_sweeppath(sysenv.psi)
        move_center!(sysenv, node)
        worst = max(worst, abs(center_energy(sysenv) - eref))
    end
    return worst
end

@testset "Loop-free networks: environments, GSE, measurements" begin
    N = 8
    terms = heisenberg(N; J2 = 0.3)
    os = opstrings(terms)
    sq = siteinds("S=1/2", N; conserve_qns = true)
    sd = removeqns.(sq)
    Hd = exact_matrix(terms, sd)
    Hq = CouplingModel(os, sq)
    fg, fs = fork_graph([3, 3, 2])

    @testset "Energy at every center ($name)" for (name, mk) in
        (("BTTN, QN", () -> random_bttn(sq; linkdims = 4, qn = QN("Sz", 0))),
         ("BTTN, dense", () -> random_bttn(sd; linkdims = 4)),
         ("fork, QN", () -> random_lftn(sq, fg, fs; linkdims = 4, qn = QN("Sz", 0))))

        Random.seed!(1234)
        psi = mk()
        s = siteinds(psi)
        v = statevector(psi)
        E = real(dot(v, Hd * v))
        # A penalty state with the structure of psi
        M = normalize!(random_lftn(s, psi.graph, Dict(n => sitenode(psi, n) for n = 1 : N);
                                   linkdims = 2, qn = QN("Sz", 0)))
        Epen = E + 2.0 * abs2(dot(statevector(M), v))
        H = CouplingModel(os, s)
        # A CouplingModel with QNs is made dense for a dense network
        for Hx in (H, LFTNO(os, psi), Hq)
            @test worst_energy(StateEnvs(psi, Hx), E) < 1e-10
            @test worst_energy(StateEnvs(psi, Hx, [M]; weight = 2.0), Epen) < 1e-10
        end
        P = ShiftedTreeEnv(LFTNProjCouplingModel(psi, H), 0.7)
        @test worst_energy(StateEnvs(psi, P), E + 0.7) < 1e-10
        sysenv = StateEnvs(psi, P, [M]; weight = 2.0)
        @test sysenv.PH isa LFTNProjPenalty{<:ShiftedTreeEnv}
        @test worst_energy(sysenv, Epen + 0.7) < 1e-10
        # A penalty state with QNs for a dense network
        if !hasqns(psi)
            Mq = random_bttn(sq; linkdims = 2, qn = QN("Sz", 0))
            se = StateEnvs(psi, H, [Mq]; weight = 2.0)
            @test worst_energy(se, E + 2.0 * abs2(dot(statevector(Mq), v))) < 1e-10
        end
    end

    @testset "Environments of another network, updateH! and invalidation" begin
        Random.seed!(1234)
        pA = random_bttn(sq; linkdims = 4, qn = QN("Sz", 0))
        pB = random_bttn(sq; linkdims = 4, qn = QN("Sz", 0))
        vB = statevector(pB)
        EB = real(dot(vB, Hd * vB))
        # The environments of another state are not used
        seA = StateEnvs(pA, Hq)
        fullsweep!(seA, eig_solver, SweepData(); outputlevel = 0)
        move_center!(seA, orthocenter(pB))
        @test abs(center_energy(StateEnvs(pB, getenv(seA))) - EB) < 1e-10
        # ... also when its center is elsewhere; the environment itself does not change
        leaf = first(filter(n -> n != orthocenter(pB) && length(pB.graph[n]) == 1, pB.graph.nodes))
        move_center!(seA, leaf)
        P = getenv(seA)
        @test abs(center_energy(StateEnvs(pB, P)) - EB) < 1e-10
        @test P.tensors.center == leaf
        # The environment of a network with another structure is rejected
        pf = random_lftn(sq, fg, fs; linkdims = 4, qn = QN("Sz", 0))
        for P in (LFTNProjCouplingModel(pf, Hq), ProjLFTNO(pf, LFTNO(os, pf)),
                  LFTNProjPenalty(pf, LFTNProjCouplingModel(pf, Hq), [pf]; weight = 1.0))
            @test_throws ErrorException StateEnvs(pB, P)
        end
        # updateH!: twice the terms; another weight of the penalty states
        sysenv = StateEnvs(pB, Hq)
        updateH!(sysenv, CouplingModel(opstrings([(2c, o) for (c, o) in terms]), sq))
        @test worst_energy(sysenv, 2EB) < 1e-10
        @test_throws ErrorException updateH!(sysenv, LFTNO(os, pB))
        M = normalize!(random_bttn(sq; linkdims = 2, qn = QN("Sz", 0)))
        se2 = StateEnvs(pB, Hq, [M]; weight = 1.0)
        updateH!(se2, Hq, [M]; weight = 3.0)
        @test worst_energy(se2, EB + 3.0 * abs2(dot(statevector(M), vB))) < 1e-10
        # After a subspace expansion of a link, invalidate_env! keeps the energies right
        sysenv = StateEnvs(pB, Hq)
        for node in default_sweeppath(pB)
            nextnode = first(getgraph(pB)[node])
            position!(sysenv, node)
            subspace_expand!(sysenv.psi, node, nextnode, 4, 1e-2)
            # The expansion changes two tensors: the network has no orthogonality center
            @test orthocenter(sysenv.psi) == LFTNNode()
            sysenv.psi.orthocenter = nextnode
            invalidate_env!(sysenv.PH, LFTNLink(node, nextnode))
            move_center!(sysenv, node)
            v = statevector(sysenv.psi)
            @test abs(center_energy(sysenv) - real(dot(v, Hd * v)) / norm(v)^2) < 1e-10
        end
        # move_qnnode! inside a StateEnvs: the energy at the center does not change
        sysenv = StateEnvs(pB, Hq)
        move_center!(sysenv, (1, 2))
        e1 = center_energy(sysenv)
        target = first(setdiff([(2, 2), (1, 4)], [qnnode(sysenv.psi)]))
        move_qnnode!(sysenv, target)
        @test qnnode(sysenv.psi) == target && abs(center_energy(sysenv) - e1) < 1e-12
        sw = SweepData()
        fullsweep!(sysenv, eig_solver, sw; outputlevel = 0)
        v = statevector(sysenv.psi)
        @test abs(sw.energy[end] - real(dot(v, Hd * v))) < 1e-10
        # The types of the environments
        @test StateEnvs(pB, BTTNO(os, sq)).PH isa ProjLFTNO
        @test StateEnvs(pB, BTTNO(os, sq), [pB]; weight = 1.0).PH isa LFTNProjPenalty{ProjLFTNO}
        # The environment must be at the orthogonality center
        p = getpsi(sysenv)
        other = first(getgraph(p)[orthocenter(p)])
        orthogonalize!(p, other)
        @test_throws ErrorException product(sysenv.PH, p, p[other])
        # A dense term in the CouplingModel of a network with QNs
        Hmix = CouplingModel(os, sq)
        k = first(keys(Hmix.terms[1]))
        Hmix.terms[1][k] = removeqns(Hmix.terms[1][k])
        @test_throws ErrorException StateEnvs(pB, Hmix)
        # Other sites
        @test_throws ErrorException StateEnvs(pB, CouplingModel(os, siteinds("S=1/2", N)))
        @test_throws ErrorException StateEnvs(pB, Hq, [pB]; weight = 0.0)
    end

    @testset "Threaded loops over the terms" begin
        Random.seed!(1234)
        psi = random_bttn(sq; linkdims = 4, qn = QN("Sz", 0))
        v = statevector(psi)
        try
            using_threaded_loop(true)
            H = CouplingModel(os, sq; chunksize = 2)
            @test worst_energy(StateEnvs(psi, H), real(dot(v, Hd * v))) < 1e-10
            @test relerr(statevector(applyH(H, psi; maxdim = 256)), Hd * v) < 1e-10
            engine = TDVPEngine(psi, H)
            tdvpsweep!(engine, -0.05im; outputlevel = 0)
            @test abs(getenergy(engine) - real(dot(v, Hd * v))) < 1e-8
        finally
            using_threaded_loop(false)
        end
    end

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
        @test TNL._has_applyH(P)
        @test !TNL._has_applyH(ShiftedTreeEnv(LFTNProjCouplingModel(psi, Hq), 1.0))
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
    end

    @testset "Global Subspace Expansion" begin
        Random.seed!(1234)
        Hcm_d = CouplingModel(os, sd)
        for (psi, H) in ((random_bttn(sq; linkdims = 2, qn = QN("Sz", 0)), Hq),
                         (random_lftn(sd, fg, fs; linkdims = 1), Hcm_d))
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
            @test abs(entropy(copy(psi), link) - entropy_of(p)) < 1e-10
            @test abs(entropy(copy(psi), LFTNLink(link.second, link.first)) - entropy_of(p)) <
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
        S = entropy(copy(psi))
        @test length(S) == length(psi.graph.nodes) - 1
        link = first(keys(S))
        @test length(bond_spectrum(copy(psi))) == length(S)
        @test_throws ErrorException entropy(copy(psi), LFTNLink((1, 1), (3, 1)))
        @test_throws ErrorException entropy(copy(psi), LFTNLink((0, 1), (1, 1)))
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
        entropy(psi)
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
        P(; kw...) = DMRGParams(; kw...)
        p1 = P(maxdim = [8], nsweeps = [1], noise = 1e-3)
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
        @test_throws ErrorException dmrg1(psi0, Hq, p1; weight = 10.0, outputlevel = 0)
        @test_throws ErrorException tdvpsweep!(TDVPEngine(psi0, Hq), -0.1im; extension_maxdim = 8,
                                               outputlevel = 0)
        @test_throws ErrorException measure(psi0, [op("Sz", siteinds("S=1/2", 1)[1])])
        @test_logs (:warn, r"without noise") match_mode=:any dmrg1(psi0, Hq,
                                                                   P(maxdim = [16], nsweeps = [1]);
                                                                   outputlevel = 0)
        # The state given by the user and a copy taken with getpsi do not change
        sysenv = StateEnvs(psi0, Hq)
        t0 = copy(psi0[path[1]])
        dmrg!(sysenv, P(maxdim = [16], nsweeps = [2], noise = 1e-3); outputlevel = 0)
        @test norm(psi0[path[1]] - t0) == 0
        p1 = getpsi(sysenv)
        t1 = copy(p1[path[1]])
        dmrg!(sysenv, P(maxdim = [16], nsweeps = [2]); outputlevel = 0)
        @test norm(p1[path[1]] - t1) == 0
    end
end
