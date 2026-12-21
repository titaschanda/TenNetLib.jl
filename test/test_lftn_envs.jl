# Loop-free networks: environments at every center, environments of another network,
# updateH!, invalidation and threaded loops, against the exact energies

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

@testset "Loop-free networks: environments" begin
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
end
