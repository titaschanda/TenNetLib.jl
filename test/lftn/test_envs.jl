include("common.jl")

# A user-defined environment: wraps the inbuilt one and counts the products
mutable struct CountingEnv <: AbstractLFTNProjEnv
    PH::LFTNProjCouplingModel
    count::Int
end
Base.copy(env::CountingEnv) = CountingEnv(copy(env.PH), env.count)
TenNetLib.position!(env::CountingEnv, psi::AbstractLFTN, node::LFTNNode) =
    (position!(env.PH, psi, node); env)
TenNetLib.invalidate_env!(env::CountingEnv, link::LFTNLink) = (invalidate_env!(env.PH, link); env)
TenNetLib.invalidate_env!(env::CountingEnv) = (invalidate_env!(env.PH); env)
function TenNetLib.product(env::CountingEnv, psi::AbstractLFTN, v::ITensor)
    env.count += 1
    return product(env.PH, psi, v)
end

@testset "Environments" begin
    Random.seed!(1234)
    N = 8
    terms = heisenberg(N; J2 = 0.2)
    sd = siteinds("S=1/2", N)
    e_ed, _ = ed_lowest(terms, sd; sector = [("Sz", 0.0)], nev = 2)
    s = siteinds("S=1/2", N; conserve_qns = true)
    H = coupling_model(terms, s)

    @testset "User-defined environment, also with penalty states" begin
        psi0 = random_bttn(s; linkdims = 4, qn = QN("Sz", 0))
        env = CountingEnv(LFTNProjCouplingModel(psi0, H), 0)
        sysenv = StateEnvs(psi0, env)
        sw = dmrg!(sysenv, test_params(); outputlevel = 0)
        @test abs(sw.energy[end] - e_ed[1]) < ETOL
        @test sysenv.PH.count > 0
        psi_gr = getpsi(sysenv)

        psi1 = random_bttn(s; linkdims = 4, qn = QN("Sz", 0))
        sysenv1 = StateEnvs(psi1, CountingEnv(LFTNProjCouplingModel(psi1, H), 0), [psi_gr];
                            weight = 10.0)
        @test sysenv1.PH isa LFTNProjPenalty{CountingEnv}
        sw1 = dmrg!(sysenv1, test_params(); outputlevel = 0)
        @test abs(sw1.energy[end] - e_ed[2]) < 1e-7
    end

    @testset "QNs of the network and the CouplingModel" begin
        # A dense term in the CouplingModel of a network with QNs
        Hmix = coupling_model(terms, s)
        k = first(keys(Hmix.terms[1]))
        Hmix.terms[1][k] = removeqns(Hmix.terms[1][k])
        psi0 = random_bttn(s; linkdims = 4, qn = QN("Sz", 0))
        @test_throws ErrorException StateEnvs(psi0, Hmix)
        # A dense network with a CouplingModel that has QNs: the QNs are removed once
        psid = random_bttn(removeqns.(s); linkdims = 4)
        en, _ = dmrg1(psid, H, test_params(); outputlevel = 0)
        e_all, _ = ed_lowest(terms, sd)
        @test abs(en - e_all[1]) < ETOL
    end

    @testset "Environments after subspace expansion and invalidation" begin
        psi0 = random_bttn(s; linkdims = 4, qn = QN("Sz", 0))
        _, psi = dmrg1(psi0, H, test_params(); outputlevel = 0)
        sysenv = StateEnvs(psi, H)
        energy_at(se, node) = (phi = se.psi[node];
                               real(scalar(dag(phi) * product(se, phi))) / norm(phi)^2)
        for node in default_sweeppath(psi)
            nextnode = first(getgraph(psi)[node])
            position!(sysenv, node)
            subspace_expand!(sysenv.psi, node, nextnode, 4, 1e-2)
            # The expansion changes two tensors: the network has no orthogonality center
            @test orthocenter(sysenv.psi) == LFTNNode()
            sysenv.psi.orthocenter = nextnode
            invalidate_env!(sysenv.PH, LFTNLink(node, nextnode))
            move_center!(sysenv, node)
            # The same energy as with environments computed from scratch
            fresh = StateEnvs(getpsi(sysenv), H)
            @test abs(energy_at(sysenv, node) - energy_at(fresh, node)) < 1e-10
        end
        # The environment must be at the orthogonality center
        p = getpsi(sysenv)
        other = first(getgraph(p)[orthocenter(p)])
        orthogonalize!(p, other)
        @test_throws ErrorException product(sysenv.PH, p, p[other])
    end

    @testset "Nodes (0, n) are reserved for the sites" begin
        g = graph_from_edges([((0, 1), (1, 1))])
        @test_throws ErrorException random_lftn(s, g, Dict(jj => (jj <= 4 ? (0, 1) : (1, 1)) for jj = 1 : N);
                                                linkdims = 4, qn = QN("Sz", 0))
    end
end
