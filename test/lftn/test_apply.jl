include("common.jl")

# The whole network as one dense ITensor on the sites, without the dummy QN index. The QNs
# are removed first: contracting the whole network with QNs is very slow.
function network_tensor(psi)
    T = ITensor(1.0)
    for node in nodes_from_bfs(psi.graph, minimum(psi.graph.nodes))
        T *= removeqns(psi[node])
    end
    for q in filter(hastags("QN"), inds(T))
        T *= onehot(q => 1)
    end
    return T
end

# H|psi> on the whole tensor, with the MPO of `os`
function mpo_times(os, sites, T)
    W = MPO(os, sites)
    R = T
    for n = 1 : length(sites)
        R *= removeqns(W[n])
    end
    return noprime(R)
end

relerr(A, B) = norm(A - B) / norm(B)

function heisenberg_gate(s, ii, jj, dt)
    h = op("Sz", s, ii) * op("Sz", s, jj) + 0.5 * op("S+", s, ii) * op("S-", s, jj) +
        0.5 * op("S-", s, ii) * op("S+", s, jj)
    return exp(-im * dt * h)
end

@testset "apply" begin
    @testset "Gates: same as on the whole state" begin
        Random.seed!(1234)
        g, sn = binary_tree_graph(8; topsites = 1)
        for useqn in (true, false)
            s = siteinds("S=1/2", 9; conserve_qns = useqn)
            psi = random_lftn(s, g, sn; linkdims = 6, qn = QN("Sz", 1))
            T = network_tensor(psi)
            gates = [("one node", op("S-", s, 1) * op("S+", s, 2)),
                     ("far apart", heisenberg_gate(s, 2, 6, 0.3)),
                     ("three sites", op("S+", s, 1) * op("S-", s, 5) * op("Sz", s, 9) +
                                     op("Sz", s, 1) * op("Sz", s, 5) * op("Sz", s, 9)),
                     ("top site", op("Sz", s, 9) * op("Sz", s, 4)),
                     ("changes the QNs", op("S+", s, 7)),
                     ("changes the QNs, far", op("S+", s, 3) * op("S+", s, 8))]
            for (name, o) in gates
                phi = apply(o, psi; cutoff = 0.0)
                @test phi isa LFTN
                @test relerr(network_tensor(phi), noprime(removeqns(o) * T)) < 1e-12
                # On a node of the gate, or on the node of the QN index for a gate that
                # changes the QNs
                @test orthocenter(phi) in [sitenodes(phi, findsites(phi, o)); qnnode(phi)]
                if useqn
                    q = only(filter(hastags("QN"), inds(phi[qnnode(phi)])))
                    @test space(q)[1].first == QN("Sz", 1) + flux(o)
                end
            end
        end
    end

    @testset "Circuit, truncation, no orthogonality center" begin
        Random.seed!(1234)
        s = siteinds("S=1/2", 8; conserve_qns = true)
        psi = random_bttn(s; linkdims = 4, qn = QN("Sz", 0))
        gates = ITensor[heisenberg_gate(s, jj, jj + 1, 0.1) for jj = 1 : 7]
        append!(gates, ITensor[heisenberg_gate(s, jj, jj + 3, 0.1) for jj = 1 : 5])
        phi = apply(gates, psi; cutoff = 0.0)
        T = network_tensor(psi)
        for o in gates
            T = noprime(removeqns(o) * T)
        end
        @test phi isa BTTN
        @test eltype(phi[orthocenter(phi)]) <: Complex
        @test relerr(network_tensor(phi), T) < 1e-12
        @test abs(norm(phi) - 1) < 1e-12

        small = apply(gates, psi; maxdim = 3)
        @test maxlinkdim(small) <= 3
        @test abs(norm(apply(gates, psi; maxdim = 3, normalize = true)) - 1) < 1e-12

        psi.orthocenter = LFTNNode()
        @test relerr(network_tensor(apply(gates[1], psi; cutoff = 0.0)),
                     noprime(removeqns(gates[1]) * network_tensor(psi))) < 1e-12

        # A QN gate on a dense network
        dense = random_bttn(removeqns.(s); linkdims = 4)
        o = op("Sz", s, 1) * op("Sz", s, 6) + 0.5 * op("S+", s, 1) * op("S-", s, 6)
        @test relerr(network_tensor(apply(o, dense; cutoff = 0.0)),
                     noprime(removeqns(o) * network_tensor(dense))) < 1e-12
    end

    @testset "Operators: same as on the whole state" begin
        Random.seed!(1234)
        cases = [("S=1/2", fork_graph([3, 3, 3]), long_range(9), QN("Sz", 1), true),
                 ("S=1/2", fork_graph([3, 3, 3]), long_range(9), QN("Sz", 1), false),
                 ("S=1/2", binary_tree_graph(8; topsites = 1), long_range(9), QN("Sz", 1), true),
                 ("Fermion", star_graph([3, 3]; centersites = 2), complex_fermions(8),
                  QN(("Nf", 4, -1)), true)]
        for (sitetype, (g, sn), terms, qn, useqn) in cases
            N = length(sn)
            s = siteinds(sitetype, N; conserve_qns = useqn)
            psi = random_lftn(s, g, sn; linkdims = 6, qn = qn)
            os = opstrings(terms)
            H = LFTNO(os, psi)
            HT = mpo_times(os, s, network_tensor(psi))
            for alg in ("zipup", "naive")
                phi = apply(H, psi; alg = alg, cutoff = 0.0)
                @test phi isa LFTN
                @test relerr(network_tensor(phi), HT) < 1e-12
                @test maxlinkdim(apply(H, psi; alg = alg, maxdim = 5)) <= 5
            end
        end
    end

    @testset "Ground state: H|psi> = E|psi>" begin
        Random.seed!(1234)
        N = 10
        s = siteinds("S=1/2", N; conserve_qns = true)
        os = opstrings(long_range(N))
        psi0 = random_bttn(s; linkdims = 4, qn = QN("Sz", 0))
        H = BTTNO(os, psi0)
        en, psi = ground_state(psi0, H)
        for alg in ("zipup", "naive")
            phi = apply(H, psi; alg = alg, maxdim = 64, cutoff = 1e-14)
            @test phi isa BTTN
            @test abs(inner(psi, phi) - en) < 1e-8
            # Variance <H^2> - <H>^2
            @test abs(norm(phi)^2 - en^2) < 1e-6
        end
    end

    @testset "Overlaps and norms" begin
        Random.seed!(1234)
        g, sn = fork_graph([3, 3, 3])
        s = siteinds("S=1/2", 9; conserve_qns = true)
        psi = random_lftn(s, g, sn; linkdims = 4, qn = QN("Sz", 1))
        chi = random_lftn(s, g, sn; linkdims = 4, qn = QN("Sz", 1))
        other = random_lftn(s, g, sn; linkdims = 4, qn = QN("Sz", 3))
        @test abs(inner(psi, psi) - 1) < 1e-12
        @test abs(inner(chi, psi) - conj(inner(psi, chi))) < 1e-12
        @test abs(inner(chi, psi) - dot(Array(network_tensor(chi), removeqns.(s)...),
                                        Array(network_tensor(psi), removeqns.(s)...))) < 1e-12
        @test inner(other, psi) == 0
        phi = apply(op("S+", s, 4), psi)
        @test abs(inner(other, phi) - dot(Array(network_tensor(other), removeqns.(s)...),
                                          Array(network_tensor(phi), removeqns.(s)...))) < 1e-12
        phi.orthocenter = LFTNNode()
        @test abs(norm(phi) - norm(network_tensor(phi))) < 1e-12
    end

    @testset "Errors" begin
        Random.seed!(1234)
        s = siteinds("S=1/2", 8; conserve_qns = true)
        psi = random_bttn(s; linkdims = 4, qn = QN("Sz", 0))
        t = siteinds("S=1/2", 8; conserve_qns = true)
        @test_throws ErrorException apply(op("Sz", t, 1), psi)
        @test_throws ErrorException apply(op("Sz", s, 1) * delta(t[1], dag(t[1]')), psi)
        @test_throws ErrorException apply(op("Sz", s, 1) * onehot(dag(s[2]) => 1), psi)
        H = BTTNO(opstrings(long_range(8)), psi)
        g, sn = fork_graph([4, 4])
        @test_throws ErrorException apply(H, random_lftn(s, g, sn; linkdims = 4,
                                                         qn = QN("Sz", 0)))
        @test_throws ErrorException apply(H, psi; alg = "fit")
        @test_throws ErrorException inner(psi, random_lftn(s, g, sn; linkdims = 4,
                                                           qn = QN("Sz", 0)))
    end
end
