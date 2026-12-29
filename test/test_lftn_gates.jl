# Loop-free networks: gates, against the exact state vectors

include("helpers.jl")

function heisenberg_gate(s, ii, jj, dt)
    h = op("Sz", s, ii) * op("Sz", s, jj) + 0.5 * op("S+", s, ii) * op("S-", s, jj) +
        0.5 * op("S-", s, ii) * op("S+", s, jj)
    return exp(-im * dt * h)
end

# A gate on the state vector `v` of the sites `sd`
function apply_exact(o::ITensor, v::Vector, sd::Vector{<:Index})::Vector
    C = combiner(sd...)
    X = noprime(removeqns(o) * (itensor(v, combinedind(C)) * dag(C)))
    return Vector(array(X * C, combinedind(C)))
end

@testset "Loop-free networks: gates" begin

    @testset "Gate splitting cutoff (qn = $qn)" for qn in (true, false)
        Random.seed!(1234)
        s = siteinds("S=1/2", 4; conserve_qns = qn)
        psi = random_bttn(s; linkdims = 4, qn = QN("Sz", 0))
        v = statevector(psi)
        o = op("Id", s, 1) * op("Id", s, 4) + 1e-9im * op("Z", s, 1) * op("Z", s, 4)
        exact = apply_exact(o, v, removeqns.(s))
        @test norm(statevector(apply(o, psi; cutoff = 0)) - exact) < 1e-12
        @test norm(statevector(apply(o, psi; cutoff = 1e-22)) - exact) < 1e-12
        @test norm(statevector(apply(o, psi; cutoff = 1e-12)) - v) < 1e-12
        phi = apply(o, psi; cutoff = 1e-12, gate_cutoff = 0.0)
        @test norm(statevector(phi) - exact) < 1e-12
        phi = apply([o], psi; cutoff = 0.0, gate_cutoff = 1e-12)
        @test norm(statevector(phi) - v) < 1e-12
        @test_throws ErrorException apply(o, psi; gate_cutoff = -1.0)
    end

    @testset "Gates (qn = $qn)" for qn in (true, false)
        Random.seed!(1234)
        g, sn = binary_tree_graph(8; topsites = 1)
        s = siteinds("S=1/2", 9; conserve_qns = qn)
        sd = removeqns.(s)
        psi = random_lftn(s, g, sn; linkdims = 6, qn = QN("Sz", 1))
        v = statevector(psi)
        gates = [op("S-", s, 1) * op("S+", s, 2),
                 heisenberg_gate(s, 2, 6, 0.3),
                 op("S+", s, 1) * op("S-", s, 5) * op("Sz", s, 9) +
                 op("Sz", s, 1) * op("Sz", s, 5) * op("Sz", s, 9),
                 op("Sz", s, 9) * op("Sz", s, 4),
                 op("S+", s, 7),
                 op("S+", s, 3) * op("S+", s, 8)]
        for o in gates
            phi = apply(o, psi; cutoff = 0.0)
            @test phi isa LFTN
            @test relerr(statevector(phi), apply_exact(o, v, sd)) < 1e-12
            # On a node of the gate, or on the node of the QN index for a gate that changes
            # the QNs
            @test orthocenter(phi) in [sitenodes(phi, findsites(phi, o)); qnnode(phi)]
            qn && @test TNL._global_qn(phi) == QN("Sz", 1) + flux(o)
        end
        # A circuit, with and without truncation
        b = random_bttn(siteinds("S=1/2", 8; conserve_qns = qn); linkdims = 4, qn = QN("Sz", 0))
        sb = siteinds(b)
        circuit = ITensor[heisenberg_gate(sb, jj, jj + 1, 0.1) for jj = 1 : 7]
        append!(circuit, ITensor[heisenberg_gate(sb, jj, jj + 3, 0.1) for jj = 1 : 5])
        vb = statevector(b)
        for o in circuit
            vb = apply_exact(o, vb, removeqns.(sb))
        end
        phi = apply(circuit, b; cutoff = 0.0)
        @test phi isa BTTN && eltype(phi[orthocenter(phi)]) <: Complex
        @test relerr(statevector(phi), vb) < 1e-12
        @test maxlinkdim(apply(circuit, b; maxdim = 3)) <= 3
        @test abs(norm(apply(circuit, b; maxdim = 3, normalize = true)) - 1) < 1e-12
        # Without an orthogonality center
        p = copy(psi)
        p.orthocenter = LFTNNode()
        @test relerr(statevector(apply(gates[2], p; cutoff = 0.0)),
                     apply_exact(gates[2], v, sd)) < 1e-12
    end

    @testset "Gates: QNs" begin
        Random.seed!(1234)
        s = siteinds("S=1/2", 8; conserve_qns = true)
        # A gate with QNs on a network without QNs, and the other way round, raise an error
        dense = random_bttn(removeqns.(s); linkdims = 4)
        o = op("Sz", s, 1) * op("Sz", s, 6) + 0.5 * op("S+", s, 1) * op("S-", s, 6)
        @test_throws "Only one of the network and the gate has QNs" apply(o, dense)
        # A gate that changes the sector, with the dummy QN index pointing out
        psi = random_bttn(s; linkdims = 4, qn = QN("Sz", 2))
        q = only(filter(hastags("QN"), inds(psi[qnnode(psi)])))
        pout = copy(psi)
        pout.tensors[qnnode(psi)] = psi[qnnode(psi)] * combiner(q; dir = ITensors.Out, tags = "QN")
        @test TNL._global_qn(pout) == QN("Sz", 2)
        @test abs(inner(pout, psi) - 1) < 1e-10 && abs(inner(psi, pout) - 1) < 1e-10
        H = BTTNO(opstrings(heisenberg(8)), s)
        @test abs(inner(pout, H, psi) - inner(psi, H, psi)) < 1e-10
        b = apply(op("S+", s, 3), pout)
        @test all(n -> flux(b[n]) == QN("Sz", 0), b.graph.nodes)
        @test TNL._global_qn(b) == QN("Sz", 4)
        @test norm(statevector(b) - statevector(apply(op("S+", s, 3), psi))) < 1e-10
        # Errors: other sites, an index that is not a site, a gate without QNs
        t = siteinds("S=1/2", 8; conserve_qns = true)
        @test_throws ErrorException apply(op("Sz", t, 1), psi)
        @test_throws ErrorException apply(op("Sz", s, 1) * delta(t[1], dag(t[1]')), psi)
        @test_throws ErrorException apply(op("Sz", s, 1) * onehot(dag(s[2]) => 1), psi)
        @test_throws "Only one of the network and the gate has QNs" apply(
            op("Sz", removeqns.(s), 1), psi)
    end

end
