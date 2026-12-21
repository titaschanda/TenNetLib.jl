# Loop-free networks: ground states of spins with DMRG, against exact diagonalization in the
# sector of the network

include("helpers.jl")

@testset "Loop-free networks: ground states of spins" begin

    @testset "Ground states ($name, qn = $qn)" for (name, sitetype, N, terms, qnval, sector, sitekw) in
        (("Heisenberg S=1/2", "S=1/2", 8, heisenberg(8), QN("Sz", 0), [("Sz", 0.0)], (;)),
         ("Heisenberg S=1", "S=1", 6, heisenberg(6), QN("Sz", 0), [("Sz", 0.0)], (;))), qn in (true, false)

        Random.seed!(1234)
        s = siteinds(sitetype, N; conserve_qns = qn, sitekw...)
        sd = removeqns.(s)
        e, v = exact_lowest(terms, sd; sector = qn ? sector : [], nev = 2)
        en, psi = ground_state(random_bttn(s; linkdims = 4, qn = qnval), coupling_model(terms, s))
        @test abs(en - e[1]) < ETOL
        @test isreal(en)
        @test orthocenter(psi) in getgraph(psi).nodes
        # The same state, if the ground state is not degenerate
        @test e[2] - e[1] <= 1e-6 || fidelity(statevector(psi), v[:, 1]) > 1 - 1e-6
    end

    @testset "Other sectors and models" begin
        Random.seed!(1234)
        # An odd number of sites, in the sector 2Sz = 3
        s = siteinds("S=1/2", 7; conserve_qns = true)
        e, _ = exact_lowest(heisenberg(7), removeqns.(s); sector = [("Sz", 1.5)])
        en, _ = ground_state(random_bttn(s; linkdims = 4, qn = QN("Sz", 3)),
                             coupling_model(heisenberg(7), s))
        @test abs(en - e[1]) < ETOL
        # Long-range couplings with an LFTNO on a network with a site on the top node
        N = 9
        g, sn = binary_tree_graph(8; topsites = 1)
        s = siteinds("S=1/2", N; conserve_qns = true)
        e, _ = exact_lowest(long_range(N), removeqns.(s); sector = [("Sz", 0.5)])
        psi0 = random_lftn(s, g, sn; linkdims = 4, qn = QN("Sz", 1))
        en, psi = ground_state(psi0, LFTNO(opstrings(long_range(N)), s, g, sn))
        @test abs(en - e[1]) < ETOL
        @test psi isa LFTN
        # Transverse-field Ising chain: no QNs at all
        s = siteinds("S=1/2", 9)
        e, _ = exact_lowest(ising(9), s)
        en, _ = ground_state(random_bttn(s; linkdims = 4), coupling_model(ising(9), s))
        @test abs(en - e[1]) < ETOL
    end

end
