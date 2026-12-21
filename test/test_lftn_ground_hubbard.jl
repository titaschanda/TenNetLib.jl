# Loop-free networks: ground states of the Hubbard and Bose-Hubbard chains, with DMRG, against
# exact diagonalization in the sector of the network

include("helpers.jl")

@testset "Loop-free networks: ground states of Hubbard models" begin

    @testset "Ground states ($name, qn = $qn)" for (name, sitetype, N, terms, qnval, sector, sitekw) in
        (("Hubbard", "Electron", 5, hubbard(5), QN(("Nf", 5, -1), ("Sz", 1)),
          [("Ntot", 5.0), ("Sz", 0.5)], (;)),
         ("Bose-Hubbard", "Boson", 5, bose_hubbard(5), QN("Number", 5), [("N", 5.0)],
          (; dim = 3))), qn in (true, false)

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

end
