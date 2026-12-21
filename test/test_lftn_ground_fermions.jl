# Loop-free networks: ground states of spinless fermions with complex hopping, with DMRG,
# against exact diagonalization in the sector of the network

include("helpers.jl")

@testset "Loop-free networks: ground states of fermions" begin

    @testset "Ground states ($name, qn = $qn)" for (name, sitetype, N, terms, qnval, sector, sitekw) in
        (("complex fermions", "Fermion", 8, complex_fermions(8), QN(("Nf", 4, -1)),
          [("N", 4.0)], (;)),), qn in (true, false)

        Random.seed!(1234)
        s = siteinds(sitetype, N; conserve_qns = qn, sitekw...)
        sd = removeqns.(s)
        e, v = exact_lowest(terms, sd; sector = qn ? sector : [], nev = 2)
        en, psi = ground_state(random_bttn(s; linkdims = 4, qn = qnval), coupling_model(terms, s))
        @test abs(en - e[1]) < ETOL
        @test isreal(en)
        @test orthocenter(psi) in getgraph(psi).nodes
        # The same state, if the ground state is not degenerate
        e[2] - e[1] > 1e-6 && @test fidelity(statevector(psi), v[:, 1]) > 1 - 1e-6
        # The same with the operator as a BTTNO
        if qn
            en, _ = ground_state(random_bttn(s; linkdims = 4, qn = qnval),
                                 BTTNO(opstrings(terms), s))
            @test abs(en - e[1]) < ETOL
        end
    end

end
