# Loop-free networks: ground states of spinless fermions with complex hopping, with DMRG,
# against exact diagonalization in the sector of the network

include("helpers.jl")

@testset "Loop-free networks: ground states of fermions" begin

    @testset "Ground states (complex fermions, qn = $qn)" for qn in (true, false)
        N = 8
        terms = complex_fermions(N)
        qnval = QN(("Nf", 4, -1))
        sector = [("N", 4.0)]

        Random.seed!(1234)
        s = siteinds("Fermion", N; conserve_qns = qn)
        sd = removeqns.(s)
        e, v = exact_lowest(terms, sd; sector = qn ? sector : [], nev = 2)
        en, psi = ground_state(random_bttn(s; linkdims = 4, qn = qnval), coupling_model(terms, s))
        @test abs(en - e[1]) < ETOL
        @test isreal(en)
        @test orthocenter(psi) in getgraph(psi).nodes
        # The same state, if the ground state is not degenerate
        @test e[2] - e[1] <= 1e-6 || fidelity(statevector(psi), v[:, 1]) > 1 - 1e-6
        # The same with the operator as a BTTNO
        if qn
            en, _ = ground_state(random_bttn(s; linkdims = 4, qn = qnval),
                                 BTTNO(opstrings(terms), s))
            @test abs(en - e[1]) < ETOL
        end
    end

end
