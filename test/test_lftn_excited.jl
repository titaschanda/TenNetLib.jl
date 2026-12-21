# Loop-free networks: excited states with penalty states, against exact diagonalization

include("helpers.jl")

@testset "Loop-free networks: excited states" begin

    @testset "Excited states (qn = $qn, $form)" for (qn, form) in
        ((true, "CouplingModel"), (false, "CouplingModel"), (true, "LFTNO"))

        Random.seed!(1234)
        N = 8
        # A field on one site splits the multiplets, so that the levels are not degenerate
        terms = heisenberg_field(N)
        s = siteinds("S=1/2", N; conserve_qns = qn)
        e, _ = exact_lowest(terms, removeqns.(s); sector = qn ? [("Sz", 0.0)] : [], nev = 4)
        @test minimum(diff(e)) > 1e-3
        H = form == "LFTNO" ? BTTNO(opstrings(terms), s) : coupling_model(terms, s)
        states = AbstractLFTN[]
        for k = 1 : 3
            psi0 = random_bttn(s; linkdims = 4, qn = QN("Sz", 0))
            en, psi = k == 1 ? ground_state(psi0, H) :
                dmrg1(psi0, H, states, dmrg_params(); weight = 10.0, outputlevel = 0)
            @test abs(en - e[k]) < 1e-7
            push!(states, psi)
        end
    end

end
