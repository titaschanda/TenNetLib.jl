include("common.jl")

# Three lowest levels with penalty states, against exact diagonalisation
@testset "Excited states" begin
    N = 8
    terms = heisenberg(N; J2 = 0.2)
    sd = siteinds("S=1/2", N)
    for useqn in (true, false)
        Random.seed!(1234)
        s = siteinds("S=1/2", N; conserve_qns = useqn)
        H = coupling_model(terms, s)
        e_ed, _ = ed_lowest(terms, sd; sector = useqn ? [("Sz", 0.0)] : [], nev = 3)
        energies = Float64[]
        states = AbstractLFTN[]
        for k = 1 : 3
            psi0 = random_bttn(s; linkdims = 4, qn = QN("Sz", 0))
            en, psi = k == 1 ? ground_state(psi0, H) :
                dmrg1(psi0, H, states, test_params(); weight = 10.0, outputlevel = 0)
            push!(energies, en)
            push!(states, psi)
        end
        @test maximum(abs.(energies - e_ed)) < 1e-7
    end
end
