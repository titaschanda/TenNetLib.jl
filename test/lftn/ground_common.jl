include("common.jl")

# Ground-state energies against exact diagonalisation. A QN-conserving network is compared
# with the lowest level in its sector, a dense one with the lowest level overall.
function check_ground(sitetype::String, N::Int, terms, qn::QN, sector; sitekw...)
    Random.seed!(1234)
    for useqn in (true, false)
        s = siteinds(sitetype, N; conserve_qns = useqn, sitekw...)
        sd = siteinds(sitetype, N; sitekw...)
        e_ed, _ = ed_lowest(terms, sd; sector = useqn ? sector : [])
        psi0 = random_bttn(s; linkdims = 4, qn = useqn ? qn : QN())
        en, psi = ground_state(psi0, coupling_model(terms, s))
        @test abs(en - e_ed[1]) < ETOL
        @test isreal(en)
        @test orthocenter(psi) in getgraph(psi).nodes
    end
end

