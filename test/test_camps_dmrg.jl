# CAMPS (experimental): Clifford-augmented DMRG without QNs, against exact diagonalization
# and two-site DMRG of the state itself.

include("helpers.jl")

#################################################################################

@testset "CAMPS: CA-DMRG" begin
    Random.seed!(5)
    N = 8
    s = siteinds("S=1/2", N)
    sd = removeqns.(s)
    terms = heisenberg(N; J2 = 0.3)
    os = opstrings(terms)
    e, v = exact_lowest(terms, sd; nev = 2)
    psi0 = random_mps(s; linkdims = 4)
    _, psiref = dmrg2(psi0, MPO(os, s), dmrg_params(); outputlevel = 0)
    @test fidelity(statevector(psiref), v[:, 1]) > 1 - 1e-8

    # The ground state: φ = C ψ_0
    psi0_before = copy(psi0)
    E, phi, C = clifford_dmrg(psi0, os, dmrg_params(); outputlevel = 0)
    @test all(n -> psi0[n] === psi0_before[n], 1 : N)          # `psi0` is not changed
    @test abs(E - e[1]) < ETOL
    @test length(C) > 0
    @test abs(abs(inner(frame(C, psiref), phi)) - 1) < 1e-8
    @test abs(measure(Float64, C, phi, os) - e[1]) < ETOL
    # The first excited state with the rotated Hamiltonian, in the same frame
    E1, _ = dmrg2(random_mps(s; linkdims = 4), clifford_rotate(C, os, s), [phi],
                  dmrg_params(); weight = 10.0, outputlevel = 0)
    @test abs(E1 - e[2]) < ETOL
    # Continued from (φ, C), with other options
    C_before = copy(C)
    E2, phi2, C2 = clifford_dmrg(phi, C, os, dmrg_params(); outputlevel = 0,
                                 criterion = "renyi2", entanglement_rtol = 0.0,
                                 mpo_growth_abs = 0, mpo_growth_rel = 0.0)
    @test C == C_before && TNL._clifford_isprefix(C, C2)
    @test abs(E2 - e[1]) < ETOL && abs(abs(inner(frame(C2, psiref), phi2)) - 1) < 1e-8
    # Without gates (never started), the same as `dmrg2`
    E3, phi3, C3 = clifford_dmrg(psi0, os, dmrg_params(); outputlevel = 0,
                                 clifford_startdim = 1000)
    @test isempty(C3) && abs(abs(inner(phi3, psiref)) - 1) < 1e-8
    # The output
    out = printed(() -> clifford_dmrg(psi0, os, dmrg_params(); outputlevel = 1))
    @test occursin("Clifford=on", out) && occursin("MPOMaxLinkDim", out)
    # A long given circuit makes the MPO exceed the limit: no rebuild without new gates
    Cl = random_circuit(N, 60)
    @test maxlinkdim(clifford_rotate(Cl, os, s)) > maxlinkdim(MPO(os, s))
    out = printed(() -> clifford_dmrg(frame(Cl, psiref), Cl, os, dmrg_params();
                                      outputlevel = 1, clifford_startdim = 1000,
                                      mpo_growth_abs = 0, mpo_growth_rel = 0.0))
    @test occursin("Clifford=off", out) && !occursin("MPO rebuilt", out)

    # A stabilizer ground state needs no entanglement
    E, phi, C = clifford_dmrg(psi0, cluster(N), dmrg_params(); outputlevel = 0)
    @test abs(E + N) < ETOL && maxlinkdim(phi) == 1

    # The fields of the solver have definite types
    @test all(isconcretetype, fieldtypes(TNL._CliffordDMRGSolver{Index{Int}}))

    @test_throws ErrorException clifford_dmrg(psi0, os, dmrg_params(); foo = 1)
    @test_throws ErrorException clifford_dmrg(psi0, os, dmrg_params(); maxdim = 4)
    @test_throws "ground state only" clifford_dmrg(psi0, os, dmrg_params(); weight = 1.0)
    @test_throws ErrorException clifford_dmrg(psi0, os, dmrg_params(); entropy_err_goal = 1e-4)
    @test_throws ErrorException clifford_dmrg(psi0, os, dmrg_params(); time_step = 0.1)
    @test_throws ErrorException clifford_dmrg(psi0, os, dmrg_params(); extendat = 2)
    @test_throws ErrorException clifford_dmrg(psi0, os, dmrg_params(); extension_maxdim = 2)
    @test_throws ErrorException clifford_dmrg(psi0, os, dmrg_params(); criterion = "x")
    @test_throws ErrorException clifford_dmrg(psi0, os, dmrg_params(); entanglement_rtol = -1.0)
    @test_throws ErrorException clifford_dmrg(psi0, os, dmrg_params(); mpo_growth_abs = -1)
    @test_throws ErrorException clifford_dmrg(psi0, CliffordCircuit([N], ["CZ"]), os,
                                              dmrg_params())
end
