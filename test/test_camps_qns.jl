# CAMPS (experimental) with QNs: "S=1/2" sites conserving Sz or its parity, and "Qubit"
# sites conserving their number or its parity. Circuits, operators, measurements, `apply`,
# `inner`, disentangling, CA-DMRG and the TDVP engine, against the same quantities without
# QNs, exact diagonalization and exact time evolution.

include("helpers.jl")

#################################################################################

@testset "CAMPS: conserved Sz or its parity ($sitetype, $kw)" for
    (sitetype, kw, mode, state) in (("S=1/2", (; conserve_sz = true), :u1, ["Up", "Dn"]),
                                    ("S=1/2", (; conserve_szparity = true), :parity, ["Up", "Dn"]),
                                    ("Qubit", (; conserve_number = true), :u1, ["0", "1"]),
                                    ("Qubit", (; conserve_parity = true), :parity, ["0", "1"]))

    Random.seed!(7)
    N = 8
    s = siteinds(sitetype, N; kw...)
    neel = [state[mod1(n, 2)] for n = 1 : N]
    @test TNL._clifford_check_sites(s, "t") == mode
    # A circuit of gates that conserve the QNs (and products of them)
    names = TNL._clifford_class_table(mode)
    C = CliffordCircuit()
    for _ = 1 : 30
        push!(C, rand(1 : N - 1) => join(rand(names, rand(1 : 2)), " * "))
    end
    psi = random_mps(ComplexF64, s, neel; linkdims = 3)
    phi = frame(C, psi)
    @test hasqns(phi[1]) && abs(abs(inner(dense(phi), frame(C, dense(psi)))) - 1) < 1e-10
    @test_throws ErrorException ITensors.ops(CliffordCircuit([1], ["CX12"]), s)

    # Operators and measurements
    os = OpStrings() + (0.7, "Sz" => 1, "Sz" => 2) + (0.5, "S+" => 2, "S-" => 6) +
        (0.5, "S-" => 2, "S+" => 6)
    @test abs(inner(phi', clifford_rotate(C, os, s), phi) - inner(psi', MPO(os, s), psi)) < 1e-10
    @test abs(inner(phi', clifford_rotate(C, os, Index[s...]), phi) -
              inner(psi', MPO(os, s), psi)) < 1e-10
    @test norm(measure(C, phi, "Sz") - measure(psi, "Sz")) < 1e-10
    @test abs(measure(C, phi, ["S+" => 2, "S-" => 5]) - measure(psi, ["S+" => 2, "S-" => 5])) < 1e-10
    @test abs(measure(C, phi, os) - inner(psi', MPO(os, s), psi) / inner(psi, psi)) < 1e-10
    @test abs(measure(C, phi, "Sx", 3)) < 1e-12             # changes the QNs
    same(a, b) = norm(dense(a) - dense(b)) < 1e-9 * norm(b)
    @test same(apply(OpStrings() + (1.0, "S+" => 3), C, phi), frame(C, apply(op("S+", s[3]), psi)))
    @test same(apply(op("S-", s[4]), C, phi), frame(C, apply(op("S-", s[4]), psi)))
    mode == :parity && @test same(apply(OpStrings() + (1.0, "X" => 3), C, phi),
                                  frame(C, apply(op("X", s[3]), psi)))
    Cb = append!(copy(C), CliffordCircuit([2, 5], [names[end], names[2]]))
    psib = random_mps(ComplexF64, s, neel; linkdims = 3)
    @test abs(inner(phi, C, frame(Cb, psib), Cb) - inner(psi, psib)) < 1e-10

    # Objects with and without QNs are not mixed
    sd = removeqns.(s)
    @test_throws "Only some of the sites have QNs" ITensors.ops(C, Index[s[1 : 4]..., sd[5 : N]...])
    @test_throws "Only one of the gate and the MPS has QNs" apply(op("Sz", sd[3]), C, phi)
    @test_throws "Only one of the gate and the MPS has QNs" apply(op("Sz", s[3]), C, dense(phi))
    @test_throws "Only one of the two MPS has QNs" inner(phi, C, dense(phi), C)

    # Disentangling, CA-DMRG and time evolution
    terms = heisenberg(N; J2 = 0.3)
    hos = opstrings(terms)
    e, v = exact_lowest(terms, sd)
    psi0 = random_mps(s, neel; linkdims = 4)
    E, phi0, C0 = clifford_dmrg(psi0, hos, dmrg_params(); outputlevel = 0)
    @test abs(E - e[1]) < ETOL && hasqns(phi0[2])
    @test all(g -> g in names, C0.gates)
    @test abs(measure(Float64, C0, phi0, hos) - e[1]) < ETOL
    _, psig = dmrg2(psi0, MPO(hos, s), dmrg_params(); outputlevel = 0)
    phig, Cg = clifford_disentangle(psig; outputlevel = 0)
    @test all(g -> g in names, Cg.gates) && abs(abs(inner(frame(Cg, psig), phig)) - 1) < 1e-10

    Hd = exact_matrix(terms, sd)
    # From an entangled state: two-site TDVP from a product state has a projection error
    psit0 = random_mps(ComplexF64, s, neel; linkdims = 4)
    v0 = statevector(psit0)
    dt, nsteps = 0.05, 6
    vt = exp(-im * nsteps * dt * Hd) * v0
    ce = CliffordTDVPEngine(psit0, hos)
    for step = 1 : nsteps
        tdvpsweep!(ce, -im * dt; nsite = 2, maxdim = 64, cutoff = 1e-14, outputlevel = 0)
        step == 3 && clifford_disentangle!(ce; outputlevel = 0)
    end
    @test all(g -> g in names, getcircuit(ce).gates)
    for j in (1, 4)
        @test abs(measure(Float64, ce, "Sz", j) - real(expectation(vt, [(1.0, [("Sz", j)])], sd))) < 1e-6
    end
end
