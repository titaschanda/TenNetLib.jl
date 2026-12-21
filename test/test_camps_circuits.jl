# CAMPS (experimental): Clifford circuits, disentangling, rotated operators, measurements,
# operators applied in a frame and overlaps across frames, without QNs. Checked against the
# gates of ITensors and the same quantities computed on the state `|Ψ> = C^† |φ>` itself
# (`apply(C, psi)` gives `φ`).

include("helpers.jl")

#################################################################################

@testset "CAMPS: CliffordCircuit" begin
    c = CliffordCircuit([1, 3, 2], ["CX12*H1", " CZ ", "CX12 * CX21 * CZ"])
    @test c.gates == ["CX12 * H1", "CZ", "CX12 * CX21 * CZ"]
    @test c.gates[1] === TNL._clifford_class_names[8]           # class names are shared
    d = CliffordCircuit()
    push!(d, 1 => "CX12*H1")
    push!(d, 3 => "CZ")
    push!(d, 2 => "CX12 * CX21 * CZ")
    @test c == d && length(c) == 3 && !isempty(c) && c[2] == (3 => "CZ")
    @test collect(c) == [1 => "CX12 * H1", 3 => "CZ", 2 => "CX12 * CX21 * CZ"]
    e = copy(c)
    push!(e, 1 => "SWAP")
    @test length(c) == 3 && length(append!(copy(c), e)) == 7
    @test occursin("3 gates", sprint(show, c))
    @test concrete_fields(c)
    @test_throws ErrorException CliffordCircuit([1, 2], ["CZ"])
    @test_throws ErrorException CliffordCircuit([0], ["CZ"])
    @test_throws ErrorException push!(CliffordCircuit(), 1 => "CZ * FOO")

    # The gates are those of ITensors (control of "CX12" on the left site; "A * B" is A·B)
    Random.seed!(1)
    q = siteinds("Qubit", 3)
    psi = random_mps(ComplexF64, q; linkdims = 2)
    for (name, gates) in (("CX12", [op("CNOT", q[1], q[2])]), ("CX21", [op("CNOT", q[2], q[1])]),
                          ("CZ", [op("CZ", q[1], q[2])]), ("SWAP", [op("SWAP", q[1], q[2])]),
                          ("iSWAP", [op("iSWAP", q[1], q[2])]), ("H1", [op("H", q[1])]),
                          ("H2", [op("H", q[2])]), ("S1", [op("S", q[1])]),
                          ("S2", [op("S", q[2])]),
                          ("CX12 * H1", [op("H", q[1]), op("CNOT", q[1], q[2])]))
        a = apply(CliffordCircuit([1], [name]), psi; cutoff = 1e-15)
        b = apply(gates, psi; cutoff = 1e-15)
        @test abs(inner(a, b) - 1) < 1e-10
    end
    # The gates of the 20 classes are Clifford gates, real when they can be
    for name in TNL._clifford_class_names
        U = TNL._clifford_gate_matrix(name, "t")
        @test length(TNL._clifford_pauli_table(U, "t")) == 16
        @test (eltype(U) == Float64) == !occursin("iSWAP", name)
    end
    @test_throws ErrorException ITensors.ops(CliffordCircuit([3], ["CZ"]), q)
end

#################################################################################

@testset "CAMPS: clifford_disentangle" begin
    Random.seed!(2)
    N = 8
    s = siteinds("S=1/2", N)
    # A stabilizer state becomes a product state
    prod0 = MPS(s, n -> isodd(n) ? "Up" : "Dn")
    psi = apply(random_circuit(N, 40), prod0; cutoff = 1e-15)
    for criterion in ("screened_entropy", "entropy", "renyi2")
        phi, C = clifford_disentangle(psi; criterion, outputlevel = 0)
        @test maxlinkdim(phi) == 1
        @test abs(abs(inner(frame(C, psi), phi)) - 1) < 1e-10
    end

    # The ground state of the J1-J2 chain: φ = C ψ, and the circuit can be continued
    terms = heisenberg(N; J2 = 0.3)
    os = opstrings(terms)
    _, psi = dmrg2(random_mps(s; linkdims = 4), MPO(os, s), dmrg_params(); outputlevel = 0)
    psi_before = copy(psi)
    phi, C = clifford_disentangle(psi; outputlevel = 0)
    @test all(n -> psi[n] === psi_before[n], 1 : N)              # `psi` is not changed
    @test length(C) > 0 && orthocenter(phi) == 1
    @test abs(abs(inner(frame(C, psi), phi)) - 1) < 1e-10
    C_before = copy(C)
    phi2, C2 = clifford_disentangle(phi, C; outputlevel = 0, criterion = "renyi2")
    @test C == C_before && TNL._clifford_isprefix(C, C2)
    @test abs(abs(inner(frame(C2, psi), phi2)) - 1) < 1e-10

    # Without the relative threshold: more gates, the same state
    phi0, C0 = clifford_disentangle(psi; outputlevel = 0, entanglement_rtol = 0.0)
    @test length(C0) >= length(C) && abs(abs(inner(frame(C0, psi), phi0)) - 1) < 1e-10
    # The output
    out = printed(() -> clifford_disentangle(psi; outputlevel = 1))
    @test occursin("Gates=", out) && occursin("SumS=", out)

    @test_throws ErrorException clifford_disentangle(psi; entanglement_rtol = -1.0)
    @test_throws ErrorException clifford_disentangle(psi; criterion = "x")
    @test_throws ErrorException clifford_disentangle(psi; nscreen = 0)
    @test_throws ErrorException clifford_disentangle(psi; nsweeps = 0)
    @test_throws ErrorException clifford_disentangle(psi; foo = 1)
    @test_throws ErrorException clifford_disentangle(psi, CliffordCircuit([N], ["CZ"]))
    @test_throws ErrorException clifford_disentangle(MPS(s[1 : 1], ["Up"]))
    @test_throws ErrorException clifford_disentangle(random_mps(siteinds("S=1", 4)))
    @test_throws ErrorException clifford_disentangle(random_mps(siteinds("Electron", 4)))
end

#################################################################################

@testset "CAMPS: rotation and measure" begin
    Random.seed!(3)
    N = 8
    s = siteinds("S=1/2", N)
    C = random_circuit(N, 40)
    psi_a = random_mps(ComplexF64, s; linkdims = 3)
    psi_b = random_mps(ComplexF64, s; linkdims = 3)
    phi_a, phi_b = frame(C, psi_a), frame(C, psi_b)
    os = OpStrings()
    os += (0.7, "Sz" => 1, "Sz" => 2)
    os += (0.4im, "S+" => 2, "S-" => 6)
    os += (1.1, "Sx" => 4)
    os += (-0.3, "Sy" => 3, "Sz" => 3)

    # The rotated operator, as an MPO and as Pauli strings: <ψ_a|O|ψ_b> = <φ_a|C O C^†|φ_b>
    M = clifford_rotate(C, os, s)
    ex = inner(psi_a', MPO(os, s), psi_b)
    @test abs(inner(phi_a', M, phi_b) - ex) < 1e-10
    @test abs(inner(phi_a', clifford_rotate(C, os, Index[s...]), phi_b) - ex) < 1e-10
    paulis = clifford_rotate_opstrings(C, os, s)
    @test all(term -> all(o -> o.first in ("X", "iY", "Z"), operators(term)), paulis)
    @test abs(inner(phi_a', MPO(paulis, s), phi_b) - ex) < 1e-10
    @test length(clifford_rotate_opstrings(C, paulis, s)) == length(paulis)
    @test maxlinkdim(clifford_rotate(C, os, s; maxdim = 2)) <= 4
    # A real operator stays real without complex gates (strings with "iY", not "Y")
    Cr = CliffordCircuit([1, 4, 2, 3], ["CX12 * H1", "CZ * SWAP", "CX21", "CX12 * CX21 * H1"])
    Hr = clifford_rotate(Cr, opstrings(heisenberg(N)), s)
    @test all(n -> eltype(Hr[n]) == Float64, 1 : N)
    sr = random_mps(s; linkdims = 3)
    @test abs(inner(frame(Cr, sr)', Hr, frame(Cr, sr)) -
              inner(sr', MPO(opstrings(heisenberg(N)), s), sr)) < 1e-10

    # The four forms of `measure`, with the result of `measure` on the state itself
    @test abs(measure(C, phi_a, "Sx", 3) - measure(psi_a, "Sx", 3)) < 1e-10
    @test norm(measure(C, phi_a, "Sz") - measure(psi_a, "Sz")) < 1e-10
    @test norm(measure(Float64, C, phi_a, "Sz"; sites = 2 : 4) -
               measure(Float64, psi_a, "Sz"; sites = 2 : 4)) < 1e-10
    pairs = ["Sz" => 2, "Sx" => 5, "Sy" => 5]
    @test abs(measure(C, phi_a, pairs) - measure(psi_a, pairs)) < 1e-10
    @test abs(measure(C, phi_a, os) - inner(psi_a', MPO(os, s), psi_a) / inner(psi_a, psi_a)) < 1e-10
    # Both routes: the strings one by one and the MPO
    many = opstrings(heisenberg(N; J2 = 0.3))
    @test abs(measure(C, phi_a, many) -
              inner(psi_a', MPO(many, s), psi_a) / inner(psi_a, psi_a)) < 1e-10
    @test orthocenter(orthogonalize!(phi_a, 5)) == 5
    measure(C, phi_a, os)
    @test orthocenter(phi_a) == 5                       # the state is not moved
    @test measure(C, phi_a, OpStrings() + (0.0, "Sz" => 1)) == 0.0

    @test_throws ErrorException measure(C, phi_a, Pair{String, Int}[])
    @test_throws ErrorException clifford_rotate(C, os, s; foo = 1)
    @test_throws ErrorException clifford_rotate(CliffordCircuit([N], ["CZ"]), os, s)
end

#################################################################################

@testset "CAMPS: apply and inner" begin
    Random.seed!(4)
    N = 8
    s = siteinds("S=1/2", N)
    C = random_circuit(N, 30)
    psi = random_mps(ComplexF64, s; linkdims = 3)
    phi = orthogonalize!(frame(C, psi), 5)
    # O|Ψ> = C^† (C O C^†)|φ>: the new MPS part is C O |ψ>
    same(a, b) = norm(a - b) < 1e-9 * norm(b)

    # One Pauli string: exact, the bond dimensions and the center are kept
    osx = OpStrings() + (1.0, "Sx" => 3)
    r = apply(osx, C, phi)
    @test same(r, frame(C, apply(op("Sx", s[3]), psi)))
    @test linkdims(r) == linkdims(phi) && orthocenter(r) == 5
    # A sum of strings, a constant
    os = OpStrings() + (1.0, "Sx" => 1) + (0.3, "Sz" => 3, "Sz" => 4) + (0.7im, "S+" => 2, "S-" => 6)
    @test same(apply(os, C, phi; cutoff = 1e-14),
               frame(C, apply(MPO(os, s), psi; cutoff = 1e-14)))
    @test same(apply(OpStrings() + (2.5, "Id" => 1), C, phi), 2.5 * phi)
    # Gates, on non-adjacent sites, and a list of gates (the first one first)
    U = exp(im * Hermitian(randn(ComplexF64, 4, 4)))
    G = ITensor(reshape(U, 2, 2, 2, 2), s[2]', s[5]', s[2], s[5])
    g = op("Sx", s[3])
    @test same(apply(g, C, phi), frame(C, apply(g, psi)))
    @test same(apply(G, C, phi; cutoff = 1e-14), frame(C, apply(G, psi; cutoff = 1e-14)))
    @test same(apply([G, g], C, phi; cutoff = 1e-14),
               frame(C, apply([G, g], psi; cutoff = 1e-14)))

    # Overlaps of states in different frames: one circuit starts the other
    psi_b = random_mps(ComplexF64, s; linkdims = 3)
    Cb = append!(copy(C), random_circuit(N, 12))
    phi_b = frame(Cb, psi_b)
    @test abs(inner(phi, C, phi_b, Cb) - inner(psi, psi_b)) < 1e-10
    @test abs(inner(phi_b, Cb, phi, C) - inner(psi_b, psi)) < 1e-10

    @test_throws ErrorException apply(OpStrings() + (0.0, "Sz" => 1), C, phi)
    @test_throws ErrorException apply(osx, C, phi; foo = 1)
    @test_throws ErrorException apply(ITensor(randn(2, 2), s[1]', Index(2)), C, phi)
    @test_throws ErrorException inner(phi, C, phi_b, random_circuit(N, 5))
    @test_throws ErrorException inner(phi, C, phi_b, Cb; foo = 1)
end
