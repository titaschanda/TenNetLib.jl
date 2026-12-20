# Loop-free networks: the operators LFTNO and BTTNO, against the exact state vectors

include("helpers.jl")

@testset "Loop-free networks: operators" begin

    @testset "Operators: <psi|H|psi> and H|psi> ($name)" for (name, sitetype, N, terms, qn, mk) in
        (("BTTN, spins", "S=1/2", 8, long_range(8), true,
          s -> random_bttn(s; linkdims = 4, qn = QN("Sz", 0))),
         ("BTTN, spins, dense", "S=1/2", 8, long_range(8), false,
          s -> random_bttn(s; linkdims = 4)),
         ("BTTN, odd", "S=1/2", 7, long_range(7), true,
          s -> random_bttn(s; linkdims = 4, qn = QN("Sz", 1))),
         ("BTTN, three sites", "S=1/2", 3, long_range(3), true,
          s -> random_bttn(s; linkdims = 4, qn = QN("Sz", 1))),
         ("BTTN, complex fermions", "Fermion", 8, complex_fermions(8), true,
          s -> random_bttn(s; linkdims = 4, qn = QN(("Nf", 4, -1)))),
         ("BTTN, complex fermions, dense", "Fermion", 8, complex_fermions(8), false,
          s -> random_bttn(s; linkdims = 4)),
         ("BTTN, Hubbard", "Electron", 4, hubbard(4; phase = 0.3, longrange = true), true,
          s -> random_bttn(s; linkdims = 4, qn = QN(("Nf", 4, -1), ("Sz", 0)))),
         ("fork, spins", "S=1/2", 9, long_range(9), true,
          s -> random_lftn(s, fork_graph([3, 3, 3])...; linkdims = 6, qn = QN("Sz", 1))),
         ("star, fermions", "Fermion", 8, complex_fermions(8), true,
          s -> random_lftn(s, star_graph([3, 3]; centersites = 2)...; linkdims = 6,
                           qn = QN(("Nf", 4, -1)))))

        Random.seed!(1234)
        s = siteinds(sitetype, N; conserve_qns = qn)
        sd = removeqns.(s)
        psi = mk(s)
        v = statevector(psi)
        Hd = exact_matrix(terms, sd)
        H = LFTNO(opstrings(terms), psi; cutoff = 0.0)
        @test abs(inner(psi, H, psi) - dot(v, Hd * v)) < 1e-10
        @test relerr(statevector(apply(H, psi; cutoff = 0.0)), Hd * v) < 1e-10
        @test (eltype(H[H.root]) <: Complex) == (sitetype != "S=1/2")
    end

    @testset "Operators: constructors and algorithms of apply" begin
        Random.seed!(1234)
        N = 9
        s = siteinds("S=1/2", N; conserve_qns = true)
        sd = removeqns.(s)
        g, sn = fork_graph([3, 3, 3])
        psi = random_lftn(s, g, sn; linkdims = 6, qn = QN("Sz", 1))
        v = statevector(psi)
        terms = long_range(N)
        Hd = exact_matrix(terms, sd)
        H = LFTNO(opstrings(terms), s, g, sn; cutoff = 0.0)
        @test abs(inner(psi, H, psi) - dot(v, Hd * v)) < 1e-10
        for alg in ("zipup", "naive")
            @test relerr(statevector(apply(H, psi; alg = alg, cutoff = 0.0)), Hd * v) < 1e-10
            @test maxlinkdim(apply(H, psi; alg = alg, maxdim = 5)) <= 5
        end
        # BTTNO, from the sites or from a network
        s8 = siteinds("S=1/2", 8; conserve_qns = true)
        b = random_bttn(s8; linkdims = 4, qn = QN("Sz", 0))
        vb = statevector(b)
        Hb = BTTNO(opstrings(long_range(8)), s8; cutoff = 0.0)
        @test Hb isa BTTNO && Hb.root == (numlayers(Hb), 1)
        @test abs(inner(b, Hb, b) - dot(vb, exact_matrix(long_range(8), removeqns.(s8)) * vb)) <
              1e-10
        @test abs(inner(b, BTTNO(opstrings(long_range(8)), b), b) - inner(b, Hb, b)) < 1e-10
    end

end
