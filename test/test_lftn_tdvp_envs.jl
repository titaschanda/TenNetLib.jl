# Loop-free networks: single-site TDVP with every kind of environment, against exact time
# evolution

include("helpers.jl")

@testset "Loop-free networks: TDVP with each environment" begin
    N = 8
    dt = 0.05
    terms = heisenberg(N; J2 = 0.3)
    os = opstrings(terms)
    sq = siteinds("S=1/2", N; conserve_qns = true)
    sd = removeqns.(sq)
    Hd = exact_matrix(terms, sd)
    Hq = CouplingModel(os, sq)
    fg, fs = fork_graph([3, 3, 2])

    @testset "Full bond dimensions: exact evolution ($name)" for (name, mk) in
        (("BTTN, dense, CouplingModel", () -> (p = random_bttn(sd; linkdims = 16);
                                               (p, CouplingModel(os, sd), Hd))),
         ("BTTN, QN, CouplingModel", () -> (p = random_bttn(sq; linkdims = 16, qn = QN("Sz", 0));
                                            (p, Hq, Hd))),
         ("BTTN, QN, LFTNO", () -> (p = random_bttn(sq; linkdims = 16, qn = QN("Sz", 0));
                                    (p, LFTNO(os, p), Hd))),
         ("fork, dense, LFTNO", () -> (p = random_lftn(sd, fg, fs; linkdims = 16);
                                       (p, LFTNO(os, p), Hd))),
         ("BTTN, QN, user environment", () -> (p = random_bttn(sq; linkdims = 16,
                                                               qn = QN("Sz", 0));
                                               (p, ShiftedTreeEnv(LFTNProjCouplingModel(p, Hq), 0.7),
                                                Hd + 0.7I))),
         ("BTTN, QN, penalty state", () -> begin
              p = random_bttn(sq; linkdims = 16, qn = QN("Sz", 0))
              M = normalize!(random_bttn(sq; linkdims = 2, qn = QN("Sz", 0)))
              vm = statevector(M)
              (p, LFTNProjPenalty(p, LFTNProjCouplingModel(p, Hq), [M]; weight = 2.0),
               Hd + 2.0 * vm * vm')
          end))

        Random.seed!(1234)
        psi, H, Hx = mk()
        normalize!(psi)
        v0 = statevector(psi)
        engine = TDVPEngine(psi, H)
        for k = 1 : 4
            tdvpsweep!(engine, -im * dt; outputlevel = 0)
        end
        @test norm(statevector(getpsi(engine)) - exp(-im * 4dt * Matrix(Hx)) * v0) < 1e-8
        @test abstime(engine) ≈ 4dt
        @test sweepcount(engine) == 4
    end

end
