# Unit-cell (infinite) MPS: VUMPS against exact energies, the paths of the schedule of
# `vumps!`, its corner cases, options, record and output

include("helpers.jl")

const quiet = (; outputlevel = 0)

@testset "Unit-cell MPS: VUMPS" begin

    @testset "VUMPSParams" begin
        p = VUMPSParams(; maxdim = [8, 16], niter = [5, 10])
        @test p.nexpand == [1, 2]                    # n_B / 2: n_B = 2 and 4
        @test TNL._vumps_split(5) == (2, 3)
        @test TNL._vumps_split(10) == (4, 6)
        @test TNL._vumps_split(8) == (4, 4)
        @test p.expand_cutoff == [1e-6, 1e-6]
        @test p.cutoff == fill(Float64_threshold(), 2)
        @test_throws r"at least 4" VUMPSParams(; maxdim = 8, niter = 3)
        @test_throws r"at most 4" VUMPSParams(; maxdim = 8, niter = 8, nexpand = 5)
        @test_throws ErrorException VUMPSParams(; maxdim = Int[], niter = Int[])
        @test_throws ErrorException VUMPSParams(; maxdim = [8], niter = [0])
        @test_throws ErrorException VUMPSParams(; maxdim = [8], niter = [5], galerkin_tol = 0.0)
        @test_throws ErrorException VUMPSParams(; maxdim = [8, 16], niter = [5])
        @test_throws ErrorException VUMPSParams(; maxdim = [8], niter = [5], cutoff = -1.0)
    end

    @testset "the options are checked" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2))
        H = UnitCellMPO(ising_os(2, 2.0), sites)
        sysenv = UnitCellEnvs(UnitCellMPS(sites, ["Up", "Up"]), H)
        params = VUMPSParams(; maxdim = 4, niter = 4)
        @test_throws r"Unknown option" vumps!(sysenv, params; maxdim = 4)
        @test_throws r"Unknown option" vumps!(sysenv, params; tol = 1e-8)
        @test_throws r"Unknown option" vumps_iteration!(sysenv; force_regauge = "never")
        @test_throws r"Unknown option" vumps_iteration!(sysenv; outputlevel = 1)
        @test_throws r"update" vumps_iteration!(sysenv; update = "random")
        @test_throws r"regauge_alg" vumps_iteration!(sysenv; regauge_alg = "svd")
        @test_throws r"regauge_alg" vumps_update_site(sysenv, 1; regauge_alg = "lq")
        # options of the iterations, not of one site update
        for opt in (:update, :envs_tol, :gauge_tol, :gauge_maxiter)
            @test_throws r"Unknown option" vumps_update_site(sysenv, 1; opt => 1)
        end
        @test_throws r"pos" vumps_update_site(sysenv, 3)
        @test_throws r"pos" vumps_update_site(sysenv, 0)
        # the gauge options where the gauge is not fixed: the sequential update
        for opt in (:gauge_tol, :gauge_maxiter)
            @test_throws r"parallel update" vumps_iteration!(sysenv; opt => 1)
        end
        @test_throws r"parallel update" vumps!(sysenv, params; gauge_tol = 1e-12)
        @test_throws r"only possible with" vumps!(sysenv, params; update = "parallel",
                                                    force_regauge = "every_two")
        @test_throws r"must be" vumps!(sysenv, params; force_regauge = "always")
        @test_throws r"Unknown option" vumps(UnitCellMPS(sites, ["Up", "Up"]), H, params;
                                             tol = 1e-8)
    end

    @testset "Ising h = 2, L = $L, $up, $rg" for (L, up, rg) in ((2, "sequential", "qr"),
                                                                (3, "parallel", "polar"))
        sites = unitcell_siteinds(siteinds("S=1/2", L))
        H = UnitCellMPO(ising_os(L, 2.0), sites)
        # from a product state: enough growths to reach the bond dimension
        params = VUMPSParams(; maxdim = 12, niter = 80, galerkin_tol = 1e-9, nexpand = 10)
        e, psi = vumps(UnitCellMPS(sites, fill("Up", L)), H, params; quiet...,
                       update = up, regauge_alg = rg)
        @test e ≈ ising_energy(2.0) atol = 1e-9
        @test gauge_residual(psi) < (up == "parallel" ? 1e-10 : 1e-6)
    end

    @testset "AKLT: exact at bond dimension 2, $(qn ? "Sz" : "dense")" for qn in (false, true)
        sites = unitcell_siteinds(siteinds("S=1", 2; conserve_qns = qn))
        H = UnitCellMPO(aklt_os(2), sites)
        params = VUMPSParams(; maxdim = [4, 8], niter = 40, cutoff = 1e-12,
                             galerkin_tol = 1e-10)
        e, psi = vumps(random_unitcell_mps(sites; linkdims = 2), H, params; quiet...)
        @test e ≈ -2 / 3 atol = 1e-10
        @test all(==(2), linkdims(psi))
        @test correlation_length(psi) ≈ 1 / log(3) rtol = 1e-6
    end

    @testset "XX chain with a complex phase, $(qn ? "Sz" : "dense"), $up" for (qn, up) in (
            (true, "sequential"), (false, "parallel"))
        sites = unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = qn))
        os = OpStrings()
        for j = 1 : 2
            os += 0.5 * exp(0.3im), "S+" => j, "S-" => j + 1
            os += 0.5 * exp(-0.3im), "S-" => j, "S+" => j + 1
        end
        params = VUMPSParams(; maxdim = 16, niter = 100, galerkin_tol = 1e-6)
        Random.seed!(1)
        e, psi = vumps(random_unitcell_mps(ComplexF64, sites; linkdims = 4),
                       UnitCellMPO(os, sites), params; quiet..., update = up)
        @test e ≈ -1 / pi atol = 2e-4
        @test e >= -1 / pi - 1e-8
    end

    @testset "Majumdar-Ghosh point: a product of singlets" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = true))
        H = UnitCellMPO(heisenberg_os(2; J = [1.0, 0.5]), sites)
        params = VUMPSParams(; maxdim = 12, niter = 60, galerkin_tol = 1e-9, cutoff = 1e-10)
        Random.seed!(1)
        e, psi = vumps(random_unitcell_mps(sites; linkdims = 4), H, params; quiet...)
        @test e ≈ -3 / 8 atol = 1e-10
        @test sort(linkdims(psi)) == [1, 2]
    end

    @testset "Sz parity, Ising h = 2: even (L = 2) and odd (L = 3) cells" begin
        for (L, states) in ((2, ["Up", "Up"]), (3, ["Up", "Up", "Up"]))
            sites = unitcell_siteinds(siteinds("S=1/2", L; conserve_szparity = true), states)
            H = UnitCellMPO(ising_parity_os(L, 2.0), sites)
            params = VUMPSParams(; maxdim = 16, niter = 80, galerkin_tol = 1e-9, nexpand = 10)
            e, psi = vumps(UnitCellMPS(sites, states), H, params; quiet...)
            @test e ≈ ising_energy(2.0) atol = 1e-8
            @test correlation_length(psi) < Inf
        end
    end

    @testset "Hubbard U = 4 at half filling (Nf and Sz)" begin
        sites = unitcell_siteinds(siteinds("Electron", 2; conserve_qns = true), ["Up", "Dn"])
        H = UnitCellMPO(hubbard_os(2, [1.0], 4.0), sites)
        params = VUMPSParams(; maxdim = 16, niter = 60, galerkin_tol = 1e-5)
        Random.seed!(2)
        e, psi = noerr(() -> vumps(random_unitcell_mps(sites; linkdims = 4), H, params;
                                   quiet...))
        @test e >= lieb_wu(4.0) - 1e-8
        @test e ≈ lieb_wu(4.0) atol = 5e-3
        # two electrons per cell, to the accuracy of the sequential update, whose cell is
        # consistent (AL C = C AR) only to that accuracy
        @test sum(j -> real(measure(psi, "Ntot", j)), 1 : 2) ≈ 2 atol = 1e-5
    end

    @testset "vumps! twice; a start larger than maxdim" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2))
        H = UnitCellMPO(ising_os(2, 2.0), sites)
        Random.seed!(1)
        sysenv = UnitCellEnvs(random_unitcell_mps(sites; linkdims = 16), H)
        vumps!(sysenv, VUMPSParams(; maxdim = 4, niter = 60, galerkin_tol = 1e-10); quiet...)
        e1, err1 = final(sysenv)
        @test err1 < 1e-10
        @test maxlinkdim(sysenv.psi) <= 4
        vumps!(sysenv, VUMPSParams(; maxdim = 4, niter = 10, galerkin_tol = 1e-10); quiet...)
        @test first(final(sysenv)) ≈ e1 atol = 1e-12
    end

    @testset "schedule: gapped, the truncation stops the run in the first stage" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2))
        H = UnitCellMPO(ising_os(2, 2.0), sites)
        params = VUMPSParams(; maxdim = [16, 32, 64], niter = 60, cutoff = 1e-10,
                             galerkin_tol = 1e-9, nexpand = 10)
        sysenv = UnitCellEnvs(UnitCellMPS(sites, ["Up", "Up"]), H)
        data = vumps!(sysenv, params; quiet...)
        e, err = final(sysenv)
        @test !isempty(data.truncations)
        @test all(==(1), data.stage)
        @test maxlinkdim(sysenv.psi) < 16
        @test err < 1e-9
        @test e ≈ ising_energy(2.0) atol = 1e-8
    end

    @testset "schedule: bonds larger than needed, the truncation, then a round" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2))
        H = UnitCellMPO(ising_os(2, 2.0), sites)
        Random.seed!(1)
        sysenv = UnitCellEnvs(random_unitcell_mps(sites; linkdims = 16), H)
        params = VUMPSParams(; maxdim = 8, niter = 60, galerkin_tol = 1e-10, cutoff = 1e-12)
        data = noerr(() -> vumps!(sysenv, params; quiet...))
        e, err = final(sysenv)
        @test !isempty(data.truncations)
        @test data.itercount > data.truncations[1].iteration      # a round after it
        @test maxlinkdim(sysenv.psi) < 8
        @test err < 1e-10
        @test e ≈ ising_energy(2.0) atol = 1e-9
    end

    @testset "schedule: several stages, gapless, each grows to its bond dimension" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2))
        H = UnitCellMPO(xx_os(2), sites)
        params = VUMPSParams(; maxdim = [4, 8, 16], niter = [30, 30, 60],
                             galerkin_tol = [1e-4, 1e-5, 1e-6])
        Random.seed!(1)
        sysenv = UnitCellEnvs(random_unitcell_mps(sites; linkdims = 2), H)
        data = noerr(() -> vumps!(sysenv, params; quiet...))
        @test [maximum(data.maxchi[data.stage .== k]) for k = 1 : 3] == [4, 8, 16]
        @test first(final(sysenv)) ≈ -1 / pi atol = 2e-4
    end

    @testset "schedule: converged, nothing removed by the truncation, the next stage" begin
        # Hubbard U = 0: stage 1 converges below maxdim only because the growth cannot split
        # a degenerate group; the run must go on to stage 2
        sites = unitcell_siteinds(siteinds("Electron", 2; conserve_qns = true),
                                  QN(("Nf", 2, -1), ("Sz", 0)))
        H = UnitCellMPO(hubbard_os(2, [1.0], 0.0), sites)
        params = VUMPSParams(; maxdim = [16, 32], niter = [60, 4],
                             galerkin_tol = [1e-2, 1e-6], cutoff = 1e-12)
        sysenv = UnitCellEnvs(UnitCellMPS(sites, ["Up", "Dn"]), H)
        data = noerr(() -> vumps!(sysenv, params; quiet..., update = "parallel"))
        @test 2 in data.stage
        @test maxlinkdim(sysenv.psi) > 16
    end

    @testset "schedule: a truncation that leaves a bond uncut, a round, the next stage" begin
        # dimerized chain: the truncation cuts one bond only
        sites = unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = true))
        os = OpStrings()
        for (j, J) in ((1, 1.0), (2, 0.6))
            os += J, "Sz" => j, "Sz" => j + 1
            os += J / 2, "S+" => j, "S-" => j + 1
            os += J / 2, "S-" => j, "S+" => j + 1
        end
        params = VUMPSParams(; maxdim = 8, niter = 100, galerkin_tol = 1e-9, cutoff = 1e-8)
        Random.seed!(1)
        sysenv = UnitCellEnvs(random_unitcell_mps(sites; linkdims = 4), UnitCellMPO(os, sites))
        data = noerr(() -> vumps!(sysenv, params; quiet...))
        @test !isempty(data.truncations)
        @test data.itercount > data.truncations[1].iteration
        @test last(final(sysenv)) < 1e-9
        @test 8 in linkdims(sysenv.psi)
    end

    @testset "force_regauge = $fr: the gauge of the sequential update closed" for fr in (
            "every_two", "at_convergence")
        sites = unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = true))
        H = UnitCellMPO(heisenberg_os(2), sites)
        params = VUMPSParams(; maxdim = 12, niter = 80, galerkin_tol = 1e-6)
        Random.seed!(1)
        sysenv = UnitCellEnvs(random_unitcell_mps(sites; linkdims = 4), H)
        vumps!(sysenv, params; quiet..., force_regauge = fr)
        e, err = final(sysenv)
        @test err < 1e-6
        @test gauge_residual(sysenv.psi) < 1e-10
        @test e >= 0.25 - log(2) - 1e-8
    end

    @testset "force_regauge = every_two counts per stage" begin
        # stage 1: 2 iterations before the truncation (cutoff 1e-6), a round of 3; stage 2:
        # 2 iterations, nothing truncated (cutoff 0). Counted per stage, the last iteration
        # (2nd of stage 2) closes the gauge; counted over the run (7th) it would not
        sites = unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = true))
        H = UnitCellMPO(heisenberg_os(2), sites)
        Random.seed!(2)
        sysenv = UnitCellEnvs(random_unitcell_mps(sites; linkdims = 4), H)
        data = noerr(() -> vumps!(sysenv, VUMPSParams(; maxdim = [8, 8], niter = [5, 5],
                                                      cutoff = [1e-6, 0.0],
                                                      galerkin_tol = 1e-14);
                                  quiet..., force_regauge = "every_two"))
        @test count(==(1), data.stage) == 5
        @test count(==(2), data.stage) == 2
        @test gauge_residual(sysenv.psi) < 1e-10
        # an odd number of iterations in a stage
        Random.seed!(5)
        sysenv = UnitCellEnvs(random_unitcell_mps(sites; linkdims = 4), H)
        noerr(() -> vumps!(sysenv, VUMPSParams(; maxdim = 8, niter = 7, galerkin_tol = 1e-8);
                           quiet..., force_regauge = "every_two"))
        @test first(final(sysenv)) >= 0.25 - log(2) - 1e-8
        @test gauge_residual(sysenv.psi) < 1e-6
    end

    @testset "corner cases of the schedule" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2))
        H = UnitCellMPO(ising_os(2, 2.0), sites)
        # maxdim 1: a product state (h = 3: the polarized state, energy -3)
        Random.seed!(1)
        e, psi = noerr(() -> vumps(random_unitcell_mps(sites; linkdims = 1),
                                   UnitCellMPO(ising_os(2, 3.0), sites),
                                   VUMPSParams(; maxdim = 1, niter = 40, galerkin_tol = 1e-8);
                                   quiet...))
        @test linkdims(psi) == [1, 1]
        @test e ≈ -3.0 atol = 1e-10
        # the smallest niter (4) in every stage
        Random.seed!(2)
        _, psi = noerr(() -> vumps(random_unitcell_mps(sites; linkdims = 2), H,
                                   VUMPSParams(; maxdim = [4, 8, 8], niter = 4,
                                               galerkin_tol = 1e-8); quiet...))
        @test maxlinkdim(psi) <= 8
        # a decreasing maxdim: the bound of the last stage
        Random.seed!(3)
        e, psi = noerr(() -> vumps(random_unitcell_mps(sites; linkdims = 4), H,
                                   VUMPSParams(; maxdim = [12, 4], niter = 60,
                                               galerkin_tol = 1e-9, cutoff = 0.0); quiet...))
        @test maxlinkdim(psi) <= 4
        @test e ≈ ising_energy(2.0) atol = 1e-7
        # a large cutoff: a product state
        Random.seed!(4)
        _, psi = noerr(() -> vumps(random_unitcell_mps(sites; linkdims = 4), H,
                                   VUMPSParams(; maxdim = 8, niter = 60, galerkin_tol = 1e-8,
                                               cutoff = 0.5); quiet...))
        @test all(==(1), linkdims(psi))
        @test gauge_residual(psi) < 1e-8
        # nexpand = 0: no growth
        _, psi = vumps(random_unitcell_mps(sites; linkdims = 3), H,
                       VUMPSParams(; maxdim = 16, niter = 20, nexpand = 0, galerkin_tol = 1e-8);
                       quiet...)
        @test maxlinkdim(psi) <= 3
        # a complex start for a real Hamiltonian
        Random.seed!(6)
        e, _ = noerr(() -> vumps(random_unitcell_mps(ComplexF64, sites; linkdims = 3), H,
                                 VUMPSParams(; maxdim = 8, niter = 60, galerkin_tol = 1e-9);
                                 quiet...))
        @test e ≈ ising_energy(2.0) atol = 1e-8
        # a loose eigensolver during the growth (sectors of the new directions)
        qsites = unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = true))
        e, psi = vumps(UnitCellMPS(qsites, ["Up", "Dn"]), UnitCellMPO(heisenberg_os(2), qsites),
                       VUMPSParams(; maxdim = 16, niter = 15, galerkin_tol = 1e-8); quiet...,
                       update = "parallel", solver_tol = 1e-2, solver_maxiter = 1,
                       solver_krylovdim = 3)
        @test e >= 0.25 - log(2) - 1e-8
        @test gauge_residual(psi) < 1e-8
    end

    @testset "warnings" begin
        # an exact state (one-dimensional sector): converged at once, no warning
        sites = unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = true), ["Up", "Up"])
        H = UnitCellMPO(heisenberg_os(2; field = -0.5), sites)
        sysenv = UnitCellEnvs(UnitCellMPS(sites, ["Up", "Up"]), H)
        @test_logs vumps!(sysenv, VUMPSParams(; maxdim = 8, niter = 4, galerkin_tol = 1e-12);
                          quiet...)
        e, err = final(sysenv)
        @test err < 1e-12
        @test e ≈ 0.0 atol = 1e-12               # Sz Sz = 1/4, field -0.5 * 1/2
        # not converged
        dsites = unitcell_siteinds(siteinds("S=1/2", 2))
        @test_logs (:warn, r"Not converged") match_mode = :any vumps(
            random_unitcell_mps(dsites; linkdims = 2), UnitCellMPO(xx_os(2), dsites),
            VUMPSParams(; maxdim = 8, niter = 4, galerkin_tol = 1e-12); quiet...)
        # false convergence at small bonds: NNN Hubbard, cells of 3, from a product state
        states = ["Up", "Dn", "Up"]
        esites = unitcell_siteinds(siteinds("Electron", 3; conserve_qns = true), states)
        sysenv = UnitCellEnvs(UnitCellMPS(esites, states),
                              UnitCellMPO(hubbard_os(3, [1.0, 0.3], 0.0), esites))
        @test_logs (:warn, r"two-site gradient") match_mode = :any vumps!(
            sysenv, VUMPSParams(; maxdim = 32, niter = 4, galerkin_tol = 1e-6, nexpand = 1);
            quiet...)
    end

    @testset "a continued run: vumps!, truncate!, vumps!" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = true))
        H = UnitCellMPO(heisenberg_os(2), sites)
        Random.seed!(1)
        sysenv = UnitCellEnvs(random_unitcell_mps(sites; linkdims = 4), H)
        noerr(() -> vumps!(sysenv, VUMPSParams(; maxdim = 16, niter = 60, galerkin_tol = 1e-6);
                           quiet...))
        e1, _ = final(sysenv)
        truncate!(sysenv; maxdim = 8)
        @test maxlinkdim(sysenv.psi) <= 8
        @test sysenv.energy / 2 >= e1 - 1e-10           # a smaller state, new environments
        @test sysenv.energy ≈ UnitCellEnvs(sysenv.psi, H).energy atol = 1e-10
        data = noerr(() -> vumps!(sysenv, VUMPSParams(; maxdim = 8, niter = 40,
                                                      galerkin_tol = 1e-5); quiet...))
        e2, _ = final(sysenv)
        @test e2 >= e1 - 1e-8
        @test e2 ≈ 0.25 - log(2) atol = 3e-3
        @test data.itercount >= 1
    end

    @testset "VUMPSData and the output" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2))
        H = UnitCellMPO(ising_os(2, 2.0), sites)
        sysenv = UnitCellEnvs(UnitCellMPS(sites, ["Up", "Up"]), H)
        data = vumps!(sysenv, VUMPSParams(; maxdim = [4, 8], niter = 20, cutoff = 1e-10,
                                          galerkin_tol = 1e-9); quiet...)
        n = data.itercount
        @test n >= 1
        @test all(length.((data.stage, data.energy, data.entropy, data.maxchi,
                           data.galerkin, data.time)) .== n)
        @test issorted(data.stage)
        @test data.energy[end] ≈ ising_energy(2.0) atol = 1e-8
        @test data.entropy[end] ≈ entanglement_entropy(sysenv.psi, 2) atol = 1e-12
        @test all(>=(0), data.time)
        @test all(tr -> tr.iteration <= n && tr.truncerr >= 0, data.truncations)
        # the output levels
        params = VUMPSParams(; maxdim = 4, niter = 4, galerkin_tol = 1e-12)
        outs = Dict{Int, String}()
        for level in (0, 1, 2)
            s = UnitCellEnvs(UnitCellMPS(sites, ["Up", "Up"]), H)
            outs[level] = printed(() -> noerr(() -> vumps!(s, params; outputlevel = level)))
        end
        @test isempty(outs[0])
        @test occursin("VUMPS level=1 => maxdim=4", outs[1])
        @test occursin("At iteration 1 => E=", outs[1])
        @test occursin("Galerkin=", outs[1])
        @test occursin("Growth: added=", outs[1])
        @test occursin("Truncation at stage 1", outs[1])
        @test occursin("VUMPS Finished !!", outs[1])
        @test !occursin("site 1 => E(AC)=", outs[1])
        @test occursin("At iteration 1 site 1 => E(AC)=", outs[2])
        @test occursin("Time: eigensolves=", outs[2])
    end

    @testset "threads: the parallel update with and without them" begin
        # only with `julia -t 2` or more
        if Threads.nthreads() > 1
            sites = unitcell_siteinds(siteinds("S=1/2", 3; conserve_qns = true),
                                      ["Up", "Dn", "Up"])
            H = UnitCellMPO(heisenberg_os(3; J = [1.0, 0.2]), sites)
            Random.seed!(3)
            psi = random_unitcell_mps(sites; linkdims = 6)
            s1, s2 = UnitCellEnvs(psi, H), UnitCellEnvs(psi, H)
            using_threaded_loop(true)
            err1 = vumps_iteration!(s1; update = "parallel", solver_tol = 1e-12,
                                    gauge_tol = 1e-14)
            added1 = subspace_expand!(s1; maxdim = 10)
            using_threaded_loop(false)
            err2 = vumps_iteration!(s2; update = "parallel", solver_tol = 1e-12,
                                    gauge_tol = 1e-14)
            added2 = subspace_expand!(s2; maxdim = 10)
            @test err1 ≈ err2 rtol = 1e-6
            @test s1.energy ≈ s2.energy atol = 1e-10
            @test added1 == added2
        end
    end
end
