# Unit-cell (infinite) MPS: iDMRG (idmrg!, idmrg1, idmrg2 and the layers below them) against
# exact energies, the layers by hand, the checks of the driver and continued runs

include("helpers.jl")

const quiet = (; outputlevel = 0)

# A random start with bond dimension 4 and seed `seed`
function random_start(sites, seed; elt = Float64)
    Random.seed!(seed)
    return random_unitcell_mps(elt, sites; linkdims = 4)
end

@testset "Unit-cell MPS: iDMRG" begin

    @testset "Ising h = 2, dense, nsite = $nsite" for nsite in (1, 2)
        sites = unitcell_siteinds(siteinds("S=1/2", 2))
        H = UnitCellMPO(ising_os(2, 2.0), sites)
        params = DMRGParams(; maxdim = [8, 12], nsweeps = [10, 10], cutoff = 1e-12,
                            noise = nsite == 1 ? [1e-6, 0.0] : 0.0)
        e, psi = noerr(() -> (nsite == 1 ? idmrg1 : idmrg2)(random_start(sites, 2), H, params;
                                                             quiet...))
        @test e ≈ ising_energy(2.0) atol = 1e-9
        @test e >= ising_energy(2.0) - 1e-12
        @test gauge_residual(psi) < 1e-10
    end

    @testset "Sz parity, Ising h = 2, L = 3" begin
        states = ["Up", "Up", "Up"]
        sites = unitcell_siteinds(siteinds("S=1/2", 3; conserve_szparity = true), states)
        H = UnitCellMPO(ising_parity_os(3, 2.0), sites)
        params = DMRGParams(; maxdim = [8, 16], nsweeps = [10, 10], cutoff = 1e-12)
        e, _ = idmrg2(UnitCellMPS(sites, states), H, params; quiet...)
        @test e ≈ ising_energy(2.0) atol = 1e-8
    end

    @testset "AKLT: exact at bond dimension 2, $(qn ? "Sz" : "dense")" for qn in (false, true)
        sites = unitcell_siteinds(siteinds("S=1", 2; conserve_qns = qn))
        H = UnitCellMPO(aklt_os(2), sites)
        params = DMRGParams(; maxdim = [4], nsweeps = [20], cutoff = 1e-12)
        e, psi = idmrg2(random_start(sites, 1), H, params; quiet...)
        @test e ≈ -2 / 3 atol = 1e-10
        @test all(==(2), linkdims(psi))
    end

    @testset "Heisenberg with Sz, L = 2" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = true))
        H = UnitCellMPO(heisenberg_os(2), sites)
        params = DMRGParams(; maxdim = [8, 16], nsweeps = [10, 20], cutoff = 1e-12)
        e, psi = idmrg2(random_start(sites, 3), H, params; quiet...)
        @test e >= 0.25 - log(2) - 1e-8
        @test e ≈ 0.25 - log(2) atol = 3e-4
        @test maxlinkdim(psi) <= 16
    end

    @testset "Hubbard U = 4 at half filling (Nf and Sz)" begin
        sites = unitcell_siteinds(siteinds("Electron", 2; conserve_qns = true), ["Up", "Dn"])
        H = UnitCellMPO(hubbard_os(2, [1.0], 4.0), sites)
        params = DMRGParams(; maxdim = [16], nsweeps = [20], cutoff = 1e-12)
        e, _ = idmrg2(random_start(sites, 4), H, params; quiet...)
        @test e >= lieb_wu(4.0) - 1e-8
        @test e ≈ lieb_wu(4.0) atol = 5e-3
    end

    @testset "XX chain with a complex phase, dense" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2))
        os = OpStrings()
        for j = 1 : 2
            os += 0.5 * exp(0.3im), "S+" => j, "S-" => j + 1
            os += 0.5 * exp(-0.3im), "S-" => j, "S+" => j + 1
        end
        params = DMRGParams(; maxdim = [8, 16], nsweeps = [10, 20], cutoff = 1e-12)
        e, _ = idmrg2(random_start(sites, 5; elt = ComplexF64), UnitCellMPO(os, sites), params;
                      quiet...)
        @test e >= -1 / pi - 1e-8
        @test e ≈ -1 / pi atol = 2e-3             # gapless: slow convergence
    end

    @testset "fullsweep! and update_position! by hand, nsite = $nsite" for nsite in (1, 2)
        sites = unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = true))
        H = UnitCellMPO(heisenberg_os(2), sites)
        psi0 = random_start(sites, 6)
        # idmrg! against the same sweeps done with fullsweep!
        s1 = UnitCellEnvs(psi0, H)
        sw1 = idmrg!(s1, DMRGParams(; maxdim = [8], nsweeps = [3], cutoff = 1e-12), nsite;
                     quiet...)
        s2 = UnitCellEnvs(psi0, H)
        sw2 = SweepData()
        for _ = 1 : 3
            fullsweep!(s2, eig_solver, nsite, sw2; maxdim = 8, cutoff = 1e-12, quiet...)
        end
        @test all(isapprox.(sw1.energy, sw2.energy; nans = true))
        @test all(isapprox.(sw1.entropy, sw2.entropy))
        # one-site from fixed-point environments: no estimate for the first sweep
        @test isnan(sw2.energy[1]) == (nsite == 1)
        @test all(!isnan, sw2.energy[2 : end])

        # fullsweep! against update_position!
        s3 = UnitCellEnvs(psi0, H)
        L = 2
        order = nsite == 1 ? [[(p, "left") for p = 1 : L]; [(p, "right") for p = L : -1 : 1]] :
                [[(p, "left") for p = 1 : L]; [(p, "right") for p = L - 1 : -1 : 1];
                 [(L, "right")]]
        for (p, o) in order
            update_position!(s3, eig_solver, p, nsite, o; maxdim = 8, cutoff = 1e-12)
        end
        sw4 = SweepData()
        s4 = UnitCellEnvs(psi0, H)
        fullsweep!(s4, eig_solver, nsite, sw4; maxdim = 8, cutoff = 1e-12, quiet...)
        @test s3.ageL == s4.ageL
        @test s3.ageR == s4.ageR
        @test norm(s3.psi.C[L]) ≈ norm(s4.psi.C[L])
        # the environments grow by one cell on each side per sweep
        @test sum(s4.ageL) > 0 && sum(s4.ageR) > 0
        # after the sweep by hand, fullsweep! gives the estimate of the second sweep
        sw3 = SweepData()
        fullsweep!(s3, eig_solver, nsite, sw3; maxdim = 8, cutoff = 1e-12, quiet...)
        @test sw3.energy[1] ≈ sw2.energy[2]
    end

    @testset "options and errors" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2))
        H = UnitCellMPO(ising_os(2, 2.0), sites)
        sysenv = UnitCellEnvs(random_start(sites, 7), H)
        params = DMRGParams(; maxdim = [4], nsweeps = [2])
        @test_throws r"DMRGParams" idmrg!(sysenv, params, 2; maxdim = 4)
        @test_throws r"Unknown option" idmrg!(sysenv, params, 2; tol = 1e-8)
        @test_throws r"nsite" idmrg!(sysenv, params, 3)
        @test_throws r"idmrg1.*DMRGParams" idmrg1(random_start(sites, 7), H, params; maxdim = 4)
        bad = DMRGParams(; maxdim = [4], nsweeps = [2])
        bad.nsweeps[1] = 0
        @test_throws r"idmrg!" idmrg!(sysenv, bad, 2)
        @test_throws r"pos" update_position!(sysenv, eig_solver, 3, 1, "left")
        @test_throws r"ortho" update_position!(sysenv, eig_solver, 1, 1, "up")
        @test_throws r"nsite" update_position!(sysenv, eig_solver, 1, 3, "left")
        @test_throws r"Unknown option" update_position!(sysenv, eig_solver, 1, 2, "left";
                                                          galerkin_tol = 1e-8)
        # options of the sweeps, not of one update
        @test_throws r"Unknown option" update_position!(sysenv, eig_solver, 1, 2, "left";
                                                          outputlevel = 1)
        # options of idmrg!, not of one sweep
        for opt in (:envs_tol, :energy_err_goal, :entropy_err_goal, :nsweeps_check,
                    :num_env_sweeps, :norm_tol, :regauge_alg)
            @test_throws r"Unknown option" fullsweep!(sysenv, eig_solver, 2, SweepData();
                                                      opt => 1e-8)
        end
        # an option of one sweep, not of idmrg!
        @test_throws r"Unknown option" idmrg!(sysenv, params, 2; optimize = false)
        @test_throws r"regauge_alg" idmrg!(sysenv, params, 2; regauge_alg = "lq")
        @test_throws r"nsweeps_check" idmrg!(sysenv, params, 2; nsweeps_check = 0)
        @test_throws r"num_env_sweeps" idmrg!(sysenv, params, 2; num_env_sweeps = -1)
        @test_throws r"Unknown option" fullsweep!(sysenv, eig_solver, 2, SweepData();
                                                  tol = 1e-8)
        @test_throws r"nsite" fullsweep!(sysenv, eig_solver, 3, SweepData())
        s1 = unitcell_siteinds(siteinds("S=1/2", 1))
        @test_throws r"2 sites" idmrg2(random_unitcell_mps(s1; linkdims = 2),
                                       UnitCellMPO(ising_os(1, 2.0), s1), params)
    end

    @testset "mindim and a user-defined solver with its own option" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2))
        H = UnitCellMPO(ising_os(2, 2.0), sites)
        sysenv = UnitCellEnvs(random_start(sites, 7), H)
        idmrg!(sysenv, DMRGParams(; maxdim = [6], nsweeps = [2], cutoff = 1e-2), 2;
               mindim = 5, quiet...)
        @test minimum(linkdims(sysenv.psi)) >= 5
        calls = Ref(0)
        function mysolver(heff, phi0, x; counted::Bool, kwargs...)
            counted && (calls[] += 1)
            return eig_solver(heff, phi0, x; kwargs...)
        end
        # a full two-site sweep by hand (as fullsweep!), then a one-site sweep
        for (p, o) in ((1, "left"), (2, "left"), (1, "right"), (2, "right"))
            update_position!(sysenv, mysolver, p, 2, o; counted = true, maxdim = 6)
        end
        @test calls[] == 4
        fullsweep!(sysenv, mysolver, 1, SweepData(); counted = true, maxdim = 6, quiet...)
        @test calls[] == 8
    end

    @testset "getpsi after sweeps by hand, nsite = $nsite" for nsite in (1, 2)
        sites = unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = true))
        H = UnitCellMPO(heisenberg_os(2), sites)
        psi0 = random_start(sites, 15)
        noise = nsite == 1 ? 1e-6 : 0.0
        params = DMRGParams(; maxdim = [8], nsweeps = [3], cutoff = 1e-12, noise)
        s1 = UnitCellEnvs(psi0, H)
        # the same sweeps as by hand below: no environment sweeps
        idmrg!(s1, params, nsite; num_env_sweeps = 0, quiet...)
        s2 = UnitCellEnvs(psi0, H)
        sw = SweepData()
        for _ = 1 : 3
            fullsweep!(s2, eig_solver, nsite, sw; maxdim = 8, cutoff = 1e-12, noise, quiet...)
        end
        ages = (copy(s2.ageL), copy(s2.ageR))
        psi = getpsi(s2)
        @test (s2.ageL, s2.ageR) == ages                  # sysenv is not changed
        @test gauge_residual(psi) < 1e-10
        @test correlation_length(psi) ≈ correlation_length(getpsi(s1)) rtol = 1e-6
        @test first(final(UnitCellEnvs(psi, H))) ≈ first(final(s1)) atol = 1e-10
        # a new start for VUMPS from the swept state
        s3 = UnitCellEnvs(psi, H)
        noerr(() -> vumps!(s3, VUMPSParams(; maxdim = 8, niter = 20); quiet...))
        @test first(final(s3)) <= first(final(s1)) + 1e-10
        # once the right-canonical tensors are being replaced, the cell is not one state
        # (one-site: in the half sweep to the left; two-site: from the first update)
        steps = nsite == 1 ? [(1, "left"), (2, "left"), (2, "right")] : [(1, "left")]
        for (p, o) in steps
            update_position!(s2, eig_solver, p, nsite, o; maxdim = 8, cutoff = 1e-12)
        end
        @test_throws r"middle of an iDMRG sweep" getpsi(s2)
        # one update of a one-site sweep is already the middle of it
        s4 = UnitCellEnvs(psi0, H)
        update_position!(s4, eig_solver, 1, 1, "left"; maxdim = 8)
        @test_throws r"middle of an iDMRG sweep" getpsi(s4)
        @test_throws r"middle of an iDMRG sweep" fullsweep!(s4, eig_solver, 1, SweepData();
                                                            quiet...)
        # and the next sweep cannot start from there
        @test_throws r"fullsweep!.*middle of an iDMRG sweep" fullsweep!(
            s2, eig_solver, nsite, SweepData(); maxdim = 8, quiet...)
        @test_throws r"middle of an iDMRG sweep" idmrg!(
            s2, DMRGParams(; maxdim = [8], nsweeps = [1]), nsite; quiet...)
    end

    @testset "a state in the middle of the sweeps serves only further sweeps" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = true))
        H = UnitCellMPO(heisenberg_os(2), sites)
        sysenv = UnitCellEnvs(random_start(sites, 11), H)
        fullsweep!(sysenv, eig_solver, 2, SweepData(); maxdim = 8, cutoff = 1e-12, quiet...)
        msg = r"middle of iDMRG"
        @test_throws msg vumps!(sysenv, VUMPSParams(; maxdim = 8, niter = 4); quiet...)
        @test_throws msg vumps_iteration!(sysenv)
        @test_throws msg vumps_update_site(sysenv, 1)
        @test_throws msg galerkin_error(sysenv)
        @test_throws msg truncate!(sysenv; maxdim = 4)
        @test_throws msg subspace_expand!(sysenv; maxdim = 12)
        # further sweeps, and idmrg! brings the state back
        fullsweep!(sysenv, eig_solver, 2, SweepData(); maxdim = 8, cutoff = 1e-12, quiet...)
        idmrg!(sysenv, DMRGParams(; maxdim = [8], nsweeps = [1], cutoff = 1e-12), 2; quiet...)
        @test galerkin_error(sysenv) < 1e-2
        @test gauge_residual(sysenv.psi) < 1e-10
    end

    @testset "the start is not changed; a continued run with VUMPS and one-site iDMRG" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = true))
        H = UnitCellMPO(heisenberg_os(2), sites)
        psi0 = random_start(sites, 8)
        AL0 = [copy(psi0.AL[ii]) for ii = 1 : 2]
        idmrg2(psi0, H, DMRGParams(; maxdim = [8], nsweeps = [3]); quiet...)
        @test all(ii -> psi0.AL[ii] == AL0[ii], 1 : 2)
        sysenv = UnitCellEnvs(psi0, H)
        idmrg!(sysenv, DMRGParams(; maxdim = [8, 16], nsweeps = [5, 10], cutoff = 1e-12), 2;
               quiet...)
        e1, _ = final(sysenv)
        @test gauge_residual(sysenv.psi) < 1e-10
        @test all(==(0), sysenv.ageL)                   # environments as fixed points
        noerr(() -> vumps!(sysenv, VUMPSParams(; maxdim = 16, niter = 40, galerkin_tol = 1e-6);
                           quiet...))
        e2, _ = final(sysenv)
        @test e2 <= e1 + 1e-6
        truncate!(sysenv; maxdim = 12)
        idmrg!(sysenv, DMRGParams(; maxdim = [12], nsweeps = [5], cutoff = 1e-12), 1; quiet...)
        @test maxlinkdim(sysenv.psi) <= 12
        @test first(final(sysenv)) ≈ 0.25 - log(2) atol = 2e-3
    end

    @testset "one-site: the noise grows the bonds" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = true))
        H = UnitCellMPO(heisenberg_os(2), sites)
        psi0 = UnitCellMPS(sites, ["Up", "Dn"])
        _, psi = noerr(() -> idmrg1(psi0, H, DMRGParams(; maxdim = [8], nsweeps = [4]);
                                    quiet...))
        @test maxlinkdim(psi) == 1
        e, psi = idmrg1(psi0, H, DMRGParams(; maxdim = [8], nsweeps = [10], noise = 1e-3,
                                            disable_noise_after = 6); quiet...)
        @test maxlinkdim(psi) > 1
        @test e < -0.25
        @test_logs (:warn, r"without noise; the bonds cannot grow") match_mode = :any idmrg1(
            psi0, H, DMRGParams(; maxdim = [8], nsweeps = [1]); quiet...)
    end

    @testset "error goals: a check every nsweeps_check sweeps of a stage, without noise" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2))
        H = UnitCellMPO(ising_os(2, 2.0), sites)
        goal = (; energy_err_goal = 1.0)                 # met by every check
        # the first check of the run has no energy before it; a check passes only if its
        # sweeps were all without noise
        for (nsweeps_check, nsweeps, noise, count) in ((2, 10, 0.0, 6),
                                                       (2, 10, [1e-4, 0.0], 12),
                                                       (10, 25, 0.0, 30),
                                                       (10, 25, [1e-4, 0.0], 35))
            sysenv = UnitCellEnvs(random_start(sites, 12), H)
            params = DMRGParams(; maxdim = [8, 8], nsweeps = [nsweeps, nsweeps],
                                cutoff = 1e-12, noise)
            swdata = idmrg!(sysenv, params, 2; nsweeps_check, goal..., quiet...)
            @test swdata.sweepcount == count
        end
        # a stage that ends at a check: the change per sweep averaged over its sweeps
        sysenv = UnitCellEnvs(random_start(sites, 9), H)
        swdata = idmrg!(sysenv, DMRGParams(; maxdim = [8], nsweeps = [40], cutoff = 1e-12), 2;
                        quiet..., energy_err_goal = 1e-10, entropy_err_goal = 1e-8)
        @test swdata.sweepcount < 40
        @test abs(swdata.energy[end] - swdata.energy[end - 10]) / 10 < 1e-10
    end

    @testset "environment sweeps" begin
        sites = unitcell_siteinds(siteinds("S=1", 2; conserve_qns = true))
        H = UnitCellMPO(aklt_os(2), sites)
        sysenv = UnitCellEnvs(random_start(sites, 1), H)
        idmrg!(sysenv, DMRGParams(; maxdim = [4], nsweeps = [20], cutoff = 1e-12), 2; quiet...)
        sw = SweepData()
        fullsweep!(sysenv, eig_solver, 2, sw; maxdim = 4, cutoff = 1e-12, quiet...)
        ages0 = copy(sysenv.ageL)
        fullsweep!(sysenv, eig_solver, 2, sw; maxdim = 4, cutoff = 1e-12, quiet...)
        ages1 = copy(sysenv.ageL)
        ret = fullsweep!(sysenv, eig_solver, 2, sw; optimize = false, maxdim = 4,
                         cutoff = 1e-12, quiet...)
        @test isnan(ret.energy_change) && isnan(ret.entropy_change)
        @test sw.sweepcount == 2 && length(sw.energy) == 2      # nothing recorded
        @test sysenv.ageL - ages1 == ages1 - ages0     # the environments grew as in a sweep
        # at the fixed point (AKLT is exact at bond dimension 2) nothing changes
        @test first(final(UnitCellEnvs(getpsi(sysenv), H))) ≈ -2 / 3 atol = 1e-10
        # idmrg!: after every check and at the end of every stage (here only at its end)
        params = DMRGParams(; maxdim = [4], nsweeps = [3], cutoff = 1e-12)
        out = printed(() -> idmrg!(UnitCellEnvs(random_start(sites, 1), H), params, 2;
                                   outputlevel = 1))
        @test count("Environment sweep =>", out) == 5
        out = printed(() -> idmrg!(UnitCellEnvs(random_start(sites, 1), H), params, 2;
                                   outputlevel = 1, num_env_sweeps = 2))
        @test count("Environment sweep =>", out) == 2
    end

    @testset "norm_tol and regauge_alg at the end" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2))
        H = UnitCellMPO(ising_os(2, 2.0), sites)
        params = DMRGParams(; maxdim = [8], nsweeps = [20], cutoff = 1e-12)
        @test_logs (:warn, r"canonical form") match_mode=:any idmrg!(
            UnitCellEnvs(random_start(sites, 3), H), DMRGParams(; maxdim = [8], nsweeps = [1]),
            2; norm_tol = 1e-300, quiet...)
        es = [idmrg2(random_start(sites, 3), H, params; regauge_alg = alg, quiet...)[1]
              for alg in ("inverse", "qr", "polar")]
        @test all(e -> isapprox(e, ising_energy(2.0); atol = 1e-9), es)
    end

    @testset "getpsi: a copy, not changed by later sweeps" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = true))
        H = UnitCellMPO(heisenberg_os(2), sites)
        sysenv = UnitCellEnvs(random_start(sites, 13), H)
        idmrg!(sysenv, DMRGParams(; maxdim = [8], nsweeps = [2], cutoff = 1e-12), 2; quiet...)
        held = getpsi(sysenv)
        @test held !== sysenv.psi
        AL0, AR0 = [copy(held.AL[ii]) for ii = 1 : 2], [copy(held.AR[ii]) for ii = 1 : 2]
        idmrg!(sysenv, DMRGParams(; maxdim = [12], nsweeps = [2], cutoff = 1e-12), 1; quiet...)
        @test all(ii -> held.AL[ii] == AL0[ii] && held.AR[ii] == AR0[ii], 1 : 2)
        @test gauge_residual(held) < 1e-10
    end

    @testset "output levels" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2))
        H = UnitCellMPO(ising_os(2, 2.0), sites)
        params = DMRGParams(; maxdim = [4], nsweeps = [2], cutoff = 1e-12)
        outs = Dict{Int, String}()
        for level in (0, 1, 2)
            sysenv = UnitCellEnvs(random_start(sites, 10), H)
            outs[level] = printed(() -> idmrg!(sysenv, params, 2; outputlevel = level))
        end
        @test isempty(outs[0])
        @test occursin("iDMRG level=1 => maxdim=4", outs[1])
        @test occursin("At sweep 1 => E=", outs[1])
        @test occursin("ΔE=", outs[1])
        @test occursin("iDMRG final state => E=", outs[1])
        @test !occursin("At left sweep", outs[1])
        @test occursin("At left sweep 1 bond 1 => E=", outs[2])
        @test occursin("At right sweep 1 bond 2 => E=", outs[2])
    end
end
