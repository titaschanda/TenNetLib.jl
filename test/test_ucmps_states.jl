# Unit-cell (infinite) MPS: cell vectors, site indices with a charge per cell, product and
# random states, gauge fixing, growth and truncation

include("helpers.jl")

@testset "Unit-cell MPS: states" begin

    @testset "CellVector" begin
        s = siteinds("S=1/2", 3)
        T = [random_itensor(addtags(s[ii], "c=1")) for ii = 1 : 3]
        v = CellVector(copy(T))
        @test length(v) == 3
        @test v[2] ≈ T[2]
        for (n, site, cell) in ((0, 3, 0), (4, 1, 2), (-2, 1, 0), (9, 3, 3), (-3, 3, -1))
            @test hastags(only(inds(v[n])), "c=$cell")
            @test replacetags(v[n], "c=$cell", "c=1") ≈ T[site]
        end
        @test v[end] ≈ T[3]
        @test collect(v) == T
        w = copy(v)
        w[5] = v[5] * 2.0                 # stored back in cell 1
        @test w[2] ≈ 2.0 * T[2]
        @test v[2] ≈ T[2]                 # the copy is independent
    end

    @testset "unitcell_siteinds" begin
        # U(1), divisible and not divisible
        @test space(unitcell_siteinds(siteinds("S=1/2", 1; conserve_qns = true),
                                      QN("Sz", 1))[1]) == [QN("Sz", 0) => 1, QN("Sz", -2) => 1]
        s3 = unitcell_siteinds(siteinds("S=1/2", 3; conserve_qns = true), QN("Sz", 1))
        @test space(s3[2]) == [QN("Sz", 2) => 1, QN("Sz", -4) => 1]
        # the method with states equals the method with the charge
        s3b = unitcell_siteinds(siteinds("S=1/2", 3; conserve_qns = true), ["Up", "Dn", "Up"])
        @test all(ii -> space(s3b[ii]) == space(s3[ii]), 1 : 3)
        # parity: on site 1 only, modulus unchanged
        sp = unitcell_siteinds(siteinds("S=1/2", 2; conserve_szparity = true),
                               QN("SzParity", 1, 2))
        @test space(sp[2]) == space(siteinds("S=1/2", 1; conserve_szparity = true)[1])
        @test all(q -> ITensors.modulus(q.first[1]) == 2, space(sp[1]))
        @test length(UnitCellMPS(sp, ["Up", "Dn"])) == 2
        @test_throws ErrorException UnitCellMPS(sp, ["Up", "Up"])
        # several QNs, fermions (modulus -1 kept)
        se = unitcell_siteinds(siteinds("Electron", 2; conserve_qns = true), ["Up", "Dn"])
        @test UnitCellMPS(se, ["Dn", "Up"]) isa UnitCellMPS
        @test UnitCellMPS(se, ["UpDn", "Emp"]) isa UnitCellMPS
        @test_throws ErrorException UnitCellMPS(se, ["Up", "Up"])
        sf = unitcell_siteinds(siteinds("Fermion", 3; conserve_qns = true), QN(("Nf", 1, -1)))
        @test UnitCellMPS(sf, ["Occ", "Emp", "Emp"]) isa UnitCellMPS
        sn = unitcell_siteinds(siteinds("Electron", 2; conserve_nfparity = true,
                                        conserve_sz = true), ["Up", "Emp"])
        @test UnitCellMPS(sn, ["Emp", "Up"]) isa UnitCellMPS
        @test_throws ErrorException UnitCellMPS(sn, ["Up", "Up"])
        # dense: only the cell tag
        sd = unitcell_siteinds(siteinds("S=1", 2))
        @test all(s -> hastags(s, "c=1") && !hasqns(s), sd)
        # errors
        @test_throws ErrorException unitcell_siteinds(siteinds("S=1/2", 2), QN("Sz", 1))
        @test_throws ErrorException unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = true),
                                                      QN("N", 1))
        @test_throws ErrorException unitcell_siteinds(siteinds("Fermion", 2; conserve_qns = true),
                                                      QN("Nf", 1))       # wrong modulus
        @test_throws ErrorException unitcell_siteinds(sd)                # already tagged
        s4 = [addtags(s, "a") for s in siteinds("S=1/2", 2)]             # four tags
        @test_throws ErrorException unitcell_siteinds(s4)
        @test_throws ErrorException unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = true),
                                                      ["Up"])
        @test_throws ErrorException UnitCellMPS(siteinds("S=1/2", 2), ["Up", "Up"])  # no tag
    end

    @testset "product states, $stype, L = $L" for stype in ("S=1/2", "S=1", "Electron"),
                                                   L in (1, 2, 3)
        states = Dict("S=1/2" => ["Up", "Dn"], "S=1" => ["Up", "Z0", "Dn"],
                      "Electron" => ["Up", "Dn", "UpDn", "Emp"])[stype]
        st = [states[mod1(ii, length(states))] for ii = 1 : L]
        for conserve in (false, true)
            sites = unitcell_siteinds(siteinds(stype, L; conserve_qns = conserve), st)
            psi = UnitCellMPS(sites, st)
            @test gauge_residual(psi) < 1e-14
            @test all(==(1), linkdims(psi))
            @test maxlinkdim(psi) == 1
            @test siteinds(psi) == sites
            @test correlation_length(psi) == 0
            @test norm(psi.C[1]) ≈ 1
        end
    end

    @testset "gauge fixing of random cells, L = $L, $elt" for L in (1, 2, 3),
                                                               elt in (Float64, ComplexF64)
        # dense
        sites = unitcell_siteinds(siteinds("S=1/2", L))
        psi = TNL._mixed_gauge("t", random_cell(sites, nothing, 7, elt), sites)
        @test gauge_residual(psi) < 1e-12
        @test canonical_errors(psi) < 1e-12
        @test ITensors.scalartype(psi.AL[1]) == elt          # real stays real
        # Sz (spin 1 in "Z0" for one site: spin 1/2 "Up" is the polarized sector)
        stype = L == 1 ? "S=1" : "S=1/2"
        st = L == 1 ? ["Z0"] : [isodd(ii) ? "Up" : "Dn" for ii = 1 : L]
        sites = unitcell_siteinds(siteinds(stype, L; conserve_qns = true), st)
        psi = TNL._mixed_gauge("t", random_cell(sites, sz_linkspaces(sites, st), 0, elt), sites)
        @test gauge_residual(psi) < 1e-12
        @test canonical_errors(psi) < 1e-12
        @test all(T -> isnothing(flux(T)) || TNL._iszero_qn(flux(T)),
                  [psi.AL[1], psi.AR[1], psi.C[1]])
        # Sz parity
        sites = unitcell_siteinds(siteinds("S=1/2", L; conserve_szparity = true))
        ls = [[QN("SzParity", 0, 2) => 2, QN("SzParity", 1, 2) => 3] for _ = 1 : L]
        psi = TNL._mixed_gauge("t", random_cell(sites, ls, 0, elt), sites)
        @test max(gauge_residual(psi), canonical_errors(psi)) < 1e-12
    end

    @testset "mixed_gauge! and the options of the gauge fixing, $(qn ? "Sz" : "dense")" for
            qn in (false, true)
        st = ["Up", "Dn"]
        sites = unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = qn), st)
        psi = TNL._mixed_gauge("t", random_cell(sites, qn ? sz_linkspaces(sites, st) : nothing,
                                                3, Float64), sites)
        for from in ("AR", "AL")
            phi = copy(psi)
            AL2, AR2 = phi.AL[2], phi.AR[2]
            from == "AR" ? (phi.AR[2] = 2 * AR2) : (phi.AL[2] = 2 * AL2)  # not canonical now
            @test mixed_gauge!(phi; from) === phi
            @test canonical_errors(phi) < 1e-12
            @test abs(inner(psi, phi)) ≈ 1 atol = 1e-10                  # the same state
        end
        @test_throws r"Unknown option" mixed_gauge!(copy(psi); tol = 1e-10)
        @test_throws r"from" mixed_gauge!(copy(psi); from = "C")
        # the constructor from the tensors of a cell, with the options of the gauge fixing
        l = [Index(4; tags = "Link,c=1,l=$ii") for ii = 1 : 2]
        A = [random_itensor(replacetags(l[2], "c=1", "c=0"), sites[1], l[1]),
             random_itensor(l[1], sites[2], l[2])]
        if !qn
            psiA = UnitCellMPS(A, sites; gauge_tol = 1e-13, gauge_maxiter = 500)
            @test canonical_errors(psiA) < 1e-12
            @test linkdims(psiA) == [4, 4]
        end
        @test_throws r"Unknown option" UnitCellMPS(A, sites; tol = 1e-13)
    end

    @testset "AKLT: exact correlation length and energy, L = $L" for L in (1, 2, 3)
        sites = unitcell_siteinds(siteinds("S=1", L))
        psi = TNL._mixed_gauge("t", aklt_cell(sites), sites)
        @test gauge_residual(psi) < 1e-13
        @test correlation_length(psi) ≈ 1 / log(3) rtol = 1e-8
        @test real(energy_per_cell(psi, aklt_os(L))) / L ≈ -2 / 3 atol = 1e-12
        H = UnitCellMPO(aklt_os(L), sites)
        @test UnitCellEnvs(psi, H).energy / L ≈ -2 / 3 atol = 1e-12
    end

    @testset "a cell that is not injective (GHZ)" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 1))
        l = Index(2; tags = "Link,c=1,l=1")
        A = ITensor(Float64, TNL._translate_cell(l, -1), sites[1], l)
        A[TNL._translate_cell(l, -1) => 1, sites[1] => 1, l => 1] = 1.0
        A[TNL._translate_cell(l, -1) => 2, sites[1] => 2, l => 2] = 1.0
        @test_throws r"not injective" TNL._mixed_gauge("t", CellVector([A]), sites)
        psi = TNL._mixed_gauge("t", CellVector([A]), sites; check_injective = false)
        @test correlation_length(psi) == Inf
    end

    @testset "random_unitcell_mps" begin
        for (stype, L, charge) in (("S=1/2", 2, nothing), ("S=1/2", 3, ["Up", "Dn", "Up"]),
                                   ("Electron", 2, ["Up", "Dn"]), ("S=1", 1, ["Z0"]))
            for conserve in (false, true)
                s0 = siteinds(stype, L; conserve_qns = conserve)
                sites = isnothing(charge) ? unitcell_siteinds(s0) :
                                            unitcell_siteinds(s0, charge)
                psi = random_unitcell_mps(ComplexF64, sites; linkdims = 6)
                @test ITensors.scalartype(psi.AL[1]) == ComplexF64
                @test all(<=(6), linkdims(psi))
                @test maxlinkdim(psi) > 1
                @test gauge_residual(psi) < 1e-12
                @test canonical_errors(psi) < 1e-12
                @test 0 < correlation_length(psi) < Inf
            end
        end
        sites = unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = true))
        psi = random_unitcell_mps(sites, ["Dn", "Up"]; linkdims = 4)
        @test maxlinkdim(psi) <= 4
        @test_throws ErrorException random_unitcell_mps(sites; linkdims = 0)
    end

    @testset "subspace_expand!" begin
        for conserve in (false, true), L in (1, 2)
            stype = (L == 1 && conserve) ? "S=1" : "S=1/2"
            sites = unitcell_siteinds(siteinds(stype, L; conserve_qns = conserve))
            psi = random_unitcell_mps(sites; linkdims = 3)
            sysenv = UnitCellEnvs(psi, UnitCellMPO(heisenberg_os(L), sites))
            e0 = sysenv.energy
            dims0 = linkdims(sysenv.psi)
            added = subspace_expand!(sysenv; expand_dim = 4, maxdim = 6)
            @test linkdims(sysenv.psi) == dims0 .+ added
            @test all(<=(4), added)
            @test all(<=(6), linkdims(sysenv.psi))
            @test sysenv.energy ≈ e0 atol = 1e-10            # the state does not change
            @test gauge_residual(sysenv.psi) < 1e-10
            @test canonical_errors(sysenv.psi) < 1e-10
        end
        # an eigenstate of the local terms: nothing to add
        sites = unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = true), ["Up", "Up"])
        sysenv = UnitCellEnvs(UnitCellMPS(sites, ["Up", "Up"]),
                              UnitCellMPO(heisenberg_os(2), sites))
        @test subspace_expand!(sysenv; maxdim = 8) == [0, 0]
        @test_throws ErrorException subspace_expand!(sysenv; maxdims = 8)
    end

    @testset "growth from an Sz product state: new sectors, one block each" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = true))
        sysenv = UnitCellEnvs(UnitCellMPS(sites, ["Up", "Dn"]),
                              UnitCellMPO(heisenberg_os(2), sites))
        e0 = sysenv.energy
        for _ = 1 : 3
            subspace_expand!(sysenv; maxdim = 8)
        end
        l = only(commoninds(sysenv.psi.AL[1], sysenv.psi.C[1]))
        @test length(space(l)) > 1
        @test length(unique(first.(space(l)))) == length(space(l))
        @test sysenv.energy ≈ e0 atol = 1e-12
        @test gauge_residual(sysenv.psi) < 1e-12
    end

    # after a growth with new sectors, the updated tensors must stay isometries (no QN block
    # of a new link may go missing in the regauge)
    @testset "growth, then the regauge: $name, $alg" for (name, stype, states, os) in (
            ("Heisenberg Sz", "S=1/2", ["Up", "Dn"], heisenberg_os(2)),
            ("Hubbard Nf Sz", "Electron", ["Up", "Dn"], hubbard_os(2, [1.0], 4.0))),
                                                          alg in ("qr", "polar")
        sites = unitcell_siteinds(siteinds(stype, 2; conserve_qns = true), states)
        sysenv = UnitCellEnvs(UnitCellMPS(sites, states), UnitCellMPO(os, sites))
        for round = 1 : 2
            subspace_expand!(sysenv; maxdim = 12)
            for ii = 1 : 2
                AL, AC, C = vumps_update_site(sysenv, ii; regauge_alg = alg)
                @test isometry_error(AL, only(commoninds(AL, C))) < 1e-12
            end
            vumps_iteration!(sysenv; regauge_alg = alg)
            vumps_iteration!(sysenv; update = "parallel", regauge_alg = alg)
            @test canonical_errors(sysenv.psi) < 1e-12
            @test gauge_residual(sysenv.psi) < 1e-10          # after the parallel update
        end
    end

    @testset "a growth that would split a degenerate group adds nothing (QNs)" begin
        sites = unitcell_siteinds(siteinds("Electron", 2; conserve_qns = true),
                                  QN(("Nf", 2, -1), ("Sz", 0)))
        H = UnitCellMPO(hubbard_os(2, [1.0], 0.0), sites)
        sysenv = UnitCellEnvs(UnitCellMPS(sites, ["Up", "Dn"]), H)
        for _ = 1 : 3
            subspace_expand!(sysenv; maxdim = 16, expand_dim = 16)
            vumps_iteration!(sysenv; update = "parallel")
        end
        @test linkdims(sysenv.psi) == [15, 15]
        @test subspace_expand!(sysenv; maxdim = 16) == [0, 0]
        @test all(>(0), subspace_expand!(sysenv; maxdim = 32))
    end

    @testset "truncate! of a state, $(qn ? "Sz" : "dense"), L = $L" for qn in (false, true),
                                                                        L in (1, 2, 3)
        # with Sz, the charge of the cell from alternating states (odd L: not zero)
        states = [isodd(ii) ? "Up" : "Dn" for ii = 1 : L]
        sites = unitcell_siteinds(siteinds("S=1/2", L; conserve_qns = qn), states)
        Random.seed!(L)
        psi = random_unitcell_mps(sites; linkdims = 8)
        w = truncate!(psi; maxdim = 4)
        @test all(<=(4), linkdims(psi))
        @test w >= 0
        @test gauge_residual(psi) < 1e-12
        @test canonical_errors(psi) < 1e-12
        # nothing to remove: unchanged
        psi2 = copy(psi)
        @test truncate!(psi2; cutoff = 0.0) == 0.0
        @test linkdims(psi2) == linkdims(psi)
        @test_throws r"Unknown option" truncate!(psi; tol = 1e-8)
    end

    @testset "truncation of a state and its environments" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2))
        H = UnitCellMPO(ising_os(2, 2.0), sites)
        Random.seed!(1)
        sysenv = UnitCellEnvs(random_unitcell_mps(sites; linkdims = 12), H)
        noerr(() -> vumps!(sysenv, VUMPSParams(; maxdim = 12, niter = 20, nexpand = 0,
                                                galerkin_tol = 1e-8, cutoff = 0.0);
                           outputlevel = 0))
        dims = linkdims(sysenv.psi)
        truncerr, removed = TNL._truncate!("vumps!", sysenv, 1e-8, 100; envs_tol = 1e-12,
                                           gauge_tol = 1e-14, gauge_maxiter = 1000)
        @test any(removed)
        @test truncerr <= 1e-8
        @test all(linkdims(sysenv.psi) .<= dims)
        @test gauge_residual(sysenv.psi) < 1e-12
        @test canonical_errors(sysenv.psi) < 1e-12
        @test sysenv.energy ≈ UnitCellEnvs(sysenv.psi, H).energy atol = 1e-10
        # maxdim alone, through truncate!
        @test truncate!(sysenv; maxdim = 3) >= 0
        @test all(<=(3), linkdims(sysenv.psi))
        @test sysenv.energy ≈ UnitCellEnvs(sysenv.psi, H).energy atol = 1e-10
        # nothing to remove: the state is not changed
        psi = sysenv.psi
        @test truncate!(sysenv; maxdim = 100, cutoff = 0.0) == 0.0
        @test sysenv.psi === psi
        @test_throws r"Unknown option" truncate!(sysenv; tol = 1e-8)
    end

    @testset "the algorithms need a cell of at least 2 sites" begin
        sites = unitcell_siteinds(siteinds("S=1", 1))
        psi = TNL._mixed_gauge("t", aklt_cell(sites), sites)
        sysenv = UnitCellEnvs(psi, UnitCellMPO(aklt_os(1), sites))
        @test_throws r"at least 2 sites" vumps_update_site(sysenv, 1)
        @test_throws r"at least 2 sites" vumps_iteration!(sysenv)
        @test_throws r"at least 2 sites" vumps!(sysenv, VUMPSParams(; maxdim = 4, niter = 4))
        params = DMRGParams(; maxdim = [4], nsweeps = [2])
        @test_throws r"at least 2 sites" idmrg!(sysenv, params, 1)
        @test_throws r"at least 2 sites" idmrg!(sysenv, params, 2)
        @test_throws r"at least 2 sites" update_position!(sysenv, eig_solver, 1, 1, "left")
        @test galerkin_error(sysenv) < 1e-12                 # measurements still work
    end
end
