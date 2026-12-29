# Unit-cell (infinite) MPS: the infinite MPO from OpStrings against finite MPOs, and the
# fixed-point environments against energies computed by brute force

include("helpers.jl")

@testset "Unit-cell MPS: MPO and environments" begin

    @testset "UnitCellMPO against finite MPOs" begin
        # spins: long range, three-site terms, two operators on one site, complex couplings
        for L in (1, 2, 3), conserve in (false, true)
            st = [isodd(ii) ? "Up" : "Dn" for ii = 1 : L]
            sites = unitcell_siteinds(siteinds("S=1/2", L; conserve_qns = conserve), st)
            os = heisenberg_os(L; J = [1.0, 0.3], field = 0.1)
            for j = 1 : L
                os += 0.2, "Sz" => j, "Sz" => j + 2, "Sz" => j + 3
                os += 0.1im, "S+" => j, "S-" => j + 2 * L
                os += -0.1im, "S-" => j, "S+" => j + 2 * L
                os += 0.05, "S+" => j, "S-" => j, "Sz" => j + 1     # two operators on site j
            end
            H = UnitCellMPO(os, sites)
            @test length(H) == L && siteinds(H) == sites
            @test length(linkdims(H)) == L
            n = min(2 * L + 3, 7)
            @test norm(window_operator(H, n) - window_reference(os, sites, n)) < 1e-12
        end
        # fermions with strings across cells
        sites = unitcell_siteinds(siteinds("Electron", 2; conserve_qns = true), ["Up", "Dn"])
        os = hubbard_os(2, [1.0, 0.0, 0.4], 4.0)
        H = UnitCellMPO(os, sites)
        @test norm(window_operator(H, 5) - window_reference(os, sites, 5)) < 1e-12
        # products of operators on one site (AKLT)
        sites = unitcell_siteinds(siteinds("S=1", 1))
        H = UnitCellMPO(aklt_os(1), sites)
        @test norm(window_operator(H, 4) - window_reference(aklt_os(1), sites, 4)) < 1e-12
        # compression: an exponential decay needs 3 channels
        sites = unitcell_siteinds(siteinds("S=1/2", 1))
        os = OpStrings()
        for r = 1 : 30
            os += 0.5^r, "Sz" => 1, "Sz" => 1 + r
        end
        @test linkdims(UnitCellMPO(os, sites)) == [3]
        @test linkdims(UnitCellMPO(os, sites; cutoff = 0.0)) == [32]
        # errors
        sites = unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = true))
        bad = OpStrings(); bad += 1.0, "Sz" => 3, "Sz" => 4         # starts outside the cell
        @test_throws r"start in the cell" UnitCellMPO(bad, sites)
        bad = OpStrings(); bad += 1.0, "S+" => 1                     # non-zero flux
        @test_throws r"flux" UnitCellMPO(bad, sites)
        bad = OpStrings(); bad += 0.5, "Sz" => 1; bad += -0.5, "Sz" => 1
        @test_throws r"No non-zero term" UnitCellMPO(bad, sites)
        @test_throws r"cell tag" UnitCellMPO(heisenberg_os(2), siteinds("S=1/2", 2))
        dsites = unitcell_siteinds(siteinds("S=1/2", 2))
        ITensors.enable_auto_fermion()
        try
            @test_throws r"auto_fermion" UnitCellMPO(heisenberg_os(2), dsites)
        finally
            ITensors.disable_auto_fermion()
        end
    end

    @testset "environments: the energy, L = $L, $elt" for L in (1, 2, 3),
                                                          elt in (Float64, ComplexF64)
        for conserve in (false, true)
            stype = (L == 1 && conserve) ? "S=1" : "S=1/2"
            st = stype == "S=1" ? ["Z0"] : [isodd(ii) ? "Up" : "Dn" for ii = 1 : L]
            sites = unitcell_siteinds(siteinds(stype, L; conserve_qns = conserve), st)
            A = conserve ? random_cell(sites, sz_linkspaces(sites, st), 0, elt) :
                           random_cell(sites, nothing, 6, elt)
            psi = TNL._mixed_gauge("t", A, sites)
            os = heisenberg_os(L; J = [1.0, 0.0, 0.2], field = 0.1)
            H = UnitCellMPO(os, sites)
            _, eL = TNL._left_environments(psi, H, nothing; tol = 1e-13)
            _, eR = TNL._right_environments(psi, H, nothing; tol = 1e-13)
            eref = real(energy_per_cell(psi, os))
            @test eL ≈ eref atol = 1e-10
            @test eR ≈ eref atol = 1e-10
            @test UnitCellEnvs(psi, H).energy ≈ eref atol = 1e-10
        end
    end

    @testset "environments: a constant shift of the Hamiltonian" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = true))
        psi = random_unitcell_mps(sites; linkdims = 4)
        os = heisenberg_os(2)
        shifted = copy(os)
        for j = 1 : 2
            shifted += (0.7, "Id" => j)
        end
        s1 = UnitCellEnvs(psi, UnitCellMPO(os, sites))
        s2 = UnitCellEnvs(psi, UnitCellMPO(shifted, sites))
        @test s2.energy - s1.energy ≈ 1.4 atol = 1e-12
        @test galerkin_error(s2) ≈ galerkin_error(s1) atol = 1e-12
    end

    @testset "environments: an MPO with a geometric tail" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 1))
        os = OpStrings()
        for r = 1 : 30
            os += 0.5^r, "Sz" => 1, "Sz" => 1 + r
        end
        H = UnitCellMPO(os, sites)
        @test linkdims(H) == [3]
        psi = random_unitcell_mps(sites; linkdims = 5)
        # the compressed MPO continues the geometric series beyond r = 30: about 1e-10
        @test UnitCellEnvs(psi, H).energy ≈ real(energy_per_cell(psi, os)) atol = 1e-9
    end

    @testset "environments: fermions, strings across the cell edge" begin
        sites = unitcell_siteinds(siteinds("Electron", 2; conserve_qns = true), ["Up", "Dn"])
        os = hubbard_os(2, [1.0, 0.0, 0.4], 4.0)
        psi = random_unitcell_mps(sites; linkdims = 6)
        H = UnitCellMPO(os, sites)
        @test UnitCellEnvs(psi, H).energy ≈ real(energy_per_cell_fermions(psi, os)) atol = 1e-10
    end

    @testset "environments: errors" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2))
        other = unitcell_siteinds(siteinds("S=1/2", 2))
        psi = UnitCellMPS(sites, ["Up", "Dn"])
        @test_throws r"different sites" UnitCellEnvs(psi, UnitCellMPO(heisenberg_os(2), other))
        @test_throws r"Unknown option" UnitCellEnvs(psi, UnitCellMPO(heisenberg_os(2), sites);
                                                    tol = 1e-8)
    end
end
