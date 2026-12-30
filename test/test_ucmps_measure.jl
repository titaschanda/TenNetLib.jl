# Unit-cell (infinite) MPS: measurements (make_finite_mps, measure, entanglement_entropy,
# bond_spectrum, transfer_matrix, correlation_length(s), inner, enlarge_cell) against values
# computed by brute force

include("helpers.jl")

const quiet = (; outputlevel = 0)

# A state from a short iDMRG run (its accuracy does not matter here)
function swept_state(sites, os; maxdim = 8, seed = 1, elt = Float64)
    Random.seed!(seed)
    psi0 = random_unitcell_mps(elt, sites; linkdims = 4)
    _, psi = noerr(() -> idmrg2(psi0, UnitCellMPO(os, sites),
                                DMRGParams(; maxdim = [maxdim], nsweeps = [6], cutoff = 1e-12);
                                quiet...))
    return psi
end

# Three-site cell with Sz conserved and one up spin more per cell: inequivalent sites
heis3() = unitcell_siteinds(siteinds("S=1/2", 3; conserve_qns = true), ["Up", "Up", "Dn"])

@testset "Unit-cell MPS: measurements" begin

    # operators that keep the QNs with Sz conserved; also Sx without QNs
    @testset "the window: one-site values and correlations, $name" for (name, sites, os, ops) in (
            ("Heisenberg Sz L = 3", heis3(), heisenberg_os(3), ("Sz",)),
            ("Ising dense L = 2", unitcell_siteinds(siteinds("S=1/2", 2)), ising_os(2, 1.5),
             ("Sz", "Sx")))
        psi = swept_state(sites, os)
        L = length(psi)
        N = 2L + 1
        for c in (1, L + 1, N)
            phi = make_finite_mps(psi, N; ortho_center = c)
            @test length(phi) == N + 2
            @test norm(phi) ≈ 1 atol = 1e-10
            for j = 1 : N, o in ops
                @test measure(phi, o, j + 1) ≈ expect_ops(psi, [o => j]) atol = 1e-10
            end
            pairs = [("Sz", 1, "Sz", 2), ("Sz", 1, "Sz", N), ("S+", 1, "S-", L + 2)]
            "Sx" in ops && push!(pairs, ("Sx", 2, "Sx", N))
            for (o1, j1, o2, j2) in pairs
                @test measure(phi, [o1 => j1 + 1, o2 => j2 + 1]) ≈
                      expect_ops(psi, [o1 => j1, o2 => j2]) atol = 1e-10
            end
        end
    end

    @testset "the window: fermions, the energy per cell of the Hubbard chain" begin
        sites = unitcell_siteinds(siteinds("Electron", 2; conserve_qns = true), ["Up", "Dn"])
        os = hubbard_os(2, [1.0, 0.3], 4.0)
        psi = swept_state(sites, os; maxdim = 12)
        phi = make_finite_mps(psi, 5)
        e = sum(t -> t.coeff * measure(phi, [x.first => x.second + 1 for x in t.ops]), os)
        @test e ≈ UnitCellEnvs(psi, UnitCellMPO(os, sites)).energy atol = 1e-9
        @test e ≈ energy_per_cell_fermions(psi, os) atol = 1e-9
    end

    @testset "the window: its entanglement is that of the infinite state" begin
        psi = swept_state(heis3(), heisenberg_os(3))
        phi = make_finite_mps(psi, 7)
        for b = 0 : 7                                   # bond b of the chain
            bc = mod1(b, 3)                             # the same bond of the cell
            @test entanglement_entropy(phi, b + 1) ≈ entanglement_entropy(psi, bc) atol = 1e-10
            s1 = bond_spectrum(phi, b + 1; by_charge = true)
            s2 = bond_spectrum(psi, bc; by_charge = true)
            d1 = Dict(q => sort(v) for (q, v) in s1 if sum(v) > 1e-14)
            d2 = Dict(q => sort(v) for (q, v) in s2 if sum(v) > 1e-14)
            @test keys(d1) == keys(d2)
            @test all(q -> isapprox(d1[q], d2[q]; atol = 1e-10), keys(d2))
        end
    end

    @testset "the window: a complex state, dense" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2))
        os = OpStrings()
        for j = 1 : 2
            os += 0.5 * exp(0.3im), "S+" => j, "S-" => j + 1
            os += 0.5 * exp(-0.3im), "S-" => j, "S+" => j + 1
            os += 0.4, "Sz" => j, "Sz" => j + 1
        end
        psi = swept_state(sites, os; elt = ComplexF64)
        phi = make_finite_mps(psi, 4; ortho_center = 2)
        @test measure(phi, ["S+" => 2, "S-" => 4]) ≈
              expect_ops(psi, ["S+" => 1, "S-" => 3]) atol = 1e-10
        @test_throws r"at least one site" make_finite_mps(psi, 0)
        @test_throws r"ortho_center" make_finite_mps(psi, 4; ortho_center = 5)
        @test_throws r"ortho_center" make_finite_mps(psi, 4; ortho_center = 0)
    end

    @testset "measure on one site, $name" for (name, sites, os, o) in (
            ("Heisenberg Sz L = 3", heis3(), heisenberg_os(3), "Sz"),
            ("Ising dense L = 2", unitcell_siteinds(siteinds("S=1/2", 2)), ising_os(2, 1.5),
             "Sx"))
        psi = swept_state(sites, os)
        L = length(psi)
        for j = 1 : L
            v = measure(psi, o, j)
            @test v isa ComplexF64
            @test v ≈ expect_ops(psi, [o => j]) atol = 1e-10
            @test measure(psi, o, j + L) ≈ v atol = 1e-12            # any site of the chain
            @test measure(psi, o, j - 2L) ≈ v atol = 1e-12
        end
        # one up spin more per cell
        name == "Heisenberg Sz L = 3" &&
            @test sum(j -> real(measure(psi, "Sz", j)), 1 : L) ≈ 0.5 atol = 1e-10
    end

    @testset "the other forms of measure point to make_finite_mps" begin
        psi = swept_state(heis3(), heisenberg_os(3))
        msg = r"make_finite_mps"
        o = op("Sz", psi.sites[1])
        @test_throws msg measure(Float64, psi, "Sz", 1)
        @test_throws msg measure(ComplexF64, psi, "Sz", 1)
        @test_throws msg measure(psi, "Sz")
        @test_throws msg measure(Float64, psi, "Sz"; sites = 1 : 2)
        @test_throws msg measure(Float64, psi, o)
        @test_throws msg measure(psi, o)
        @test_throws msg measure(Float64, psi, [o])
        @test_throws msg measure(psi, [o])
        @test_throws msg measure(psi, ["Sz" => 1, "Sz" => 2])
        @test_throws msg measure(psi, ["Sz" => 1, "Sz" => 2]; isfermions = false)
        @test_throws msg measure(Float64, psi, ["Sz" => 1, "Sz" => 2]; isfermions = false)
    end

    @testset "entanglement_entropy and bond_spectrum, $(qn ? "Sz" : "dense")" for qn in (false, true)
        sites = unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = qn))
        psi = swept_state(sites, heisenberg_os(2))
        S = entanglement_entropy(psi)
        @test length(S) == 2
        @test entanglement_entropy(psi; bonds = [2, 1]) ≈ [S[2], S[1]]
        for b in (0, 3, -1)
            @test_throws r"outside of the bonds" entanglement_entropy(psi, b)
            @test_throws r"outside of the bonds" bond_spectrum(psi, b)
        end
        for b = 1 : 2
            p = bond_spectrum(psi, b)
            @test sum(p) ≈ 1 atol = 1e-12
            @test S[b] ≈ entropy_of(p) atol = 1e-12
        end
        @test length(bond_spectrum(psi)) == 2
        if qn
            for b = 1 : 2
                byq = bond_spectrum(psi, b; by_charge = true)
                @test sort(vcat(last.(byq)...)) ≈ sort(bond_spectrum(psi, b))
            end
            @test length(bond_spectrum(psi; bonds = [1], by_charge = true)) == 1
        else
            @test_throws r"by_charge" bond_spectrum(psi, 1; by_charge = true)
        end
    end

    @testset "transfer_matrix: the fixed point and the correlation length, $(qn ? "Sz" : "dense")" for qn in (false, true)
        sites = unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = qn))
        psi = swept_state(sites, heisenberg_os(2; J = [1.0, 0.3]))
        T, x0 = transfer_matrix(psi)
        a = TNL._held(psi.AL[2], TNL._shared_ind("t", psi.AL[2], psi.AL[3]))
        Id = TNL._env_identity(a)
        @test norm(T(Id) - Id) < 1e-10                    # AL: the identity on the left
        @test hassameinds(T(x0), x0)
        vals, _, _ = TNL.eigsolve(T, x0, 2, :LM; ishermitian = false, tol = 1e-12)
        @test abs(vals[1]) ≈ 1 atol = 1e-10
        @test -2 / log(abs(vals[2])) ≈ correlation_length(psi) rtol = 1e-6
    end

    @testset "transfer_matrix: QN sectors, two states, errors" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = true))
        psi = swept_state(sites, heisenberg_os(2))
        T, x0 = transfer_matrix(psi; sector = QN("Sz", 2))
        @test flux(x0) == QN("Sz", 2)
        @test flux(T(x0)) == QN("Sz", 2)
        vals, _, _ = TNL.eigsolve(T, x0, 1, :LM; ishermitian = false, tol = 1e-12)
        @test abs(vals[1]) < 1 - 1e-6                     # not the fixed point
        @test_throws r"flux" transfer_matrix(psi; sector = QN("Sz", 1))
        # two states: the overlap per cell
        phi = swept_state(sites, heisenberg_os(2; J = [1.0, 0.6]); seed = 2)
        T, x0 = transfer_matrix(psi, phi)
        vals, _, _ = TNL.eigsolve(T, x0, 1, :LM; ishermitian = false, tol = 1e-12)
        @test abs(vals[1]) < 1 - 1e-6
        # errors
        dense = swept_state(unitcell_siteinds(siteinds("S=1/2", 2)), heisenberg_os(2))
        @test_throws r"needs states with QNs" transfer_matrix(dense; sector = QN("Sz", 2))
        @test_throws r"same sites" transfer_matrix(dense, psi)
    end

    @testset "correlation lengths: brute force, dense" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2))
        psi = swept_state(sites, heisenberg_os(2; J = [1.0, 0.3]))
        T, x0 = transfer_matrix(psi)
        a, b = inds(x0)
        M = zeros(ComplexF64, dim(a) * dim(b), dim(a) * dim(b))
        for i = 1 : dim(a), j = 1 : dim(b)
            y = T(onehot(a => i, b => j))
            M[:, (j - 1) * dim(a) + i] = vec(Array(y, a, b))
        end
        mags = sort(abs.(eigvals(M)); rev = true)
        @test mags[1] ≈ 1 atol = 1e-10
        xi = correlation_lengths(psi; n = 3)
        @test xi ≈ [-2 / log(r) for r in mags[2 : 4]] rtol = 1e-6
        @test correlation_length(psi) ≈ xi[1]
        @test issorted(xi; rev = true)
    end

    @testset "correlation lengths by QN sector" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = true))
        psi = swept_state(sites, heisenberg_os(2; J = [1.0, 0.3]))
        q = QN("Sz", 2)
        T, x0 = transfer_matrix(psi; sector = q)
        vals, _, _ = TNL.eigsolve(T, x0, 1, :LM; ishermitian = false, tol = 1e-12)
        @test correlation_length(psi; sector = q) ≈ -2 / log(abs(vals[1])) rtol = 1e-6
        xi = correlation_lengths(psi; sector = q, n = 3)
        @test length(xi) == 3 && issorted(xi; rev = true)
        @test xi[1] ≈ correlation_length(psi; sector = q)
        # a product state: no correlations
        prod = UnitCellMPS(sites, ["Up", "Dn"])
        @test correlation_length(prod) == 0
        @test isempty(correlation_lengths(prod; n = 2))
        @test_throws r"positive" correlation_lengths(psi; n = 0)
        # a sector without vectors on the bond: no correlations
        @test correlation_length(psi; sector = QN("Sz", 1)) == 0
        @test isempty(correlation_lengths(psi; sector = QN("Sz", 1), n = 2))
        @test correlation_length(prod; sector = QN("Sz", 2)) == 0
    end

    @testset "inner of two states, and of a UnitCellMPO" begin
        sites = unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = true))
        H = UnitCellMPO(heisenberg_os(2), sites)
        psi = swept_state(sites, heisenberg_os(2); seed = 1)
        phi = swept_state(sites, heisenberg_os(2; J = [1.0, 0.6]); seed = 2)
        @test abs(inner(psi, psi)) ≈ 1 atol = 1e-10
        o = inner(psi, phi)
        @test abs(o) < 1 - 1e-6
        @test inner(phi, psi) ≈ conj(o) atol = 1e-10
        @test inner(psi, H, psi) ≈ UnitCellEnvs(psi, H).energy / 2 atol = 1e-10
        @test inner(phi, H, phi) > inner(psi, H, psi)       # psi: ground state of H
        @test inner(psi, H, copy(psi)) ≈ inner(psi, H, psi)
        @test_throws r"same state" inner(psi, H, phi)
        other = unitcell_siteinds(siteinds("S=1/2", 2; conserve_qns = true))
        @test_throws r"same sites" inner(psi, UnitCellMPO(heisenberg_os(2), other), psi)
        @test_throws r"same sites" inner(psi, enlarge_cell(psi, 2))
    end

    # inequivalent sites, so that a wrong mapping of the sites shows: three sites with one
    # up spin more per cell (Sz), or the Ising chain measured with Sx (dense)
    @testset "enlarge_cell, $(qn ? "Sz" : "dense"), k = $k" for (qn, k) in ((false, 2), (true, 3))
        sites, os, o = qn ? (heis3(), heisenberg_os(3; J = [1.0, 0.3]), "Sz") :
                            (unitcell_siteinds(siteinds("S=1/2", 2)), ising_os(2, 1.5), "Sx")
        L = length(sites)
        H = UnitCellMPO(os, sites)
        psi = swept_state(sites, os)
        psik, Hk = enlarge_cell(psi, k), enlarge_cell(H, k)
        n = k * L
        @test length(psik) == n && length(Hk) == n
        @test siteinds(psik) == siteinds(Hk)
        @test gauge_residual(psik) < 1e-10
        vals = [real(measure(psi, o, j)) for j = 1 : L]
        qn && @test maximum(vals) - minimum(vals) > 1e-3       # the sites differ
        for j = 1 : n
            @test measure(psik, o, j) ≈ vals[mod1(j, L)] atol = 1e-12
            @test entanglement_entropy(psik, j) ≈ entanglement_entropy(psi, mod1(j, L)) atol = 1e-12
        end
        @test correlation_length(psik) ≈ correlation_length(psi) rtol = 1e-6
        @test inner(psik, Hk, psik) ≈ inner(psi, H, psi) atol = 1e-10
        @test inner(psik, enlarge_cell(psi, k)) ≈ 1 atol = 1e-10   # two copies
        phi1, phik = make_finite_mps(psi, 7), make_finite_mps(psik, 7)
        @test measure(phik, [o => 2, o => 7]) ≈ measure(phi1, [o => 2, o => 7]) atol = 1e-12
        # the algorithms run on the large cell. With the parallel update, all the sites see
        # the same environments, so VUMPS repeats the iterations of the original cell (the
        # sequential update need not lower the energy in its first iterations)
        sysenv, small = UnitCellEnvs(psik, Hk), UnitCellEnvs(psi, H)
        @test sysenv.energy / n ≈ inner(psi, H, psi) atol = 1e-10
        params = VUMPSParams(; maxdim = 8, niter = 4)
        noerr(() -> vumps!(sysenv, params; update = "parallel", quiet...))
        noerr(() -> vumps!(small, params; update = "parallel", quiet...))
        @test sysenv.energy / n ≈ small.energy / L atol = 1e-7
        e, _ = noerr(() -> idmrg2(psik, Hk, DMRGParams(; maxdim = [8], nsweeps = [2]); quiet...))
        @test e <= inner(psi, H, psi) + 1e-6
        @test enlarge_cell(psi, 1).AL[1] == psi.AL[1]
    end

    @testset "enlarge_cell: fermions across the cells, and errors" begin
        sites = unitcell_siteinds(siteinds("Electron", 2; conserve_qns = true), ["Up", "Dn"])
        os = hubbard_os(2, [1.0, 0.3], 4.0)
        H = UnitCellMPO(os, sites)
        psi = swept_state(sites, os; maxdim = 12)
        psi2 = enlarge_cell(psi, 2)
        @test inner(psi2, enlarge_cell(H, 2), psi2) ≈ inner(psi, H, psi) atol = 1e-9
        @test_throws r"positive" enlarge_cell(psi, 0)
        s = unitcell_siteinds([Index(2, "S=1/2,Site"), Index(2, "S=1/2,Site")])
        @test_throws r"tag `n=`" enlarge_cell(UnitCellMPS(s, ["Up", "Dn"]), 2)
    end
end
