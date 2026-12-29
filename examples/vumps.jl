# Ground state of the infinite Heisenberg chain with VUMPS; see the tutorial "Tutorial: the
# Heisenberg chain with VUMPS" of the documentation.

using ITensors, ITensorMPS, TenNetLib

let
    L = 2
    sites = unitcell_siteinds(siteinds("S=1/2", L; conserve_qns = true))

    os = OpStrings()
    for j = 1 : L
        os += 1.0, "Sz" => j, "Sz" => j + 1
        os += 0.5, "S+" => j, "S-" => j + 1
        os += 0.5, "S-" => j, "S+" => j + 1
    end
    H = UnitCellMPO(os, sites)

    psi0 = random_unitcell_mps(sites; linkdims = 8)
    sysenv = UnitCellEnvs(psi0, H)
    params = VUMPSParams(; maxdim = [32, 64, 128], niter = [100, 100, 400], cutoff = 1e-12,
                         galerkin_tol = 1e-8, expand_cutoff = 1e-8)
    data = vumps!(sysenv, params)

    energy = sysenv.energy / L
    psi = getpsi(sysenv)

    S = entanglement_entropy(psi, L)
    xi = correlation_length(psi)
    phi = make_finite_mps(psi, 40)
    czz = [measure(Float64, phi, ["Sz" => 2, "Sz" => 2 + r]) for r = 1 : 30]
    println(energy, "  ", S, "  ", xi)
end
