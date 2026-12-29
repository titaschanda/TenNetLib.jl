# Ground state of the infinite Heisenberg chain with two-site iDMRG, finished with VUMPS; see
# the tutorial "Tutorial: iDMRG, then VUMPS" of the documentation.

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
    params = DMRGParams(; maxdim = [32, 64, 128], nsweeps = [20, 20, 40], cutoff = 1e-12)
    swdata = idmrg!(sysenv, params, 2; energy_err_goal = 1e-10)
    energy_idmrg = sysenv.energy / L

    err = galerkin_error(sysenv)
    data = vumps!(sysenv, VUMPSParams(; maxdim = 128, niter = 200, cutoff = 1e-12,
                                      galerkin_tol = 1e-8))
    energy = sysenv.energy / L
    psi = getpsi(sysenv)
    println(energy_idmrg, "  ", energy, "  ", maxlinkdim(psi))
end
