# Ground state of the infinite Heisenberg chain with two-site iDMRG, then VUMPS.
# The code of the tutorial docs/src/ucmps/tutorial_idmrg.md.
# Run it with `julia idmrg.jl`.

using ITensors, ITensorMPS, TenNetLib

let
    L = 2
    sites = siteinds("S=1/2", L; conserve_qns = true)
    sites = unitcell_siteinds(sites)

    os = OpStrings()
    for j = 1 : L
        os += 1.0, "Sz" => j, "Sz" => j + 1
        os += 0.5, "S+" => j, "S-" => j + 1
        os += 0.5, "S-" => j, "S+" => j + 1
    end

    H = UnitCellMPO(os, sites)

    psi0 = random_unitcell_mps(sites; linkdims = 8)

    params = DMRGParams(; maxdim = [32, 64, 128],
                        nsweeps = [20, 20, 40],
                        cutoff = 1e-12)

    energy_idmrg, psi_idmrg = idmrg2(psi0, H, params; energy_err_goal = 1e-10)

    params_vumps = VUMPSParams(; maxdim = 128,
                               niter = 400,
                               cutoff = 1e-12,
                               galerkin_tol = 1e-6)

    energy, psi = vumps(psi_idmrg, H, params_vumps)

    println(energy_idmrg, "  ", energy, "  ", maxlinkdim(psi))
end
