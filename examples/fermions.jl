# Ground state of the Hubbard chain by two-site DMRG, and its Green's function.
# The code of the tutorial docs/src/mps/tutorial_fermions.md.
# Run it with `julia fermions.jl`.

using ITensors, ITensorMPS, TenNetLib

let
    N = 32
    t = 1.0
    U = 4.0
    sites = siteinds("Electron", N; conserve_qns = true)

    os = OpStrings()
    for j = 1 : N - 1
        os += -t, "Cdagup" => j, "Cup" => j + 1
        os += -t, "Cdagup" => j + 1, "Cup" => j
        os += -t, "Cdagdn" => j, "Cdn" => j + 1
        os += -t, "Cdagdn" => j + 1, "Cdn" => j
    end

    for j = 1 : N
        os += U, "Nupdn" => j
    end

    H = MPO(os, sites)

    neel = [isodd(j) ? "Up" : "Dn" for j = 1 : N]
    psi0 = random_mps(sites, neel; linkdims = 8)

    params = DMRGParams(; maxdim = [64, 128, 256],
                        nsweeps = [4, 4, 4],
                        cutoff = 1e-12,
                        noise = [1e-4, 1e-6, 0.0],
                        noisedecay = 2.0,
                        disable_noise_after = [3, 3, -1])

    energy, psi = dmrg2(psi0, H, params)

    # single-particle Green's function <Cdagup_1 Cup_j>
    G = zeros(ComplexF64, N)
    for j = 1 : N
        G[j] = measure(psi, ["Cdagup" => 1, "Cup" => j])
    end
end
