# Ground state of the Heisenberg chain on a binary tree tensor network.
# The code of the tutorial docs/src/lftn/tutorial_dmrg.md.
# Run it with `julia lftn_dmrg.jl`.

using ITensors, ITensorMPS, TenNetLib

let
    N = 32
    sites = siteinds("S=1/2", N; conserve_qns = true)

    os = OpStrings()
    for j = 1 : N - 1
        os += 1.0, "Sz" => j, "Sz" => j + 1
        os += 0.5, "S+" => j, "S-" => j + 1
        os += 0.5, "S-" => j, "S+" => j + 1
    end

    psi0 = random_bttn(sites; linkdims = 32, qn = QN("Sz", 0))

    H = BTTNO(os, psi0)

    params = DMRGParams(; maxdim = [32, 64, 128],
                        nsweeps = [5, 5, 5],
                        cutoff = 1e-12,
                        noise = [1e-3, 1e-5, 1e-5],
                        noisedecay = 2.0,
                        disable_noise_after = [4, 4, 3])

    energy, psi = dmrg1(psi0, H, params)
end
