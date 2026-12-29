# Ground state of the Heisenberg chain with Clifford-augmented DMRG (CA-DMRG).
# The code of the tutorial docs/src/camps/tutorial_dmrg.md.
# Run it with `julia camps_dmrg.jl`.

using ITensors, ITensorMPS, TenNetLib

let
    N = 64
    sites = siteinds("S=1/2", N)

    os = OpStrings()
    for j = 1 : N - 1
        os += 1.0, "Sz" => j, "Sz" => j + 1
        os += 0.5, "S+" => j, "S-" => j + 1
        os += 0.5, "S-" => j, "S+" => j + 1
    end

    psi0 = random_mps(sites; linkdims = 4)

    params = DMRGParams(; maxdim = [16, 32, 64, 128],
                        nsweeps = [4, 4, 6, 6],
                        cutoff = 1e-12,
                        noise = 1e-4,
                        noisedecay = 2,
                        disable_noise_after = 3)

    energy, phi, circuit = clifford_dmrg(psi0, os, params; clifford_startdim = 32)

    sz = measure(Float64, circuit, phi, "Sz")
    czz = measure(Float64, circuit, phi, ["Sz" => N ÷ 2, "Sz" => N ÷ 2 + 1])

    println(energy, "  ", length(circuit), "  ", maxlinkdim(phi))
end
