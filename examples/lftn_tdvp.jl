# A spin raised in the middle of the Heisenberg chain, evolved on a binary tree.
# The code of the tutorial docs/src/lftn/tutorial_tdvp.md.
# Run it with `julia lftn_tdvp.jl`.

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

    # ground state in the sector Sz = 0
    psi0 = random_bttn(sites; linkdims = 32, qn = QN("Sz", 0))

    H = BTTNO(os, psi0)

    params = DMRGParams(; maxdim = [32, 64],
                        nsweeps = [5, 5],
                        cutoff = 1e-12,
                        noise = [1e-3, 1e-5],
                        noisedecay = 2.0,
                        disable_noise_after = [4, 4])

    energy, psi = dmrg1(psi0, H, params; outputlevel = 0)

    # one spin raised in the middle of the chain
    Splus = op("S+", sites, N ÷ 2)
    phi0 = apply(Splus, psi; normalize = true)

    # the link between the two top nodes: half chain against half chain
    top = numlayers(phi0)
    link = LFTNLink((top, 1), (top, 2))

    dt = 0.05
    engine = TDVPEngine(phi0, H)
    for step = 1 : 100
        # before steps 1, 11, 21, ...: up to 4 more states on each link
        if step % 10 == 1
            krylov_extend!(engine; extension_applyH_maxdim = 64,
                           extension_maxdim = 4, outputlevel = 0)
        end

        tdvpsweep!(engine, -im * dt; outputlevel = 0)

        psi_t = getpsi(engine)
        sz = measure(Float64, psi_t, "Sz")
        S = entanglement_entropy(psi_t, link)

        t = abstime(engine)
        println(t, "  ", sz[N ÷ 2], "  ", S)
    end
end
