# Time evolution of the Néel state with a Clifford-augmented MPS.
# The code of the tutorial docs/src/camps/tutorial_tdvp.md.
# Run it with `julia camps_tdvp.jl`.

using ITensors, ITensorMPS, TenNetLib

let
    N = 32
    sites = siteinds("S=1/2", N)

    os = OpStrings()
    for j = 1 : N - 1
        os += 1.0, "Sz" => j, "Sz" => j + 1
        os += 0.5, "S+" => j, "S-" => j + 1
        os += 0.5, "S-" => j, "S+" => j + 1
    end

    neel = [isodd(n) ? "Up" : "Dn" for n = 1 : N]
    psi0 = MPS(sites, neel)

    dt = 0.05
    engine = CliffordTDVPEngine(psi0, os)
    for step = 1 : 100
        tdvpsweep!(engine, -im * dt; nsite = 2, maxdim = 128, cutoff = 1e-12,
                   outputlevel = 0)
        step % 10 == 0 && clifford_disentangle!(engine; outputlevel = 0)

        sz = measure(Float64, engine, "Sz")
        ms = 0.0
        for j = 1 : N
            ms += (-1)^(j + 1) * sz[j] / N
        end

        t = abstime(engine)
        circuit = getcircuit(engine)
        println(t, "  ", ms, "  ", length(circuit))
    end
end
