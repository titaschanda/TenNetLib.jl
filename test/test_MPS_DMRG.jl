include(joinpath("lftn", "common.jl"))

# The whole MPS as a dense vector, in the basis of `ed_matrix` on the dense sites `sd`
function mps_vector(psi::MPS, sd::Vector{<:Index})::Vector
    T = ITensor(1.0)
    for n = 1 : length(psi)
        T *= removeqns(psi[n])
    end
    C = combiner(sd...)
    return Array(T * C, combinedind(C))
end

# The Hamiltonian in each of the forms accepted by the MPS code
function hamiltonians(terms, s)
    half = length(terms) ÷ 2
    return [("MPO from OpSum", MPO(opsum(terms), s)),
            ("MPO from OpStrings", MPO(opstrings(terms), s)),
            ("CouplingModel", coupling_model(terms, s)),
            ("Vector{MPO}", MPO[MPO(opsum(terms[1 : half]), s),
                                MPO(opsum(terms[half + 1 : end]), s)])]
end

entanglement(p) = -sum(x -> x > 0 ? x * log(x) : 0.0, p)

@testset "MPS: DMRG" begin
    N = 8
    models = [("S=1/2", heisenberg(N; J2 = 0.3), [("Sz", 0.0)],
               [isodd(n) ? "Up" : "Dn" for n = 1 : N]),
              ("Fermion", complex_fermions(N), [("N", N / 2)],
               [isodd(n) ? "Occ" : "Emp" for n = 1 : N])]

    @testset "Ground states against exact diagonalization ($sitetype, qn = $useqn)" for
        (sitetype, terms, sector, state) in models, useqn in (true, false)

        Random.seed!(1234)
        s = siteinds(sitetype, N; conserve_qns = useqn)
        sd = removeqns.(s)
        # Dense: the lowest level of all sectors
        e_ed, v_ed = ed_lowest(terms, sd; sector = useqn ? sector : [], nev = 2)
        psi0 = useqn ? random_mps(s, state; linkdims = 4) : random_mps(s; linkdims = 4)
        # Every form of the Hamiltonian for spins with QNs; fewer in the other cases
        forms = hamiltonians(terms, s)
        if !(useqn && sitetype == "S=1/2")
            forms = useqn ? forms[2 : 3] : forms[3 : 3]
        end
        for (name, H) in forms
            en, psi = dmrg1(psi0, H, test_params(); outputlevel = 0)
            @test abs(en - e_ed[1]) < ETOL
            if name in ("MPO from OpStrings", "CouplingModel")
                en2, psi2 = dmrg2(psi0, H, test_params(); outputlevel = 0)
                @test abs(en2 - e_ed[1]) < ETOL
                # The same state as exact diagonalization
                @test abs(abs(dot(mps_vector(psi2, sd), v_ed[:, 1])) - 1) < 1e-6
            end
            if useqn && name in ("MPO from OpStrings", "CouplingModel", "Vector{MPO}")
                en1, _ = dmrg2(psi0, H, [psi], test_params(); weight = 10.0, outputlevel = 0)
                @test abs(en1 - e_ed[2]) < ETOL
            end
        end
    end

    @testset "Lower levels: dmrg! and dmrg" begin
        Random.seed!(1234)
        terms = heisenberg(N)
        e_ed, _ = ed_lowest(terms, siteinds("S=1/2", N); sector = [("Sz", 0.0)], nev = 2)
        s = siteinds("S=1/2", N; conserve_qns = true)
        psi0 = random_mps(s, [isodd(n) ? "Up" : "Dn" for n = 1 : N]; linkdims = 4)
        H = MPO(opsum(terms), s)
        for nsite in (1, 2)
            sysenv = StateEnvs(psi0, H)
            sw = dmrg!(sysenv, test_params(), nsite; outputlevel = 0)
            @test abs(sw.energy[end] - e_ed[1]) < ETOL
            @test sw.sweepcount == sum(test_params().nsweeps)
            en, psi = TenNetLib.dmrg(psi0, H, test_params(), nsite; outputlevel = 0)
            @test abs(en - e_ed[1]) < ETOL
            sysenv = StateEnvs(psi0, H, [psi]; weight = 10.0)
            sw = dmrg!(sysenv, test_params(), nsite; outputlevel = 0)
            @test abs(sw.energy[end] - e_ed[2]) < ETOL
        end

        # An environment that already holds the environments of another state
        se1 = StateEnvs(psi0, H)
        dmrg!(se1, test_params(), 2; outputlevel = 0)
        se2 = StateEnvs(random_mps(s, [isodd(n) ? "Up" : "Dn" for n = 1 : N]; linkdims = 4), H)
        updateH!(se2, getenv(se1))
        sw = dmrg!(se2, test_params(), 2; outputlevel = 0)
        @test abs(sw.energy[end] - e_ed[1]) < ETOL
    end

    @testset "Measurements, entropy and bond spectrum" begin
        Random.seed!(1234)
        for (sitetype, terms, sector, state) in models
            sd = siteinds(sitetype, N)
            _, v = ed_lowest(terms, sd; sector = sector)
            v = v[:, 1]
            s = siteinds(sitetype, N; conserve_qns = true)
            psi0 = random_mps(s, state; linkdims = 4)
            _, psi = dmrg2(psi0, coupling_model(terms, s), test_params(); outputlevel = 0)

            if sitetype == "S=1/2"
                one = measure(psi, "Sz")
                @test length(one) == N
                @test all(jj -> abs(one[jj] - ed_expect(v, [(1.0, [("Sz", jj)])], sd)) < 1e-6,
                          1 : N)
                @test abs(measure(psi, ["Sz" => 1, "Sz" => 5]) -
                          ed_expect(v, [(1.0, [("Sz", 1), ("Sz", 5)])], sd)) < 1e-6
                # Operators as ITensors without QNs on a QN state
                @test abs(measure(psi, [op("Sx", removeqns(s[2])), op("Sx", removeqns(s[7]))]) -
                          ed_expect(v, [(1.0, [("Sx", 2), ("Sx", 7)])], sd)) < 1e-6
            else
                # Jordan-Wigner strings, in and out of order
                for ops in (["Cdag" => 2, "C" => 6], ["C" => 6, "Cdag" => 2],
                            ["Cdag" => 1, "C" => 3, "N" => 5])
                    @test abs(measure(psi, ops) -
                              ed_expect(v, [(1.0, [(o.first, o.second) for o in ops])], sd)) <
                          1e-6
                end
            end

            # Entropy of the middle bond from the Schmidt values of the exact state
            p = svdvals(reshape(v, 2^(N ÷ 2), 2^(N ÷ 2))) .^ 2
            @test abs(entropy(psi, N ÷ 2) - entanglement(p)) < 1e-6
            @test length(entropy(psi)) == N - 1
            spec = bond_spectrum(psi, N ÷ 2)
            @test abs(sum(spec) - 1) < 1e-10
            bycharge = bond_spectrum(psi, N ÷ 2; by_charge = true)
            @test abs(sum(sum(x.second) for x in bycharge) - 1) < 1e-10
            @test length(bond_spectrum(psi; bonds = [2, 4])) == 2
        end
    end

    @testset "applyH" begin
        Random.seed!(1234)
        terms = heisenberg(N; J2 = 0.3)
        for useqn in (true, false)
            s = siteinds("S=1/2", N; conserve_qns = useqn)
            psi = random_mps(s, [isodd(n) ? "Up" : "Dn" for n = 1 : N]; linkdims = 4)
            exact = apply(MPO(opsum(terms), s), psi; cutoff = 1e-14)
            for maxdim in (64, typemax(Int))
                phi = applyH(coupling_model(terms, s), psi; maxdim = maxdim)
                @test abs(inner(phi, exact) / inner(exact, exact) - 1) < 1e-8
                @test abs(inner(phi, phi) / inner(exact, exact) - 1) < 1e-8
            end
        end
    end
end
