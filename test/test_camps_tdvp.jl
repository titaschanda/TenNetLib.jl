# CAMPS (experimental): `CliffordTDVPEngine` without QNs, against exact time evolution and
# `TDVPEngine`.

include("helpers.jl")

#################################################################################

@testset "CAMPS: CliffordTDVPEngine" begin
    Random.seed!(6)
    N = 8
    s = siteinds("S=1/2", N)
    sd = removeqns.(s)
    terms = heisenberg(N; J2 = 0.3)
    os = opstrings(terms)
    Hd = exact_matrix(terms, sd)
    e, v = exact_lowest(terms, sd)
    v0 = v[:, 1]
    Sx4 = exact_matrix([(1.0, [("Sx", 4)])], sd)
    dt, nsteps = 0.05, 6
    vt = exp(-im * nsteps * dt * Hd) * (Sx4 * v0)

    # From the ground state of CA-DMRG, after a local quench S^x_4
    E0, phi0, C0 = clifford_dmrg(random_mps(s; linkdims = 4), os, dmrg_params();
                                 outputlevel = 0)
    osx = OpStrings() + (1.0, "Sx" => 4)
    ce = CliffordTDVPEngine(apply(osx, C0, phi0), C0, os)
    @test getcircuit(ce) == C0 && concrete_fields(ce)
    accepted = false
    for step = 1 : nsteps
        tdvpsweep!(ce, -im * dt; nsite = 2, maxdim = 64, cutoff = 1e-14, outputlevel = 0)
        step == 3 && (accepted = clifford_disentangle!(ce; outputlevel = 0).accepted)
    end
    C = getcircuit(ce)
    @test TNL._clifford_isprefix(C0, C) && (accepted == (length(C) > length(C0)))
    for j in (1, 4, 6)
        @test abs(measure(Float64, ce, "Sz", j) - real(expectation(vt, [(1.0, [("Sz", j)])], sd))) < 1e-6
    end
    # <Ψ_0| S^x_4 |Ψ(t)>, with the states in different frames (TDVP normalizes |Ψ(t)>)
    phix = apply(osx, C0, phi0)
    ovl = inner(phix, C0, getpsi(ce), C) / (norm(phix) * norm(getpsi(ce)))
    @test abs(ovl - dot(Sx4 * v0, vt) / (norm(Sx4 * v0) * norm(vt))) < 1e-6
    @test abs(measure(ce, os) - real(expectation(vt, terms, sd))) < 1e-8

    # Without `clifford_disentangle!`, the same as `TDVPEngine`
    psi = random_mps(ComplexF64, s; linkdims = 4)
    ce = CliffordTDVPEngine(psi, os)
    te = TDVPEngine(psi, MPO(os, s))
    for _ = 1 : 3
        tdvpsweep!(ce, -im * dt; nsite = 2, maxdim = 32, cutoff = 1e-12, outputlevel = 0)
        tdvpsweep!(te, -im * dt; nsite = 2, maxdim = 32, cutoff = 1e-12, outputlevel = 0)
    end
    @test abs(abs(inner(getpsi(ce), getpsi(te))) - 1) < 1e-10
    @test sweepcount(ce) == 3 && abs(getenergy(ce) - getenergy(te)) < 1e-10
    @test abstime(ce) == abstime(te) && maxchi(ce) == maxchi(te)

    # A round that keeps no gate leaves the engine as it was
    before = getpsi(ce)
    res = clifford_disentangle!(ce; outputlevel = 0, entanglement_tol = 1e6)
    @test !res.accepted && res.ngates == 0 && isempty(getcircuit(ce))
    @test all(n -> getpsi(ce)[n] === before[n], 1 : N)
    # A round, `copy`, `updateH!`
    res = clifford_disentangle!(ce; outputlevel = 0)
    @test res.accepted == !isempty(getcircuit(ce)) && res.ngates == length(getcircuit(ce))
    @test res.mpo_maxlinkdim == maxlinkdim(ce.engine.sysenv.PH.H)
    ce2 = copy(ce)
    tdvpsweep!(ce2, -im * dt; nsite = 2, maxdim = 32, cutoff = 1e-12, outputlevel = 0)
    @test sweepcount(ce) == 3 && sweepcount(ce2) == 4
    os2 = OpStrings() + (1.0, "Sz" => 1)
    updateH!(ce, os2)
    phi = getpsi(ce)
    @test abs(inner(phi', ce.engine.sysenv.PH.H, phi) / inner(phi, phi) - measure(ce, os2)) < 1e-10
    # A failed `updateH!` leaves the engine as it was
    nterms = length(ce.os)
    @test_throws Exception updateH!(ce, OpStrings() + (1.0, "Foo" => 1))
    @test length(ce.os) == nterms
    @test abs(inner(phi', ce.engine.sysenv.PH.H, phi) / inner(phi, phi) - measure(ce, os2)) < 1e-10

    @test_throws ErrorException CliffordTDVPEngine(psi, os; foo = 1)
    @test_throws ErrorException CliffordTDVPEngine(random_mps(siteinds("S=1", 4)),
                                                   OpStrings() + (1.0, "Sz" => 1))
    @test_throws ErrorException clifford_disentangle!(ce; foo = 1)
end
