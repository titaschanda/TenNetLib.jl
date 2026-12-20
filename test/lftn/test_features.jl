# Single-site TDVP, Global Subspace Expansion, applyH, sums, move_qnnode!, updateH!,
# entanglement and the generators of loop-free networks, and `extension_maxdim` of the MPS
# GSE, against exact diagonalization on 8 sites.

using TenNetLib
using ITensors, ITensorMPS, LinearAlgebra, Random, Test
import TenNetLib: position!, product, invalidate_env!
ITensors.disable_warn_order()
const T = TenNetLib

# ---- helpers (from test/lftn/common.jl) ----
function opstrings(terms)
    os = OpStrings()
    for (c, ops) in terms
        os += (c, [o[1] => o[2] for o in ops]...)
    end
    return os
end
function opsum(terms)
    q = OpSum()
    for (c, ops) in terms
        args = Any[c]
        for o in ops
            push!(args, o[1], o[2])
        end
        q += Tuple(args)
    end
    return q
end
function ed_matrix(terms, sd)
    M = prod(MPO(opsum(terms), sd))
    C = combiner(sd...); Cp = combiner(prime.(sd)...)
    return Matrix(matrix(M * C * Cp, combinedind(Cp), combinedind(C)))
end
function heisenberg(N; J2 = 0.0)
    t = Any[]
    for jj = 1 : N-1
        push!(t, (1.0, [("Sz", jj), ("Sz", jj+1)]), (0.5, [("S+", jj), ("S-", jj+1)]),
              (0.5, [("S-", jj), ("S+", jj+1)]))
    end
    for jj = 1 : N-2
        J2 != 0 && push!(t, (J2, [("Sz", jj), ("Sz", jj+2)]), (J2/2, [("S+", jj), ("S-", jj+2)]),
                         (J2/2, [("S-", jj), ("S+", jj+2)]))
    end
    return t
end
function long_range(N; alpha = 2.0, field = 0.3)
    t = Any[]
    for ii = 1 : N-1, jj = ii+1 : N
        J = 1.0 / (jj - ii)^alpha
        push!(t, (J, [("Sz", ii), ("Sz", jj)]), (J/2, [("S+", ii), ("S-", jj)]),
              (J/2, [("S-", ii), ("S+", jj)]))
    end
    for ii = 1 : N
        push!(t, (field, [("Sz", ii)]))
    end
    return t
end
# Dense ITensor and vector of a network (QNs removed first)
function denseT(psi)
    X = ITensor(1.0)
    for t in values(psi.tensors)
        X *= removeqns(t)
    end
    for e in filter(hastags("QN"), inds(X))
        X *= onehot(e => 1)
    end
    return X
end
function densevec(psi)
    sd = removeqns.(siteinds(psi))
    C = combiner(sd...)
    return Vector(array(denseT(psi) * C, combinedind(C)))
end
# Sites on the side of a.first of the link
function side_sites(psi, link)
    seen = Set([link.first]); stack = [link.first]
    while !isempty(stack)
        n = pop!(stack)
        for x in psi.graph[n]
            (x == link.second || x in seen) && continue
            push!(seen, x); push!(stack, x)
        end
    end
    return sort(vcat([psi.nodesites[n] for n in seen]...))
end

# A user-defined environment: shift by a constant
struct ShiftEnv{E} <: AbstractLFTNProjEnv
    PH::E
    shift::Float64
end
Base.copy(P::ShiftEnv) = ShiftEnv(copy(P.PH), P.shift)
position!(P::ShiftEnv, psi::AbstractLFTN, node::LFTNNode) = (position!(P.PH, psi, node); P)
product(P::ShiftEnv, psi::AbstractLFTN, v::ITensor) = product(P.PH, psi, v) + P.shift * v
invalidate_env!(P::ShiftEnv, link::LFTNLink) = (invalidate_env!(P.PH, link); P)
invalidate_env!(P::ShiftEnv) = (invalidate_env!(P.PH); P)

Random.seed!(1)
N = 8
terms = heisenberg(N; J2 = 0.3)
os = opstrings(terms)
sq = siteinds("S=1/2", N; conserve_qns = true)
sd = siteinds("S=1/2", N)
Hd = ed_matrix(terms, removeqns.(sq))      # on the QN sites' ids, dense
Hd_d = ed_matrix(terms, sd)
Hq = CouplingModel(os, sq)
Hcm_d = CouplingModel(os, sd)
fg, fs = fork_graph([3, 3, 2])
relerr(a, b) = norm(a - b) / norm(b)

@testset "LFTN: TDVP, GSE and other features" begin

@testset "move_qnnode!" begin
    psi = random_bttn(sq; linkdims = 4, qn = QN("Sz", 0))
    v = densevec(psi)
    from = qnnode(psi)
    to = (1, 4) == from ? (1, 1) : (1, 4)
    move_qnnode!(psi, to)
    @test qnnode(psi) == to
    @test relerr(densevec(psi), v) < 1e-12
    @test_throws ErrorException move_qnnode!(random_bttn(sd; linkdims = 2), (1, 1))
    # inside StateEnvs: energy at the center unchanged, sweeps still work
    sysenv = StateEnvs(psi, Hq)
    move_center!(sysenv, (1, 2))
    phi = sysenv.psi[(1, 2)]
    e1 = real(scalar(dag(phi) * product(sysenv, phi))) / norm(phi)^2
    move_qnnode!(sysenv, (2, 2))
    phi = sysenv.psi[(1, 2)]
    e2 = real(scalar(dag(phi) * product(sysenv, phi))) / norm(phi)^2
    @test abs(e1 - e2) < 1e-12
    @test qnnode(sysenv.psi) == (2, 2)
    sw = SweepData()
    fullsweep!(sysenv, eig_solver, sw; outputlevel = 0)
    @test abs(sw.energy[end] - real(dot(densevec(sysenv.psi), Hd * densevec(sysenv.psi)))) < 1e-10
end

@testset "+, add!, *" begin
    for (s, mk) in ((sq, () -> random_bttn(sq; linkdims = 3, qn = QN("Sz", 0))),
                    (sd, () -> random_lftn(sd, fg, fs; linkdims = 3)))
        p1 = mk(); p2 = mk(); p3 = mk()
        hasqns(p2) && move_qnnode!(p2, first(setdiff(p2.graph.nodes, [qnnode(p1)])))
        v1, v2, v3 = densevec(p1), densevec(p2), densevec(p3)
        r = +(p1, 0.5 * p2, p3)
        @test relerr(densevec(r), v1 + 0.5 * v2 + v3) < 1e-10
        @test typeof(r) == typeof(p1)
        q = copy(p1); q += p2
        @test relerr(densevec(q), v1 + v2) < 1e-10
        q = copy(p1); add!(q, p2; maxdim = 2)
        @test maxlinkdim(q) <= 2
        @test relerr(densevec(2.0 * p1), 2 * v1) < 1e-12
    end
    pa = random_bttn(sq; linkdims = 3, qn = QN("Sz", 0))
    pb = random_bttn(sq; linkdims = 3, qn = QN("Sz", 2))
    @test_throws ErrorException pa + pb
end

@testset "applyH" begin
    # QN BTTN, CouplingModel / LFTNO / env of each / penalty
    psi = random_bttn(sq; linkdims = 4, qn = QN("Sz", 0))
    M = normalize!(random_bttn(sq; linkdims = 4, qn = QN("Sz", 0)))
    v = densevec(psi); vm = densevec(M)
    ex = Hd * v
    @test relerr(densevec(applyH(Hq, psi; maxdim = 256)), ex) < 1e-10
    @test relerr(densevec(applyH(LFTNProjCouplingModel(psi, Hq), psi; maxdim = 256)), ex) < 1e-10
    Hl = LFTNO(os, psi)
    @test relerr(densevec(applyH(ProjLFTNO(psi, Hl), psi; maxdim = 256)), ex) < 1e-10
    P = LFTNProjPenalty(psi, LFTNProjCouplingModel(psi, Hq), [M]; weight = 2.0)
    expen = ex + 2.0 * dot(vm, v) / norm(vm)^2 * vm
    @test relerr(densevec(applyH(P, psi; maxdim = 256)), expen) < 1e-9
    # long-range model on a dense fork network
    lr = long_range(N)
    Hlr = CouplingModel(opstrings(lr), sd)
    pf = random_lftn(sd, fg, fs; linkdims = 4)
    @test relerr(densevec(applyH(Hlr, pf; maxdim = 256)), ed_matrix(lr, sd) * densevec(pf)) < 1e-10
    # compression with a larger operator_cutoff still close
    @test relerr(densevec(applyH(Hlr, pf; maxdim = 256, operator_cutoff = 1e-10)),
                 ed_matrix(lr, sd) * densevec(pf)) < 1e-4
    @test T._has_applyH(P)
    @test !T._has_applyH(ShiftEnv(LFTNProjCouplingModel(psi, Hq), 1.0))
end

@testset "updateH!" begin
    psi = random_bttn(sq; linkdims = 4, qn = QN("Sz", 0))
    sysenv = StateEnvs(psi, Hq)
    c = orthocenter(sysenv.psi); phi = sysenv.psi[c]
    e1 = real(scalar(dag(phi) * product(sysenv, phi)))
    updateH!(sysenv, CouplingModel(opstrings([(2c0, o) for (c0, o) in terms]), sq))
    e2 = real(scalar(dag(phi) * product(sysenv, phi)))
    @test abs(e2 - 2 * e1) < 1e-10
    @test_throws ErrorException updateH!(sysenv, LFTNO(os, psi))
    M = random_bttn(sq; linkdims = 2, qn = QN("Sz", 0))
    se2 = StateEnvs(psi, Hq, [M]; weight = 1.0)
    updateH!(se2, Hq, [M]; weight = 3.0)
    @test se2.PH.weight == 3.0
end

@testset "entropy, bond_spectrum" begin
    psi = random_bttn(sq; linkdims = 6, qn = QN("Sz", 0))
    normalize!(psi)
    X = denseT(psi)
    sdq = removeqns.(sq)
    A = Array(X, sdq...)
    for link in (LFTNLink((1, 1), (2, 1)), LFTNLink((2, 2), (2, 1)), LFTNLink((1, 3), (2, 2)))
        sA = side_sites(psi, link)
        _, S, _ = svd(X, sdq[sA])
        lam = diag(array(S)) .^ 2
        Sex = -sum(x -> x > 0 ? x * log(x) : 0.0, lam)
        @test abs(entropy(copy(psi), link) - Sex) < 1e-10
        @test abs(entropy(copy(psi), LFTNLink(link.second, link.first)) - Sex) < 1e-10
        # by_charge: total weight per QN of the sites on the side of link.first
        w = Dict{Int, Float64}()
        for I in CartesianIndices(A)
            q = sum(I[j] == 1 ? 1 : -1 for j in sA)
            w[q] = get(w, q, 0.0) + abs2(A[I])
        end
        bc = bond_spectrum(copy(psi), link; by_charge = true)
        wb = Dict{Int, Float64}()
        for (q, e) in bc
            wb[val(q, "Sz")] = get(wb, val(q, "Sz"), 0.0) + sum(e)
        end
        @test all(abs(get(wb, q, 0.0) - x) < 1e-10 for (q, x) in w)
        @test all(abs(get(w, q, 0.0) - x) < 1e-10 for (q, x) in wb)
    end
    @test length(entropy(copy(psi))) == length(psi.graph.nodes) - 1
    @test_throws ErrorException entropy(copy(psi), LFTNLink((1, 1), (2, 2)))
    @test_throws ErrorException entropy(copy(psi), LFTNLink((0, 1), (1, 1)))
    @test_throws ErrorException bond_spectrum(random_bttn(sd; linkdims = 2), LFTNLink((1, 1), (2, 1)); by_charge = true)
end

@testset "update_position! tuple, maxtruncerr" begin
    psi = random_bttn(sq; linkdims = 4, qn = QN("Sz", 0))
    sysenv = StateEnvs(psi, Hq)
    r = update_position!(sysenv, eig_solver, (1, 1); maxdim = 8)
    @test r isa Tuple && length(r) == 2 && r[2] == 0.0
    sw = SweepData()
    for k = 1 : 3
        fullsweep!(sysenv, eig_solver, sw; maxdim = 4, noise = 1e-3, cutoff = 1e-12, outputlevel = 0)
    end
    @test length(sw.maxtruncerr) == 3
    @test any(>(0.0), sw.maxtruncerr)
end

@testset "GSE MPS extension_maxdim" begin
    smps = siteinds("S=1/2", N; conserve_qns = true)
    H = MPO(os, smps)
    psi = MPS(smps, [isodd(j) ? "Up" : "Dn" for j = 1 : N])
    p0 = copy(psi)
    krylov_extend!(psi, H; extension_applyH_maxdim = 16, extension_maxdim = 2)
    @test maxlinkdim(psi) <= 3
    @test abs(inner(p0, psi)) ≈ 1 atol = 1e-10
    psi2 = copy(p0)
    krylov_extend!(psi2, H; extension_applyH_maxdim = 16)
    @test maxlinkdim(psi2) > 3
end

@testset "GSE LFTN" begin
    for (psi, H, Hdm) in ((random_bttn(sq; linkdims = 2, qn = QN("Sz", 0)), Hq, Hd),
                          (random_lftn(sd, fg, fs; linkdims = 1), Hcm_d, Hd_d))
        v0 = densevec(psi) / norm(densevec(psi))
        p = copy(psi)
        krylov_extend!(p, H; extension_applyH_maxdim = 16, extension_maxdim = 3)
        @test maxlinkdim(p) <= maxlinkdim(psi) + 3
        @test maxlinkdim(p) > maxlinkdim(psi)
        @test abs(dot(v0, densevec(p))) / norm(densevec(p)) ≈ 1 atol = 1e-10
        # sysenv form, with each env, then sweeps without noise lower the energy
        for env in (H, LFTNO(os, psi))
            sysenv = StateEnvs(psi, env)
            krylov_extend!(sysenv; extension_applyH_maxdim = 16, extension_maxdim = 4, outputlevel = 0)
            sw = SweepData()
            for k = 1 : 4
                fullsweep!(sysenv, eig_solver, sw; maxdim = 16, outputlevel = 0)
            end
            vv = densevec(sysenv.psi)
            @test abs(sw.energy[end] - real(dot(vv, Hdm * vv)) / norm(vv)^2) < 1e-10
        end
        M = random_bttn(sq; linkdims = 2, qn = QN("Sz", 0))
        if hasqns(psi)
            se = StateEnvs(psi, H, [M]; weight = 1.0)
            krylov_extend!(se; extension_applyH_maxdim = 16, extension_maxdim = 2, outputlevel = 0)
            @test maxlinkdim(se.psi) <= maxlinkdim(psi) + 2
        end
    end
end

@testset "TDVP one-site" begin
    dt = 0.05; nst = 4; t = dt * nst
    # exact with full bond dimensions, each environment type
    psi_d = random_bttn(sd; linkdims = 16)
    psi_q = random_bttn(sq; linkdims = 16, qn = QN("Sz", 0))
    pf = random_lftn(sd, fg, fs; linkdims = 16)
    Mq = normalize!(random_bttn(sq; linkdims = 2, qn = QN("Sz", 0)))
    vm = densevec(Mq)
    cases = [("BTTN dense CouplingModel", psi_d, Hcm_d, Hd_d),
             ("BTTN QN CouplingModel", psi_q, Hq, Hd),
             ("BTTN QN LFTNO", psi_q, LFTNO(os, psi_q), Hd),
             ("fork dense LFTNO", pf, LFTNO(os, pf), Hd_d),
             ("BTTN QN user env (shift)", psi_q, ShiftEnv(LFTNProjCouplingModel(psi_q, Hq), 0.7), Hd + 0.7I),
             ("BTTN QN penalty", psi_q, LFTNProjPenalty(psi_q, LFTNProjCouplingModel(psi_q, Hq), [Mq]; weight = 2.0),
              Hd + 2.0 * vm * vm')]
    for (name, psi, H, Hdm) in cases
        normalize!(psi)
        v0 = densevec(psi)
        engine = TDVPEngine(psi, H)
        for k = 1 : nst
            tdvpsweep!(engine, -im * dt; outputlevel = 0)
        end
        vt = densevec(getpsi(engine))
        ve = exp(-im * t * Matrix(Hdm)) * v0
        err = norm(vt - ve)
        println("  $name: |v - v_exact| = $err"); flush(stdout)
        @test err < 1e-8
    end
    # truncated bonds: norm and energy conserved
    p4 = random_bttn(sq; linkdims = 3, qn = QN("Sz", 0)); normalize!(p4)
    engine = TDVPEngine(p4, Hq)
    for k = 1 : 6
        tdvpsweep!(engine, -im * 0.1; outputlevel = 0)
    end
    e = engine.swdata.energy
    @test maximum(abs.(e .- e[1])) < 1e-8
    @test abs(norm(densevec(getpsi(engine))) - 1) < 1e-10
    @test getenergy(engine) == e[end]
    @test_throws ErrorException tdvpsweep!(engine, -im * 0.1; nsite = 2)
    @test_throws ErrorException tdvpsweep!(engine, -im * 0.1; nsite = "dynamic")
    @test_throws ErrorException getentropy(engine)
    # imaginary time to the ground state in the Sz = 0 sector
    sec = ed_matrix([(1.0, [("Sz", j)]) for j = 1 : N], removeqns.(sq))
    E0 = minimum(eigvals(Hermitian(Hd + 100 * sec^2)))
    engine = TDVPEngine(random_bttn(sq; linkdims = 16, qn = QN("Sz", 0)), Hq)
    for k = 1 : 40
        tdvpsweep!(engine, -1.0; outputlevel = 0)
    end
    println("  imaginary time: E = $(getenergy(engine)), E0 = $E0"); flush(stdout)
    @test abs(getenergy(engine) - E0) < 1e-8
    # GSE inside the engine, then more sweeps
    engine = TDVPEngine(random_bttn(sq; linkdims = 2, qn = QN("Sz", 0)), Hq)
    krylov_extend!(engine; extension_applyH_maxdim = 16, extension_maxdim = 4, outputlevel = 0)
    tdvpsweep!(engine, -im * 0.1; outputlevel = 0)
    @test maxlinkdim(getpsi(engine)) <= 6
    # updateH! on the engine
    updateH!(engine, Hq)
    tdvpsweep!(engine, -im * 0.1; outputlevel = 0)
    @test engine.abstime ≈ 0.2
end

@testset "generator fix" begin
    se = siteinds("Electron", N; conserve_qns = true)
    for seed = 1 : 5, ld in (1, 2, 3)
        Random.seed!(seed)
        p = random_bttn(sq; linkdims = ld, qn = QN("Sz", 0))
        @test abs(norm(p) - 1) < 1e-12
        @test maxlinkdim(p) <= ld
        @test abs(norm(densevec(p)) - 1) < 1e-10
        p = random_lftn(sq, fg, fs; linkdims = ld, qn = QN("Sz", 2))
        @test abs(norm(p) - 1) < 1e-12
        @test maxlinkdim(p) <= ld
        p = random_lftn(se, fg, fs; linkdims = ld, qn = QN(("Nf", N, -1), ("Sz", 0)))
        @test abs(norm(p) - 1) < 1e-12
        @test maxlinkdim(p) <= ld
    end
    # larger bond dimensions still reach linkdims (within the sectors)
    p = random_bttn(sq; linkdims = 8, qn = QN("Sz", 0))
    @test 4 < maxlinkdim(p) <= 8
    @test abs(norm(densevec(p)) - 1) < 1e-10
end

@testset "minus" begin
    for mk in (() -> random_bttn(sq; linkdims = 3, qn = QN("Sz", 0)), () -> random_lftn(sd, fg, fs; linkdims = 3))
        p1 = mk(); p2 = mk()
        v1, v2 = densevec(p1), densevec(p2)
        @test relerr(densevec(p1 - p2), v1 - v2) < 1e-10
        @test relerr(densevec(-p1), -v1) < 1e-12
        q = copy(p1); q -= p2
        @test relerr(densevec(q), v1 - v2) < 1e-10
        @test maxlinkdim(-(p1, p2; maxdim = 2)) <= 2
        @test norm(densevec(p1 - p1)) < 1e-10
    end
end

@testset "operator cache, penalty GSE" begin
    psi = random_bttn(sq; linkdims = 2, qn = QN("Sz", 0))
    sysenv = StateEnvs(psi, Hq)
    krylov_extend!(sysenv; extension_applyH_maxdim = 16, extension_maxdim = 2, outputlevel = 0)
    @test !isnothing(sysenv.PH.opcache)
    op1 = last(sysenv.PH.opcache)
    v1 = densevec(sysenv.psi)
    krylov_extend!(sysenv; extension_applyH_maxdim = 16, extension_maxdim = 2, outputlevel = 0)
    @test last(sysenv.PH.opcache) === op1
    @test abs(abs(dot(v1, densevec(sysenv.psi))) - norm(v1) * norm(densevec(sysenv.psi))) < 1e-10
    # another operator_cutoff: rebuilt
    krylov_extend!(sysenv; extension_applyH_maxdim = 16, extension_maxdim = 2,
                   extension_applyH_operator_cutoff = 1e-12, outputlevel = 0)
    @test last(sysenv.PH.opcache) !== op1
    # switched off: dropped
    krylov_extend!(sysenv; extension_applyH_maxdim = 16, extension_maxdim = 2,
                   extension_applyH_cache_operator = false, outputlevel = 0)
    @test isnothing(sysenv.PH.opcache)
    # applyH with the cache gives the same as without
    phi = random_bttn(sq; linkdims = 3, qn = QN("Sz", 0))
    P = LFTNProjCouplingModel(phi, Hq)
    a = densevec(applyH(P, phi; maxdim = 256))
    b = densevec(applyH(P, phi; maxdim = 256))
    c = densevec(applyH(P, phi; maxdim = 256, cache_operator = false))
    @test relerr(a, Hd * densevec(phi)) < 1e-10 && relerr(b, a) < 1e-12 && relerr(c, a) < 1e-12
    # GSE with penalty: state unchanged, Delta respected
    M = normalize!(random_bttn(sq; linkdims = 2, qn = QN("Sz", 0)))
    se = StateEnvs(psi, Hq, [M]; weight = 1.0)
    v0 = densevec(se.psi)
    krylov_extend!(se; extension_applyH_maxdim = 16, extension_maxdim = 3, outputlevel = 0)
    @test maxlinkdim(se.psi) <= maxlinkdim(psi) + 3
    @test abs(abs(dot(v0, densevec(se.psi))) - norm(v0) * norm(densevec(se.psi))) < 1e-10
end

@testset "degenerate cut in GSE" begin
    # two equal singular values in opposite QN sectors
    i = Index([QN("Sz", 1) => 1, QN("Sz", -1) => 1]; tags = "i")
    j = Index([QN("Sz", 1) => 1, QN("Sz", -1) => 1]; tags = "j")
    A = ITensor(i, dag(j))
    A[i => 1, j => 1] = 1.0
    A[i => 2, j => 2] = 1.0
    U, u = T._gse_new_states(A, [i], 1e-12, 1, ts"Link")
    @test dim(u) == 2
    U, u = T._gse_new_states(A, [i], 1e-12, 2, ts"Link")
    @test dim(u) == 2
    A[i => 2, j => 2] = 0.5
    U, u = T._gse_new_states(A, [i], 1e-12, 1, ts"Link")
    @test dim(u) == 1
    @test T._degenerate_group_end([1.0, 1.0, 0.5], 1) == 2
    # GSE with Delta = 1 on spin-flip symmetric ground states (Sz = 0)
    smps = siteinds("S=1/2", N; conserve_qns = true)
    Hm = MPO(os, smps)
    _, gs = dmrg2(MPS(smps, [isodd(j) ? "Up" : "Dn" for j = 1 : N]), Hm,
                  DMRGParams(; maxdim = [4], nsweeps = [6], cutoff = 1e-12); outputlevel = 0)
    d0 = maxlinkdim(gs)
    krylov_extend!(gs, Hm; extension_applyH_maxdim = 16, extension_maxdim = 1)
    @test d0 < maxlinkdim(gs) <= d0 + 5   # a whole multiplet (SU(2)) can be added
    sysenv = StateEnvs(random_bttn(sq; linkdims = 4, qn = QN("Sz", 0)), Hq)
    for k = 1 : 4
        fullsweep!(sysenv, eig_solver, SweepData(); outputlevel = 0)
    end
    d0 = maxlinkdim(sysenv.psi)
    krylov_extend!(sysenv; extension_applyH_maxdim = 16, extension_maxdim = 1, outputlevel = 0)
    @test d0 < maxlinkdim(sysenv.psi) <= d0 + 5   # a whole multiplet (SU(2)) can be added
end

end
