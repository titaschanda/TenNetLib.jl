using ITensors
using ITensorMPS
using TenNetLib
using LinearAlgebra
using Random
using Test

# `MPO(os::OpStrings, sites)` against `MPO(os::OpSum, sites)` of ITensorMPS.
# A model is a vector of terms `(coefficient, [("Op", site), ...])`.

function mpo_pair(terms, sites; kwargs...)
    os = OpStrings()
    q = OpSum()
    for (c, ops) in terms
        os += (c, [o[1] => o[2] for o in ops]...)
        args = Any[c]
        for o in ops
            push!(args, o[1], o[2])
        end
        q += Tuple(args)
    end
    return MPO(os, sites; kwargs...), MPO(q, sites)
end

reldiff(A::MPO, B::MPO) = norm(A - B) / norm(B)

heisenberg(ii, jj, c) = [(c, [("Sz", ii), ("Sz", jj)]),
                         (c / 2, [("S+", ii), ("S-", jj)]),
                         (c / 2, [("S-", ii), ("S+", jj)])]

nearest_neighbour(N) = vcat([heisenberg(ii, ii + 1, 1.0) for ii = 1 : N - 1]...)

long_range(N, p) = vcat([heisenberg(ii, jj, 1.0 / (jj - ii)^p)
                         for ii = 1 : N - 1 for jj = ii + 1 : N]...)

function hubbard(N; phase = 0.0)
    terms = Any[]
    for ii = 1 : N - 1, jj = ii + 1 : N, (a, b) in (("Cdagup", "Cup"), ("Cdagdn", "Cdn"))
        c = -0.7 / (jj - ii) * exp(im * phase * (ii + jj))
        push!(terms, (c, [(a, ii), (b, jj)]))
        push!(terms, (conj(c), [(a, jj), (b, ii)]))
    end
    for ii = 1 : N
        push!(terms, (4.0, [("Nupdn", ii)]))
    end
    for ii = 1 : N - 2
        push!(terms, (0.3, [("Cdagup", ii), ("Cdagdn", ii), ("Cdn", ii + 2), ("Cup", ii + 2)]))
        push!(terms, (0.3, [("Cdagup", ii + 2), ("Cdagdn", ii + 2), ("Cdn", ii), ("Cup", ii)]))
    end
    return terms
end

@testset "MPO from OpStrings" begin

    @testset "Spins, dense and QN" begin
        for qn in (false, true)
            s = siteinds("S=1/2", 16; conserve_qns = qn)
            A, B = mpo_pair(nearest_neighbour(16), s)
            @test reldiff(A, B) < 1e-12
            @test maxlinkdim(A) == 5
            @test eltype(A[1]) == Float64

            A, B = mpo_pair(long_range(16, 3), s)
            @test reldiff(A, B) < 1e-12
            @test maxlinkdim(A) <= maxlinkdim(B)
        end
    end

    @testset "Fermions, real and complex" begin
        for qn in (false, true), phase in (0.0, 0.3)
            s = siteinds("Electron", 6; conserve_qns = qn)
            A, B = mpo_pair(hubbard(6; phase = phase), s)
            @test reldiff(A, B) < 1e-12
            @test maxlinkdim(A) == maxlinkdim(B)
            @test eltype(A[1]) == (phase == 0.0 ? Float64 : ComplexF64)
        end
    end

    @testset "Multi-site terms and a constant" begin
        Random.seed!(1)
        s = siteinds("S=1", 6; conserve_qns = true)
        terms = Any[(1.5, [("Id", 1)]), (randn(), [("Sz2", 6)])]
        for ii = 1 : 4
            push!(terms, (randn(), [("S+", ii), ("Sz", ii + 1), ("S-", ii + 2)]))
            push!(terms, (randn(), [("S-", ii), ("Sz", ii + 1), ("S+", ii + 2)]))
        end
        for ii = 1 : 3
            push!(terms, (randn(), [("Sz", ii), ("Sz", ii + 1), ("Sz", ii + 2), ("Sz", ii + 3)]))
            push!(terms, (randn(), [("S+", ii), ("S-", ii + 1), ("S+", ii + 2), ("S-", ii + 3)]))
        end
        A, B = mpo_pair(terms, s)
        @test reldiff(A, B) < 1e-12
    end

    @testset "A weak coupling is kept" begin
        s = siteinds("S=1/2", 12; conserve_qns = true)
        A, B = mpo_pair(vcat(nearest_neighbour(12), [(1e-6, [("Sz", 1), ("Sz", 10)])]), s)
        _, B0 = mpo_pair(nearest_neighbour(12), s)
        @test norm(A - B) < 1e-6 * norm(B - B0)
    end

    @testset "Nonzero flux, one site, links" begin
        s = siteinds("S=1/2", 10; conserve_qns = true)
        A, B = mpo_pair([(1.0, [("S+", jj)]) for jj = 1 : 10], s)
        @test reldiff(A, B) < 1e-12
        @test flux(A[1]) == QN("Sz", 2)
        @test all(flux(A[n]) == QN("Sz", 0) for n = 2 : 10)

        A, _ = mpo_pair(long_range(10, 2), s)
        for n = 1 : 9
            l = linkind(A, n)
            @test hastags(l, "Link") && hastags(l, "l=$n")
            @test dir(only(filter(==(l), inds(A[n])))) == ITensors.Out
        end

        s1 = siteinds("S=1/2", 1; conserve_qns = true)
        A, _ = mpo_pair([(0.5, [("Sz", 1)])], s1)
        @test length(A) == 1
        @test norm(A[1] - 0.5 * op("Sz", s1[1])) < 1e-14
    end

    @testset "Truncation" begin
        s = siteinds("S=1/2", 24; conserve_qns = true)
        A, B = mpo_pair(long_range(24, 3), s)
        A0, _ = mpo_pair(long_range(24, 3), s; cutoff = 0.0)
        Am, _ = mpo_pair(long_range(24, 3), s; maxdim = 10)
        @test maxlinkdim(A0) > maxlinkdim(A)
        @test reldiff(A0, B) < 1e-12
        @test maxlinkdim(Am) <= 12
        @test reldiff(Am, B) < 1e-2
    end

    @testset "Ground state" begin
        N = 10
        s = siteinds("S=1/2", N; conserve_qns = true)
        A, B = mpo_pair(long_range(N, 2), s)
        psi0 = MPS(s, [isodd(n) ? "Up" : "Dn" for n = 1 : N])
        en, _ = dmrg2(psi0, A, DMRGParams(; maxdim = [20, 40], nsweeps = [3, 3]))
        en0, _ = ITensorMPS.dmrg(B, psi0; nsweeps = 6, maxdim = 40, outputlevel = 0)
        @test en ≈ en0 atol = 1e-8
    end

    @testset "Errors" begin
        s = siteinds("S=1/2", 4; conserve_qns = true)
        os = OpStrings()
        os += 1.0, "Sz" => 5
        @test_throws ErrorException MPO(os, s)
        os = OpStrings()
        os += 1.0, "Sz" => 1
        os += -1.0, "Sz" => 1
        @test_throws ErrorException MPO(os, s)
        os = OpStrings()
        os += 1.0, "Sz" => 1
        os += 1.0, "S+" => 2
        @test_throws ErrorException MPO(os, s)
    end
end
