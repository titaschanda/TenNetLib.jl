# OpStrings, the MPO and the CouplingModel built from them, graphs and index utilities

include("helpers.jl")

# The `MPO` of an `OpStrings` and that of the same `OpSum`
function mpo_pair(terms, sites; kwargs...)
    return MPO(opstrings(terms), sites; kwargs...), MPO(opsum(terms), sites)
end

reldiff(A::MPO, B::MPO) = norm(A - B) / norm(B)

# The dense matrix of a `CouplingModel`: the sum of its terms, each the product of its
# tensors (joined by their "OpLink" indices) with the identity on the other sites
function coupling_matrix(cm::CouplingModel, sd::Vector{<:Index})::Matrix
    N = length(cm)
    C = combiner(sd...)
    Cp = combiner(prime.(sd)...)
    H = zeros(ComplexF64, prod(dim, sd), prod(dim, sd))
    for id in unique(vcat([collect(keys(cm[n])) for n = 1 : N]...))
        X = ITensor(1.0)
        for n = 1 : N
            X *= haskey(cm[n], id) ? removeqns(cm[n][id]) : op("Id", sd[n])
        end
        H += matrix(X * C * Cp, combinedind(Cp), combinedind(C))
    end
    return H
end

@testset "Base" begin

    @testset "OpStrings" begin
        os = OpStrings()
        os += 0.5, "S+" => 1, "S-" => 2
        os += "Sz" => 1, "Sz" => 2
        os += 0.5, "S+" => 1, "S-" => 2
        os += 0.0, "Sz" => 3
        @test length(os) == 4
        @test length(removeIdsZeros(os)) == 3
        merged = mergeterms(removeIdsZeros(os))
        @test length(merged) == 2
        @test any(t -> TNL.operators(t) == ["S+" => 1, "S-" => 2] && TNL.coefficient(t) == 1.0,
                  merged)
        @test minsite(first(os)) == 1 && maxsite(first(os)) == 2
        add!(os, 2.0, ["Sz" => 4])
        @test TNL.coefficient(os[end]) == 2.0
        @test_throws ErrorException add!(OpStrings(), 1.0, Pair{String, Int}[])
        # Real coefficients stored as complex give real tensors
        s = siteinds("S=1/2", 4)
        @test eltype(first(values(coupling_model(heisenberg(4), s)[1]))) == Float64
        @test_throws InexactError add!(OpStrings{Float64}(), 1.0im, ["Sz" => 1])
        # Identities are removed
        t = first(opstrings([(2.0, [("Id", 1), ("Sz", 2)])]))
        @test TNL.operators(removeIds(t)) == ["Sz" => 2] && TNL.coefficient(removeIds(t)) == 2.0
        # Jordan-Wigner strings: the operators in the order of their sites, with the sign of
        # the exchange of two fermionic operators
        sf = siteinds("Fermion", 4)
        phase, ops = bosonize(["C" => 3, "Cdag" => 1], sf)
        @test phase == -1 && issorted(last.(ops))
        phase, ops = bosonize(["Cdag" => 1, "C" => 3], sf)
        @test phase == 1
        phase, ops = bosonize(["Sz" => 3, "Sz" => 1], siteinds("S=1/2", 4))
        @test phase == 1 && ops == ["Sz" => 1, "Sz" => 3]
    end

    @testset "MPO from OpStrings, against OpSum" begin
        Random.seed!(1234)
        for qn in (false, true)
            s = siteinds("S=1/2", 12; conserve_qns = qn)
            A, B = mpo_pair(heisenberg(12), s)
            @test reldiff(A, B) < 1e-12
            @test maxlinkdim(A) == 5
            @test eltype(A[1]) == Float64
            A, B = mpo_pair(long_range(12; alpha = 3.0), s)
            @test reldiff(A, B) < 1e-12
            @test maxlinkdim(A) <= maxlinkdim(B)
        end
        # Fermions with Jordan-Wigner strings, real and complex
        for qn in (false, true), phase in (0.0, 0.3)
            s = siteinds("Electron", 5; conserve_qns = qn)
            A, B = mpo_pair(hubbard(5; phase = phase, longrange = true), s)
            @test reldiff(A, B) < 1e-12
            @test eltype(A[1]) == (phase == 0.0 ? Float64 : ComplexF64)
        end
        # Terms on three and four sites, and a constant
        s = siteinds("S=1", 6; conserve_qns = true)
        terms = Any[(1.5, [("Id", 1)]), (randn(), [("Sz2", 6)])]
        for ii = 1 : 3
            push!(terms, (randn(), [("S+", ii), ("Sz", ii + 1), ("S-", ii + 2)]),
                  (randn(), [("S-", ii), ("Sz", ii + 1), ("S+", ii + 2)]),
                  (randn(), [("S+", ii), ("S-", ii + 1), ("S+", ii + 2), ("S-", ii + 3)]))
        end
        A, B = mpo_pair(terms, s)
        @test reldiff(A, B) < 1e-12
        # A weak coupling is kept
        s = siteinds("S=1/2", 10; conserve_qns = true)
        A, B = mpo_pair(vcat(heisenberg(10), [(1e-6, [("Sz", 1), ("Sz", 9)])]), s)
        _, B0 = mpo_pair(heisenberg(10), s)
        @test norm(A - B) < 1e-6 * norm(B - B0)
        # Nonzero flux, the link indices, one site
        A, B = mpo_pair([(1.0, [("S+", jj)]) for jj = 1 : 10], s)
        @test reldiff(A, B) < 1e-12
        @test flux(A[1]) == QN("Sz", 2) && all(flux(A[n]) == QN("Sz", 0) for n = 2 : 10)
        A, _ = mpo_pair(long_range(10), s)
        for n = 1 : 9
            l = linkind(A, n)
            @test hastags(l, "Link") && hastags(l, "l=$n")
            @test dir(only(filter(==(l), inds(A[n])))) == ITensors.Out
        end
        s1 = siteinds("S=1/2", 1; conserve_qns = true)
        A, _ = mpo_pair([(0.5, [("Sz", 1)])], s1)
        @test length(A) == 1 && norm(A[1] - 0.5 * op("Sz", s1[1])) < 1e-14
        # Truncation
        s = siteinds("S=1/2", 24; conserve_qns = true)
        A, B = mpo_pair(long_range(24; alpha = 3.0, field = 0.0), s)
        A0, _ = mpo_pair(long_range(24; alpha = 3.0, field = 0.0), s; cutoff = 0.0)
        Am, _ = mpo_pair(long_range(24; alpha = 3.0, field = 0.0), s; maxdim = 10)
        @test maxlinkdim(A0) > maxlinkdim(A) && reldiff(A0, B) < 1e-12
        @test maxlinkdim(Am) <= 12 && reldiff(Am, B) < 1e-2
        # Errors: a site out of range, no term, a term that changes the QNs of a sum
        s = siteinds("S=1/2", 4; conserve_qns = true)
        @test_throws ErrorException MPO(opstrings([(1.0, [("Sz", 5)])]), s)
        @test_throws ErrorException MPO(opstrings([(1.0, [("Sz", 1)]), (-1.0, [("Sz", 1)])]), s)
        @test_throws ErrorException MPO(opstrings([(1.0, [("Sz", 1)]), (1.0, [("S+", 2)])]), s)
    end

    @testset "CouplingModel, against the exact matrix" begin
        Random.seed!(1234)
        # Three terms on each support, so that `chunksize = 2` leaves one term alone
        for qn in (true, false), chunksize in (2, 3, 12), merge in (true, false)
            s = siteinds("S=1/2", 6; conserve_qns = qn)
            terms = heisenberg(6; J2 = 0.4)
            cm = coupling_model(terms, s; chunksize = chunksize, merge = merge)
            @test relerr(coupling_matrix(cm, removeqns.(s)), exact_matrix(terms, removeqns.(s))) <
                  1e-12
        end
        for (sitetype, N, terms) in (("Fermion", 6, complex_fermions(6)),
                                     ("Electron", 4, hubbard(4; phase = 0.3, longrange = true)),
                                     ("S=1", 4, heisenberg(4; J2 = 0.3)))
            s = siteinds(sitetype, N; conserve_qns = true)
            sd = removeqns.(s)
            @test relerr(coupling_matrix(coupling_model(terms, s), sd), exact_matrix(terms, sd)) <
                  1e-12
        end
        # The sum of an OpStrings and an MPO
        s = siteinds("S=1/2", 6; conserve_qns = true)
        t1 = heisenberg(6)
        t2 = [(0.4, [("Sz", jj), ("Sz", jj + 2)]) for jj = 1 : 4]
        cm = CouplingModel(opstrings(t2), MPO(opsum(t1), s))
        sd = removeqns.(s)
        @test relerr(coupling_matrix(cm, sd), exact_matrix(vcat(t1, t2), sd)) < 1e-12
        @test length(cm) == 6 && siteinds(cm) == s
    end

    @testset "CouplingModel cancellations (qn = $qn)" for qn in (false, true)
        s = siteinds("S=1/2", 3; conserve_qns = qn)
        sd = removeqns.(s)
        pair = [(4.0, [("Sz", 1), ("Sz", 2)]), (-1.0, [("Z", 1), ("Z", 2)])]
        single = [(2.0im, [("Sz", 3)]), (-1.0im, [("Z", 3)])]
        @test_throws "No non-zero term" coupling_model(pair, s)
        @test_throws "No non-zero term" coupling_model(single, s)
        rest = [(0.5, [("Sz", 2)])]
        cm = coupling_model([pair; single; rest], s)
        @test isempty(cm[1]) && isempty(cm[3])
        @test norm(coupling_matrix(cm, sd) - exact_matrix(rest, sd)) < 1e-12
        cm = CouplingModel(opstrings(pair), MPO(opstrings(rest), s))
        @test norm(coupling_matrix(cm, sd) - exact_matrix(rest, sd)) < 1e-12
        @test_throws "No non-zero term" coupling_model(single, s; merge = false)

        # Cancellations up to rounding: on three sites, with other names of the operators,
        # and over several levels of chunks
        near = [(1.0, [("Sz", 1), ("Sz", 2), ("Sz", 3)]), (-0.125, [("Z", 1), ("Z", 2), ("Z", 3)]),
                (0.5, [("S+", 1), ("S-", 3)]), (-0.5, [("Splus", 1), ("Sminus", 3)])]
        @test_throws "No non-zero term" coupling_model(near, s)
        cm = coupling_model([near; rest], s)
        @test isempty(cm[1]) && isempty(cm[3]) && length(cm[2]) == 1
        zero_sum = [(4.0, [("Sz", 1), ("Sz", 3)]), (-2.0, [("Z", 1), ("Z", 3)]),
                    (2.0, [("Sz", 1), ("Z", 3)]), (-2.0, [("Z", 1), ("Sz", 3)]),
                    (1.0, [("ProjUp", 1), ("Z", 3)]), (-1.0, [("ProjDn", 1), ("Z", 3)])]
        for chunksize in (2, 3, 12)
            @test_throws "No non-zero term" coupling_model(zero_sum, s; chunksize = chunksize)
        end

        # A cancelled chunk can be followed by a nonzero chunk on the same sites.
        terms = [ITensor[op("Z", s[1]), c * op("Z", s[2])] for c in (1.0, -1.0, 2.0, -2.0)]
        foreach(TNL._add_oplinks!, terms)
        compress(ts) = TNL._chunksum_cm_terms(ts, 2, 8, 1, 1e-12, "divide_and_conquer")
        @test isempty(compress(terms))
        @test norm(prod(compress(terms[1:3])) - prod(terms[3])) < 1e-12
    end

    @testset "CouplingModel errors" begin
        s = siteinds("S=1/2", 4)
        @test_throws ErrorException CouplingModel(OpStrings(), s)
        @test_throws ErrorException coupling_model([(1.0, [("Sz", 1)]), (-1.0, [("Sz", 1)])], s)
        @test_throws ErrorException coupling_model([(1.0, [("Sz", 5)])], s)
        @test_throws ErrorException coupling_model(heisenberg(4), s; chunksize = 1)
        @test_throws ErrorException coupling_model(heisenberg(4), s; chunksize = 0)
        # Terms that cancel only with the Jordan-Wigner strings
        sf = siteinds("Fermion", 2)
        @test_throws ErrorException coupling_model([(1.0, [("Cdag", 1), ("C", 2)]),
                                                    (1.0, [("C", 2), ("Cdag", 1)])], sf)
    end

    @testset "LFTNGraph" begin
        g = LFTNGraph{Int}()
        g[1] = [2, 3]
        @test hasnode(g, 2) && hasnode(g, 3)
        @test isneighbor(g, 2, 1) && isneighbor(g, 1, 3)
        g[1] = [4]
        @test !isneighbor(g, 1, 2) && !isneighbor(g, 3, 1) && isneighbor(g, 4, 1)
        @test !has_cycle(g)
        @test_throws ErrorException (g[1] = [1, 2])
        removeedge!(g, 1, 4)
        @test !isneighbor(g, 1, 4)

        tree = LFTNGraph{Int}()
        for (a, b) in ((1, 2), (2, 3), (3, 4), (2, 5))
            addedge!(tree, a, b)
        end
        @test shortest_path(tree, 1, 4) == [1, 2, 3, 4]
        @test find_eccentric_central_node(tree) == 2
        # Of two central nodes, the smaller one, whatever the order in which the nodes are
        # stored (with these labels, the larger central node comes first in the `Set`)
        for (a, b) in ((1, 2), (2, 1), (5, 9), (9, 5), (17, 4))
            path = LFTNGraph{Int}()
            foreach(e -> addedge!(path, e...), ((1000, a), (a, b), (b, 2000)))
            @test find_eccentric_central_node(path) == min(a, b)
        end
        @test find_eccentric_central_node(binary_tree_graph(8)[1]) == (2, 1)
        @test find_eccentric_central_node(fork_graph([8, 8])[1]) == (1, 1)
        @test find_eccentric_central_node(fork_graph([3, 3, 3, 3])[1]) == (2, 1)
        @test Set(nodes_from_bfs(tree, 1)) == Set(1 : 5)
        addedge!(tree, 4, 5)
        @test has_cycle(tree)

        apart = LFTNGraph{Int}()
        addedge!(apart, 1, 2)
        addnode!(apart, 10)
        @test_throws ErrorException find_eccentric_central_node(apart)
        @test_throws ErrorException find_sum_central_node(apart)
    end

    @testset "Index utilities and contraction order" begin
        s = siteinds("S=1/2", 4; conserve_qns = true)
        for md = 1 : 6
            @test dim(TNL.combineinds(s; maxdim = md)) <= md
            @test dim(TNL.indexintersection(s[1 : 3], s[2 : 4]; maxdim = md)) <= md
            @test dim(TNL.indexintersection(s[1 : 2], dag.(s[3 : 4]); maxdim = md)) <= md
        end
        # Without maxdim, every common sector is kept in full
        @test dim(TNL.indexintersection(s[1 : 2], s[3 : 4])) == 4
        sd = siteinds("S=1/2", 4)
        @test dim(TNL.combineinds(sd; maxdim = 3, maxqnblocks = 2)) == 3
        # Capping QN blocks: in proportion, at least one state each; the kept QN first
        blocks = [QN("Sz", 2) => 1, QN("Sz", 0) => 6, QN("Sz", -2) => 3]
        @test sum(last, TNL._cap_blockdims(blocks, 5)) <= 5
        @test all(x -> x.second >= 1, TNL._cap_blockdims(blocks, 5))
        @test first.(TNL._cap_blockdims(blocks, 2, QN("Sz", 2))) == [QN("Sz", 2), QN("Sz", 0)]
        @test TNL._degenerate_group_end([1.0, 1.0, 0.5], 1) == 2
        @test TNL._gse_cutoff(0.0, 100) > 0.0 && TNL._gse_cutoff(1e-7, 100) == 1e-7

        # A center with many links: the greedy order is used above 8 tensors
        Random.seed!(1234)
        for numarms in (5, 11)
            links = [Index(2, "l$jj") for jj = 1 : numarms]
            tens = ITensor[random_itensor(links...);
                           [random_itensor(dag(l), Index(3, "s")) for l in links]]
            seq = TNL._contraction_sequence(tens)
            @test norm(ITensors.contract(tens; sequence = seq) - contract(tens)) <
                  1e-10 * norm(contract(tens))
        end
    end

    @testset "Exports" begin
        @test !(:position in names(TenNetLib))
        @test :position! in names(TenNetLib)
        @test !(:dmrg in names(TenNetLib))
        @test all(x -> isdefined(TenNetLib, x), names(TenNetLib))
    end
end
