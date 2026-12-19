include(joinpath("lftn", "common.jl"))

function heisenberg_opstrings(N::Int; J2::Float64 = 0.0)
    os = OpStrings()
    for jj = 1 : N - 1
        os += 1.0, "Sz" => jj, "Sz" => jj + 1
        os += 0.5, "S+" => jj, "S-" => jj + 1
        os += 0.5, "S-" => jj, "S+" => jj + 1
    end
    for jj = 1 : N - 2
        os += J2, "Sz" => jj, "Sz" => jj + 2
        os += J2 / 2, "S+" => jj, "S-" => jj + 2
        os += J2 / 2, "S-" => jj, "S+" => jj + 2
    end
    return os
end

@testset "Base" begin
    @testset "CouplingModel: chunks of any size" begin
        # Three terms on each support: with `chunksize = 2`, one term is left alone in a
        # chunk, and is summed with the compressed chunk
        Random.seed!(1234)
        N = 6
        g, sn = chain_graph(N)
        for useqn in (true, false), chunksize in (2, 3, 12)
            s = siteinds("S=1/2", N; conserve_qns = useqn)
            os = heisenberg_opstrings(N; J2 = 0.4)
            psi = random_lftn(s, g, sn; linkdims = 4, qn = QN("Sz", 0))
            cm = CouplingModel(os, s; chunksize = chunksize)
            @test max_energy_difference(psi, cm, LFTNO(os, psi)) < 1e-12
        end
    end

    @testset "OpStrings and CouplingModel errors" begin
        s = siteinds("S=1/2", 4)
        @test_throws ErrorException CouplingModel(OpStrings(), s)
        os = OpStrings()
        os += 1.0, "Sz" => 1
        os += -1.0, "Sz" => 1
        @test_throws ErrorException CouplingModel(os, s)
        @test_throws ErrorException add!(OpStrings(), 1.0, Pair{String, Int}[])
    end

    @testset "combineinds and indexintersection keep maxdim" begin
        s = siteinds("S=1/2", 4; conserve_qns = true)
        for md = 1 : 6
            @test dim(TenNetLib.combineinds(s; maxdim = md)) <= md
            @test dim(TenNetLib.indexintersection(s[1 : 3], s[2 : 4]; maxdim = md)) <= md
            @test dim(TenNetLib.indexintersection(s[1 : 2], dag.(s[3 : 4]); maxdim = md)) <= md
        end
        # Without maxdim, every common sector is kept in full
        @test dim(TenNetLib.indexintersection(s[1 : 2], s[3 : 4])) == 4
        sd = siteinds("S=1/2", 4)
        @test dim(TenNetLib.combineinds(sd; maxdim = 3, maxqnblocks = 2)) == 3
        @test dim(TenNetLib.indexintersection(sd[1 : 2], sd[3 : 4]; maxdim = 3, maxqnblocks = 2)) == 3
    end

    @testset "Graph" begin
        g = Graph{Int}()
        g[1] = [2, 3]
        @test hasnode(g, 2) && hasnode(g, 3)
        @test isneighbor(g, 2, 1) && isneighbor(g, 1, 3)
        g[1] = [4]
        @test !isneighbor(g, 1, 2) && !isneighbor(g, 3, 1) && isneighbor(g, 4, 1)
        @test !has_cycle(g)
        @test_throws ErrorException (g[1] = [1, 2])

        apart = Graph{Int}()
        addedge!(apart, 1, 2)
        addedge!(apart, 2, 3)
        addnode!(apart, 10)
        @test_throws ErrorException find_eccentric_central_node(apart)
        @test_throws ErrorException find_sum_central_node(apart)
        addedge!(apart, 3, 10)
        @test find_eccentric_central_node(apart) in (2, 3)
    end

    @testset "Contraction order: exhaustive and greedy" begin
        # A center with many links: the greedy order is used above 8 tensors
        Random.seed!(1234)
        for numarms in (5, 11)
            links = [Index(2, "l$jj") for jj = 1 : numarms]
            center = random_itensor(links...)
            arms = [random_itensor(dag(l), Index(3, "s")) for l in links]
            tens = ITensor[center; arms]
            seq = TenNetLib._contraction_sequence(tens)
            @test norm(ITensors.contract(tens; sequence = seq) - contract(tens)) <
                  1e-10 * norm(contract(tens))
        end
    end

    @testset "Exports" begin
        @test !(:position in names(TenNetLib))
        @test :position! in names(TenNetLib)
    end
end
