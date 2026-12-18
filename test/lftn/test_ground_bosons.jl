include("ground_common.jl")

@testset "Ground states: Hubbard and bosons" begin
    @testset "Hubbard, N=5" begin
        N = 5
        terms = Any[]
        for jj = 1 : N-1, (cd, c) in (("Cdagup", "Cup"), ("Cdagdn", "Cdn"))
            push!(terms, (-1.0, [(cd, jj), (c, jj+1)]), (-1.0, [(cd, jj+1), (c, jj)]))
        end
        for jj = 1 : N
            push!(terms, (4.0, [("Nupdn", jj)]))
        end
        check_ground("Electron", N, terms, QN(("Nf", 5, -1), ("Sz", 1)),
                     [("Ntot", 5.0), ("Sz", 0.5)])
    end
    @testset "Bose-Hubbard, N=6" begin
        N = 6
        terms = Any[]
        for jj = 1 : N-1
            push!(terms, (-1.0, [("Adag", jj), ("A", jj+1)]), (-1.0, [("Adag", jj+1), ("A", jj)]))
        end
        for jj = 1 : N
            push!(terms, (1.0, [("N", jj), ("N", jj)]), (-1.0, [("N", jj)]))
        end
        check_ground("Boson", N, terms, QN("Number", 6), [("N", 6.0)]; dim = 3)
    end
end
