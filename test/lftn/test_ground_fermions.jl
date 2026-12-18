include("ground_common.jl")

@testset "Ground states: complex fermions" begin
    @testset "Fermions with complex long-range hopping, N=8" begin
        check_ground("Fermion", 8, complex_fermions(8), QN(("Nf", 4, -1)), [("N", 4.0)])
    end
end
