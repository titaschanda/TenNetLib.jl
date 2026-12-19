using TenNetLib
using Test

@testset "MPS" begin
    @time include("test_MPS_DMRG.jl")
    @time include("test_MPS_TDVP.jl")
    @time include("test_MPO.jl")
end


@testset "LFTN" begin
    @time include("test_LFTN.jl")
    for file in ("test_types.jl", "test_ground_spins.jl", "test_ground_fermions.jl",
                 "test_ground_bosons.jl", "test_graphs.jl", "test_excited.jl",
                 "test_measure.jl", "test_checks.jl", "test_envs.jl",
                 "test_bttno.jl", "test_bttno_dmrg.jl",
                 "test_lftno.jl", "test_apply.jl")
        @time include(joinpath("lftn", file))
    end
end
