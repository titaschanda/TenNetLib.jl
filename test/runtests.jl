using Test

# Each test file runs in its own module, so that the helpers of one file (e.g. `hubbard`)
# cannot replace those of another
function run_isolated(file::String)
    path = joinpath(@__DIR__, file)
    name = Symbol("Test_", replace(file, ".jl" => "", "/" => "_"))
    @time Core.eval(Main, :(module $name
                               include($path)
                           end))
    return nothing
end

@testset "Base" begin
    run_isolated("test_base.jl")
end

@testset "MPS" begin
    for file in ("test_MPS_DMRG.jl", "test_MPS_TDVP.jl", "test_MPO.jl")
        run_isolated(file)
    end
end

@testset "LFTN" begin
    for file in ("test_types.jl", "test_ground_spins.jl", "test_ground_fermions.jl",
                 "test_ground_bosons.jl", "test_graphs.jl", "test_excited.jl",
                 "test_measure.jl", "test_checks.jl", "test_envs.jl",
                 "test_bttno.jl", "test_bttno_dmrg.jl",
                 "test_lftno.jl", "test_apply.jl", "test_features.jl")
        run_isolated(joinpath("lftn", file))
    end
end
