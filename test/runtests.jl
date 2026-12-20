using Test

# Each test file runs in its own module, so that the definitions of one file cannot replace
# those of another. The shared models and exact references are in `helpers.jl`.
function run_isolated(file::String)
    path = joinpath(@__DIR__, file)
    name = Symbol("Test_", replace(file, ".jl" => ""))
    @time Core.eval(Main, :(module $name
                               include($path)
                           end))
    return nothing
end

@testset "TenNetLib" begin
    for file in ("test_base.jl",
                 "test_mps_envs.jl", "test_mps_dmrg.jl", "test_mps_tdvp.jl",
                 "test_mps_tdvp_options.jl",
                 "test_lftn_networks.jl", "test_lftn_gates.jl", "test_lftn_operators.jl",
                 "test_lftn_envs.jl",
                 "test_lftn_ground.jl", "test_lftn_ground_fermions.jl",
                 "test_lftn_ground_hubbard.jl", "test_lftn_dmrg.jl",
                 "test_lftn_dmrg_options.jl", "test_lftn_excited.jl",
                 "test_lftn_tdvp_envs.jl", "test_lftn_tdvp.jl")
        @testset "$file" begin
            run_isolated(file)
        end
    end
end
