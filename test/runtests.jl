using Test

# Each test file runs in its own module, so that the definitions of one file cannot replace
# those of another. The shared models and exact references are in `helpers.jl`. Every file
# `test_*.jl` of this folder is run.
function run_isolated(file::String)
    path = joinpath(@__DIR__, file)
    name = Symbol("Test_", replace(file, ".jl" => ""))
    @time Core.eval(Main, :(module $name
                               include($path)
                           end))
    return nothing
end

@testset "TenNetLib" begin
    for file in sort(filter(f -> startswith(f, "test_") && endswith(f, ".jl"), readdir(@__DIR__)))
        @testset "$file" begin
            run_isolated(file)
        end
    end
end
