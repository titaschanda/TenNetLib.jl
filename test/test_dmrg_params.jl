# Sweep schedules shared by MPS, loop-free networks and CAMPS

include("helpers.jl")

@testset "DMRGParams" begin
    @test_throws "At least one stage" DMRGParams(; maxdim = Int[], nsweeps = Int[])
    @test_throws "Size mismatch" DMRGParams(; maxdim = [2], nsweeps = [2], cutoff = [0, 0])
    @test_throws "positive" DMRGParams(; maxdim = [2, 0], nsweeps = [1, 1])
    @test_throws "positive" DMRGParams([2], [-1], [0.0], [0.0], [1.0], [-1])
    for x in (-1.0, NaN, Inf)
        @test_throws "cutoff" DMRGParams(; maxdim = [2], nsweeps = [1], cutoff = x)
        @test_throws "noise" DMRGParams(; maxdim = [2], nsweeps = [1], noise = x)
        @test_throws "noisedecay" DMRGParams(; maxdim = [2], nsweeps = [1], noisedecay = x)
    end
    @test_throws "noisedecay" DMRGParams(; maxdim = [2], nsweeps = [1], noisedecay = 0)
    p = DMRGParams(; maxdim = [2], nsweeps = [1], cutoff = 0, disable_noise_after = 0)
    @test p.disable_noise_after == [0]
end

@testset "Two consecutive sweeps without noise in each stage" begin
    Random.seed!(1234)
    s = siteinds("S=1/2", 4)
    os = opstrings(heisenberg(4))
    psi = random_mps(s; linkdims = 2)
    mps = StateEnvs(psi, MPO(os, s))
    tree = StateEnvs(random_bttn(s; linkdims = 2), CouplingModel(os, s))
    p = DMRGParams(; maxdim = [4, 4], nsweeps = [5, 5], noise = [1e-4, 0.0],
                   disable_noise_after = 1)
    # Loose goals allow stopping as soon as two sweeps can be compared.
    sw = dmrg!(mps, p, 2; entropy_err_goal = 1e6, outputlevel = 0)
    @test sw.sweepcount == 5
    sw = dmrg!(tree, p; energy_err_goal = 1e6, outputlevel = 0, expand_dim = 2)
    @test sw.sweepcount == 5
    log = printed(() -> clifford_dmrg(psi, os, p; energy_err_goal = 1e6,
                                       clifford_startdim = 100, outputlevel = 1))
    @test occursin("Error goal for maxdim=4 met at sweep 3", log)
    @test occursin("Error goal for maxdim=4 met at sweep 5", log)

    p.nsweeps[2] = 0
    @test_throws "nsweeps" dmrg!(mps, p, 2)
    @test_throws "nsweeps" dmrg!(tree, p)
    @test_throws "nsweeps" clifford_dmrg(psi, os, p)
end
