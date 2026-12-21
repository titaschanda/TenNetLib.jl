# DMRG for MPS

Ground and excited states of an MPS by DMRG: `dmrg2` and `dmrg1` in one call, the parameters
of the sweeps in [`DMRGParams`](@ref), and `dmrg!`, which runs DMRG on a `StateEnvs`. See the
[DMRG tutorial](../tutorials/dmrg.md) and [Tasks with MPS](../howto/mps.md).

**On this page:** [`dmrg2`](@ref dmrg2(psi0::MPS, H::T, params::DMRGParams; kwargs...) where T <: Union{MPO, Vector{MPO}, CouplingModel}), [`dmrg1`](@ref dmrg1(psi0::MPS, H::T, params::DMRGParams; kwargs...) where T <: Union{MPO, Vector{MPO}, CouplingModel}), [`DMRGParams`](@ref DMRGParams), [`dmrg!`](@ref dmrg!(sysenv::StateEnvs{<:ProjEnv}, params::DMRGParams, nsite::Int; kwargs...)).

## Two-site and single-site DMRG

```@docs
dmrg2(psi0::MPS, H::T, params::DMRGParams; kwargs...) where T <: Union{MPO, Vector{MPO}, CouplingModel}
dmrg1(psi0::MPS, H::T, params::DMRGParams; kwargs...) where T <: Union{MPO, Vector{MPO}, CouplingModel}
```

## Parameters

```@docs
DMRGParams
DMRGParams(;maxdim::Vector{Int}, nsweeps::Vector{Int}, cutoff::Union{Vector{<:Real}, Real} = Float64_threshold(), noise::Union{Vector{<:Real}, Real} = 0.0, noisedecay::Union{Vector{<:Real}, Real} = 1.0, disable_noise_after::Union{Vector{Int}, Int} = -1)
Base.copy(params::DMRGParams)
```

## DMRG on a `StateEnvs`

```@docs
dmrg!(sysenv::StateEnvs{<:ProjEnv}, params::DMRGParams, nsite::Int; kwargs...)
```
