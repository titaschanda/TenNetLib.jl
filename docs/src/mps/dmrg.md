# DMRG for MPS

Ground and excited states of an MPS by DMRG. `dmrg2` and `dmrg1` find a ground or an excited
state in one call, [`DMRGParams`](@ref) holds the parameters of the sweeps, and `dmrg!` runs
DMRG on a `StateEnvs`. See the [DMRG tutorial](tutorial_dmrg.md) and
[How-to guides for finite MPS](howto.md).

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
