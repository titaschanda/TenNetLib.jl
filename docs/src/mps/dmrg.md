# Performing DMRG

Functions to perform (and control) DMRG runs. See [Ground and excited states of MPS](../tutorials/mps_dmrg.md) for examples.

## `DMRGParams`

TenNetLib.jl defines a struct, called  `DMRGParams`, to control DMRG simulations.

```@docs
DMRGParams
DMRGParams(;maxdim::Vector{Int}, nsweeps::Vector{Int}, cutoff::Union{Vector{<:Real}, Real} = Float64_threshold(), noise::Union{Vector{<:Real}, Real} = 0.0, noisedecay::Union{Vector{<:Real}, Real} = 1.0, disable_noise_after::Union{Vector{Int}, Int} = typemax(Int))
Base.copy(params::DMRGParams)
```

## A lower level DMRG function

The following function modifies the `StateEnvs` in place.

```@docs
dmrg!(sysenv::StateEnvs{<:ProjEnv}, params::DMRGParams, nsite::Int; kwargs...)
```

**Note:** With the inbuilt solvers (`eig_solver` and `exp_solver`), an unknown option, e.g., a
misspelt one, gives an error.

## Higher level DMRG functions

Standard two- and single-site DMRG functions. Single-site DMRG can increase the bond-dimension
if `noise > Float64_threshold()`.
```@docs
dmrg2(psi0::MPS, H::T, params::DMRGParams; kwargs...) where T <: Union{MPO, Vector{MPO}, CouplingModel}
dmrg1(psi0::MPS, H::T, params::DMRGParams; kwargs...) where T <: Union{MPO, Vector{MPO}, CouplingModel}
```

