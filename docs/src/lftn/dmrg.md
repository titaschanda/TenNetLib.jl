# DMRG for loop-free networks

DMRG for loop-free tensor networks updates one node at a time, with the sweeps set by
[`DMRGParams`](@ref). The links grow only while the noise is on, and `cutoff` is used only
then. See the tutorial [DMRG on loop-free networks](../tutorials/lftn_dmrg.md).

**On this page:** [`dmrg1`](@ref dmrg1(psi0::AbstractLFTN, H::Union{CouplingModel, AbstractLFTNO}, params::DMRGParams; kwargs...)), [`dmrg!`](@ref dmrg!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, params::DMRGParams; kwargs...)).

## Single-site DMRG

```@docs
dmrg1(psi0::AbstractLFTN, H::Union{CouplingModel, AbstractLFTNO}, params::DMRGParams; kwargs...)
```

## DMRG on a `StateEnvs`

```@docs
dmrg!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, params::DMRGParams; kwargs...)
```
