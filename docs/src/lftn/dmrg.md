# DMRG for loop-free networks

Ground and excited states of a loop-free network by single-site DMRG, whose sweeps update
one node at a time. `dmrg1` finds a ground or an excited state in one call, and `dmrg!` runs
the stages of a [`DMRGParams`](@ref) on a `StateEnvs`. The links grow only while the noise
is on, and `cutoff` is used only then. See the tutorial
[DMRG on a binary tree](tutorial_dmrg.md) and the [how-to guides](howto.md).

**On this page:** [`dmrg1`](@ref dmrg1(psi0::AbstractLFTN, H::Union{CouplingModel, AbstractLFTNO}, params::DMRGParams; kwargs...)), [`dmrg!`](@ref dmrg!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, params::DMRGParams; kwargs...)).

## Single-site DMRG

```@docs
dmrg1(psi0::AbstractLFTN, H::Union{CouplingModel, AbstractLFTNO}, params::DMRGParams; kwargs...)
```

## DMRG on a `StateEnvs`

```@docs
dmrg!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, params::DMRGParams; kwargs...)
```
