# Performing DMRG

The sweeps are controlled by the same [`DMRGParams`](@ref) as for MPS. For loop-free tensor
networks, `cutoff` is used only in sweeps with noise; without noise, only `maxdim` truncates the
bonds, and the bonds cannot grow.

## A lower level DMRG function

Following function modifies `StateEnvs` in-place. Skip this function if you want to
avoid lower-level abstraction.

```@docs
dmrg!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, params::DMRGParams; kwargs...)
```

**Note:** With the inbuilt solver (`eig_solver`), an unknown option, e.g., a misspelt one,
gives an error.

## Higher level DMRG function

```@docs
dmrg1(psi0::AbstractLFTN, H::Union{CouplingModel, AbstractLFTNO}, params::DMRGParams; kwargs...)
```
