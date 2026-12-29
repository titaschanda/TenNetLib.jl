# MPO and environments of infinite MPS

The infinite MPO `UnitCellMPO` of a Hamiltonian given as `OpStrings`, and `UnitCellEnvs`, a
state with the environments of an MPO, on which VUMPS and iDMRG run. See
[how it works](advanced.md#The-environments).

**On this page:** [`UnitCellMPO`](@ref UnitCellMPO), [`UnitCellEnvs`](@ref UnitCellEnvs), [`getpsi`](@ref getpsi(sysenv::UnitCellEnvs)), [`truncate!`](@ref ITensorMPS.truncate!(sysenv::UnitCellEnvs)), [`subspace_expand!`](@ref subspace_expand!(sysenv::UnitCellEnvs)).

## The infinite MPO

```@docs
UnitCellMPO
UnitCellMPO(os::OpStrings{T}, sites::Vector{I}; cutoff::Float64 = Float64_threshold(), maxdim::Int = typemax(Int)) where {T <: Number, I <: Index}
ITensorMPS.siteinds(H::UnitCellMPO)
ITensorMPS.linkdims(H::UnitCellMPO)
```

## The environments

```@docs
UnitCellEnvs
UnitCellEnvs(psi::UnitCellMPS{I}, H::UnitCellMPO{I}; kwargs...) where I <: Index
getpsi(sysenv::UnitCellEnvs)
ITensorMPS.truncate!(sysenv::UnitCellEnvs; kwargs...)
subspace_expand!(sysenv::UnitCellEnvs; kwargs...)
```
