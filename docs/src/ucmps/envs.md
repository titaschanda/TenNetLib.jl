# MPO and environments of infinite MPS

The Hamiltonian of an infinite MPS is a `UnitCellMPO`, built from `OpStrings`. A
`UnitCellEnvs` holds a state with the environments of a `UnitCellMPO`. VUMPS and iDMRG run
on it, as DMRG runs on a `StateEnvs` for a finite MPS. The state of a `UnitCellEnvs` is read
with `getpsi`, and its bonds are truncated or grown with `truncate!` and `subspace_expand!`.
How it works: [the infinite MPO](advanced.md#The-infinite-MPO) and
[the environments](advanced.md#Environments).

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
```

## Truncation and growth of the bonds

```@docs
ITensorMPS.truncate!(sysenv::UnitCellEnvs; kwargs...)
subspace_expand!(sysenv::UnitCellEnvs; kwargs...)
```
