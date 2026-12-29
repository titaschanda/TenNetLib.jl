# TDVP for loop-free networks

`TDVPEngine` runs single-site TDVP on loop-free networks, the method of D. Bauernfeind and
M. Aichhorn,
[SciPost Phys. **8**, 024 (2020)](https://scipost.org/10.21468/SciPostPhys.8.2.024). The
engine is that of [TDVP for MPS](../mps/tdvp.md), with the same accessors, such as
[`getpsi`](@ref getpsi(engine::TDVPEngine)), [`getenergy`](@ref getenergy(engine::TDVPEngine))
and [`abstime`](@ref abstime(engine::TDVPEngine)), and the same
[`krylov_extend!`](@ref krylov_extend!(engine::TDVPEngine; kwargs...)). See the tutorial
[time evolution on a binary tree](tutorial_tdvp.md).

**On this page:** [`TDVPEngine`](@ref TDVPEngine(psi::AbstractLFTN, H)), [`tdvpsweep!`](@ref tdvpsweep!(engine::TDVPEngine{<:AbstractLFTNProjEnv}, time_step::Union{Float64, ComplexF64})), [`updateH!`](@ref updateH!(engine::TDVPEngine{<:AbstractLFTNProjEnv}, H)).

!!! note "Entropy"
    A network has no middle bond, so `getentropy` raises an error. Use
    `entanglement_entropy(psi, link)` with `psi = getpsi(engine)` instead.

```@docs
TDVPEngine(psi::AbstractLFTN, H)
tdvpsweep!(engine::TDVPEngine{<:AbstractLFTNProjEnv}, time_step::Union{Float64, ComplexF64})
updateH!(engine::TDVPEngine{<:AbstractLFTNProjEnv}, H)
```
