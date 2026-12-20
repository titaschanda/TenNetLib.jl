# TDVP for loop-free networks

The single-site TDVP of
[SciPost Phys. **8**, 024 (2020)](https://scipost.org/10.21468/SciPostPhys.8.2.024) for loop-free
networks. The engine, its accessors ([`getpsi`](@ref getpsi(engine::TDVPEngine)),
[`getenergy`](@ref getenergy(engine::TDVPEngine)), [`abstime`](@ref abstime(engine::TDVPEngine)) and
the others) and [`krylov_extend!`](@ref krylov_extend!(engine::TDVPEngine; kwargs...)) are those of
[TDVP for MPS](../mps/tdvp.md). See the tutorial
[Time evolution on loop-free networks](../tutorials/lftn_tdvp.md).

**On this page:** [`TDVPEngine`](@ref TDVPEngine(psi::AbstractLFTN, H)), [`tdvpsweep!`](@ref tdvpsweep!(engine::TDVPEngine{<:AbstractLFTNProjEnv}, time_step::Union{Float64, ComplexF64})), [`updateH!`](@ref updateH!(engine::TDVPEngine{<:AbstractLFTNProjEnv}, H)).

!!! warning "The bond dimensions do not grow"
    Only single-site TDVP is available: the bond dimensions stay those of the initial state.
    Start from a state with large enough bond dimensions, or enlarge them from time to time
    with `krylov_extend!(engine; extension_maxdim)`. `getentropy` raises an error: use
    `entropy(getpsi(engine), link)`.

```@docs
TDVPEngine(psi::AbstractLFTN, H)
tdvpsweep!(engine::TDVPEngine{<:AbstractLFTNProjEnv}, time_step::Union{Float64, ComplexF64})
updateH!(engine::TDVPEngine{<:AbstractLFTNProjEnv}, H)
```
