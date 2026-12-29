# Local updates of loop-free networks

The update of one node of a loop-free network, and the enlargement of one link by subspace
expansion: the steps that
[`fullsweep!`](@ref fullsweep!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any, ::SweepData))
repeats along the sweep path. The subspace expansion is that of P. Silvi et al., *The Tensor
Networks Anthology*,
[SciPost Phys. Lect. Notes **8** (2019)](https://scipost.org/10.21468/SciPostPhysLectNotes.8).

**On this page:** [`update_position!`](@ref update_position!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any, ::LFTNNode)), [`subspace_expand!`](@ref subspace_expand!(psi::AbstractLFTN, node::LFTNNode, nextnode::LFTNNode, max_expand_dim::Int, noise::Float64)).

```@docs
update_position!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, solver, node::LFTNNode; time_step::Union{Float64, ComplexF64, Nothing} = nothing, normalize::Bool = true, maxdim::Int = typemax(Int), mindim::Int = 1, cutoff::Float64 = Float64_threshold(), svd_alg::String = "divide_and_conquer", kwargs...)
```

```@docs
subspace_expand!(psi::AbstractLFTN, node::LFTNNode, nextnode::LFTNNode, max_expand_dim::Int, noise::Float64)
```
