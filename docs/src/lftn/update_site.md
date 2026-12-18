# Perform local updates

At the lowest-level of abstraction, TenNetLib.jl allows for updating the `StateEnvs` at each
node manually.

Skip this part if you want to avoid lower-level abstraction.

```@docs
update_position!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, solver, node::LFTNNode; time_step::Union{Float64, ComplexF64, Nothing} = nothing, normalize::Bool = true, maxdim::Int = typemax(Int), mindim::Int = 1, cutoff::Float64 = Float64_threshold(), svd_alg::String = "divide_and_conquer", kwargs...)
```

TenNetLib.jl implements the subspace expansion method described in
[SciPost Phys. Lect. Notes 8 (2019)](https://scipost.org/10.21468/SciPostPhysLectNotes.8) to
increase the bond dimension between two neighboring nodes.

```@docs
subspace_expand!(psi::AbstractLFTN, node::LFTNNode, nextnode::LFTNNode, max_expand_dim::Int, noise::Float64)
```
