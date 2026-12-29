# Time evolution of CAMPS

A `CliffordTDVPEngine` evolves a Clifford-augmented MPS in time. It holds a `TDVPEngine` of
the MPS part, together with the circuit and the Hamiltonian. `tdvpsweep!` advances the state
by one time step, and `clifford_disentangle!`, called between steps, moves entanglement from
the MPS part into the circuit. The [tutorial on time evolution](tutorial_tdvp.md) shows a
complete calculation, and the how-to guide on
[computing a dynamical correlation function](howto.md#Computing-a-dynamical-correlation-function)
starts the engine from a ground state of CA-DMRG.

**On this page:** [`CliffordTDVPEngine`](@ref CliffordTDVPEngine), [`tdvpsweep!`](@ref tdvpsweep!(engine::CliffordTDVPEngine, time_step::Union{Float64, ComplexF64})), [`clifford_disentangle!`](@ref clifford_disentangle!(engine::CliffordTDVPEngine)), [`krylov_extend!`](@ref krylov_extend!(engine::CliffordTDVPEngine)), [`updateH!`](@ref updateH!(engine::CliffordTDVPEngine, os::OpStrings)), [`getcircuit`](@ref getcircuit(engine::CliffordTDVPEngine)), [`getpsi`](@ref getpsi(engine::CliffordTDVPEngine)), [`measure`](@ref measure(::Type{T}, engine::CliffordTDVPEngine, args...) where T <: Union{ComplexF64, Float64}).

## The engine

```@docs
CliffordTDVPEngine
CliffordTDVPEngine(psi::MPS, os::OpStrings)
Base.copy(engine::CliffordTDVPEngine)
```

## Time steps and disentangling

```@docs
tdvpsweep!(engine::CliffordTDVPEngine, time_step::Union{Float64, ComplexF64})
clifford_disentangle!(engine::CliffordTDVPEngine)
krylov_extend!(engine::CliffordTDVPEngine)
updateH!(engine::CliffordTDVPEngine, os::OpStrings)
```

## The state and the data of the sweeps

```@docs
getcircuit(engine::CliffordTDVPEngine)
getpsi(engine::CliffordTDVPEngine)
measure(::Type{T}, engine::CliffordTDVPEngine, args...) where T <: Union{ComplexF64, Float64}
```
