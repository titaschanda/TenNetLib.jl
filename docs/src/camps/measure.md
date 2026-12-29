# Measurements, operators and overlaps

These functions work with the state $|\Psi\rangle = C^\dagger |\phi\rangle$ itself: they
compute expectation values, apply operators and take overlaps. Each takes the circuit $C$
along with the MPS part `phi`. The [how-to guides](howto.md) show them in use, for instance in
[computing a dynamical correlation function](howto.md#Computing-a-dynamical-correlation-function),
which combines `apply` and `inner` with a time evolution.

**On this page:** [`measure`](@ref measure(::Type{T}, circuit::CliffordCircuit, phi::MPS, opstr::String, pos::Int) where T <: Union{ComplexF64, Float64}), [`apply`](@ref ITensors.apply(os::OpStrings, circuit::CliffordCircuit, phi::MPS)), [`inner`](@ref ITensors.inner(phi_a::MPS, circuit_a::CliffordCircuit, phi_b::MPS, circuit_b::CliffordCircuit)).

## Expectation values

```@docs
measure(::Type{T}, circuit::CliffordCircuit, phi::MPS, opstr::String, pos::Int) where T <: Union{ComplexF64, Float64}
measure(::Type{T}, circuit::CliffordCircuit, phi::MPS, opstr::String) where T <: Union{ComplexF64, Float64}
measure(::Type{T}, circuit::CliffordCircuit, phi::MPS, oppairs::Vector{Pair{String, Int}}) where T <: Union{ComplexF64, Float64}
measure(::Type{T}, circuit::CliffordCircuit, phi::MPS, os::OpStrings) where T <: Union{ComplexF64, Float64}
```

## Operators and overlaps

```@docs
ITensors.apply(os::OpStrings, circuit::CliffordCircuit, phi::MPS)
ITensors.inner(phi_a::MPS, circuit_a::CliffordCircuit, phi_b::MPS, circuit_b::CliffordCircuit)
```
