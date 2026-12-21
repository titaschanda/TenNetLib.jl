# Circuits and disentangling

A Clifford-augmented MPS $|\Psi\rangle = C^\dagger |\phi\rangle$ keeps its gates in a
`CliffordCircuit`. This page documents the circuit itself, `clifford_disentangle`, which turns
any MPS into a CAMPS, and the functions that rotate an operator into the frame of a circuit,
$C O C^\dagger$. The [overview](overview.md) explains the idea, and the
[how-to guides](howto.md) show these functions in use.

**On this page:** [`CliffordCircuit`](@ref CliffordCircuit), [`clifford_disentangle`](@ref clifford_disentangle(psi::MPS; kwargs...)), [`clifford_rotate`](@ref clifford_rotate(circuit::CliffordCircuit, os::OpStrings, sites::Vector{Index{T}}) where T), [`clifford_rotate_opstrings`](@ref clifford_rotate_opstrings(circuit::CliffordCircuit, os::OpStrings, sites::Vector{<:Index})).

## Circuits

```@docs
CliffordCircuit
```

## Disentangling

```@docs
clifford_disentangle(psi::MPS; kwargs...)
clifford_disentangle(phi::MPS, circuit::CliffordCircuit; kwargs...)
```

## Rotated operators

```@docs
clifford_rotate(circuit::CliffordCircuit, os::OpStrings, sites::Vector{Index{T}}) where T
clifford_rotate_opstrings(circuit::CliffordCircuit, os::OpStrings, sites::Vector{<:Index})
```
