# Applying gates and operators

`apply` applies a gate, a list of gates, or an `LFTNO` or a `BTTNO` to a loop-free network, and
returns a new network with the same structure. To apply a Hamiltonian given as a
`CouplingModel`, use [`applyH`](@ref applyH(H::CouplingModel, phi::AbstractLFTN; kwargs...)).
As in ITensors, `apply` is another name for `product`, so the headers of the docstrings below
show `ITensors.product`.

**On this page:** [`apply` of a gate](@ref ITensors.product(o::ITensor, psi::AbstractLFTN)), [`apply` of an operator](@ref ITensors.product(H::AbstractLFTNO, psi::AbstractLFTN)).

## Gates

```@docs
ITensors.product(o::ITensor, psi::AbstractLFTN)
```

## Operators

```@docs
ITensors.product(H::AbstractLFTNO, psi::AbstractLFTN)
```
