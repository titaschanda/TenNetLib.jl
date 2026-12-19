# Applying gates and operators

`apply` (the same function as `product`, as in ITensors) applies a gate, a list of gates, or an
`LFTNO`/`BTTNO` to a loop-free tensor network, and returns a new network with the same
structure. See [Gates and operators on tree tensor networks](../tutorials/apply.md) for
examples: Trotter circuits, gates that change the symmetry sector, and $H|\psi\rangle$.

## Gates

```@docs
ITensors.product(o::ITensor, psi::AbstractLFTN)
```

## Operators

```@docs
ITensors.product(H::AbstractLFTNO, psi::AbstractLFTN)
```
