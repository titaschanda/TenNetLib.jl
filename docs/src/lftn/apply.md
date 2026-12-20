# Applying gates and operators

`apply` applies a gate, a list of gates, or an `LFTNO` or `BTTNO` to a loop-free tensor
network, and returns a new network with the same structure. As in ITensors, `apply` is another
name for `product`, so the
headers of the docstrings below show `ITensors.product`.

```@docs
ITensors.product(o::ITensor, psi::AbstractLFTN)
```

```@docs
ITensors.product(H::AbstractLFTNO, psi::AbstractLFTN)
```
