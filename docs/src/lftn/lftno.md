# Operators: LFTNO and BTTNO

The Hamiltonian of a loop-free tensor network can also be given as a loop-free tensor network
operator, with the structure of the network:
 - `LFTNO`: for any loop-free graph. It takes the graph and the node of each site, as
   `random_lftn` does, or the structure of a network.
 - `BTTNO`: for a `BTTN`. Its structure is fixed by the number of sites, as for `random_bttn`.

Both are subtypes of `AbstractLFTNO`, as `LFTN` and `BTTN` are subtypes of `AbstractLFTN`.

A `CouplingModel` applies the terms one by one, and its cost grows with the number of terms
that cross the bonds. An operator sums all the terms on each bond into one channel index,
compressed by SVD. It is much faster for long-range interactions; for short-range ones,
`CouplingModel` can be slightly faster.

## Construction

The root is the top node `(numlayers, 1)` for a `BTTNO`, and the central node of the graph for an
`LFTNO`. The construction is explained in [How operators are built](../concepts/operators.md).
The links are tagged `"Link,n=ll_nn"`.

```@docs
AbstractLFTNO
LFTNO
BTTNO
```

## Using an operator

`StateEnvs`, `dmrg1` and `inner` accept an `LFTNO` or a `BTTNO` with the structure and the
sites of the network.

```@docs
inner(y::AbstractLFTN, H::AbstractLFTNO, x::AbstractLFTN)
```

## Lookups

```@docs
ITensorMPS.siteinds(H::AbstractLFTNO)
ITensorMPS.linkind(H::AbstractLFTNO, node1::LFTNNode, node2::LFTNNode)
numlayers(H::BTTNO)
```
