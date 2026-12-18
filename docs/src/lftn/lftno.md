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

Taking one node as the root, each link has a side away from the root. The root is the top
node `(numlayers, 1)` for a `BTTNO`, and the central node of the graph for an `LFTNO`. The
channels of a link are:
 - the identity on that side,
 - one complete term on that side, with its coefficient,
 - one channel for each distinct part, on that side, of the terms that cross the link.

The coefficient of a term is applied at the node where all its parts meet, so terms that
share a part share its channel. On each link, the coefficient matrix between the parts on
the two sides is decomposed by SVD, one block per QN sector, as in `MPO(::OpSum, sites)` of
ITensorMPS and [`MPO` from `OpStrings`](../mps/mpo.md). The singular values of all the blocks
of a link are truncated together: the discarded ones satisfy
`sum(σ.^2) <= cutoff * sum(all σ.^2)`. The energy error from the compression is of the order
of `sqrt(cutoff)` times the norm of the coefficients. With `cutoff = 0.0`, only the
numerically zero singular values are dropped. The links are tagged `"Link"`.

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
