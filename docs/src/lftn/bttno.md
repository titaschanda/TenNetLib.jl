# Tree tensor network operators (BTTNO)

For a `BTTN`, the Hamiltonian can also be given as a binary tree tensor network operator
`BTTNO`, with the structure of the network. A `CouplingModel` applies the terms one by one,
and its cost grows with the number of terms that cross the bonds. A `BTTNO` sums all the
terms on each bond into one channel index, compressed by SVD. It is much faster for
long-range interactions; for short-range ones, `CouplingModel` can be slightly faster.

## Construction

Taking the top node `(numlayers, 1)` as the root, each link has a side away from the root.
The channels of a link are:
 - the identity on that side,
 - one complete term on that side, with its coefficient,
 - one channel for each distinct part, on that side, of the terms that cross the link.

The coefficient of a term is applied at the node where all its parts meet, so terms that
share a part share its channel. On each link, the coefficient matrix between the parts on
the two sides is decomposed by SVD, separately for each QN sector, and only the singular
values above `cutoff` are kept, as in `MPO(::OpSum, sites)` of ITensorMPS. The energy error
from the compression is of the order of `sqrt(cutoff)` times the norm of the coefficients.
With `cutoff = 0.0`, only the numerically zero singular values are dropped.

```@docs
BTTNO
```

## Using a BTTNO

`StateEnvs`, `dmrg1` and `inner` accept a `BTTNO` with the structure and the sites of the
network.

```@docs
inner(y::AbstractLFTN, H::BTTNO, x::AbstractLFTN)
```

## Lookups

```@docs
ITensorMPS.siteinds(H::BTTNO)
ITensorMPS.linkind(H::BTTNO, node1::LFTNNode, node2::LFTNNode)
```
