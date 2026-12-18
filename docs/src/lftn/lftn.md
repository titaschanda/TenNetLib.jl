# Loop-free Tensor Networks (LFTN)

A loop-free tensor network (LFTN) is a tensor network whose graph has no loops. TenNetLib.jl
defines two types of them:

 - `LFTN`: a network on **any** loop-free graph, e.g., a Fork Tensor Network, a star, a chain
   of nodes, or an uneven tree. Sites can sit on any node.
 - `BTTN`: a Binary Tree Tensor Network, i.e., a layered binary tree (see below). It is a
   special case of `LFTN`. Some methods are only defined for it.

Both are subtypes of `AbstractLFTN`, and every function written for `AbstractLFTN` (generating
states, moving the orthogonality center, DMRG, measurements) works for both.

| Binary Tree Tensor Network for a system of size 16 |
|-------------------------|
| ![Binary Tree Tensor Network](TTN.png) |

Due to enhanced connectivity in the structure of tree tensor networks, they can support
long-range quantum correlations compared to MPS. Moreover, simulations for systems with periodic
boundary conditions (PBC) are almost as efficient as the same with open boundary conditions
(OBC). Tree tensor networks have found their place for simulating 2D or pseudo-2D
ladder/cylinder systems with PBC where the performance of MPS is not adequate.

TenNetLib.jl implements the unconstrained single-site optimization (DMRG) for obtaining
ground as well as excited states as described in
[Phys. Rev. B **90**, 125154 (2014)](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.90.125154)
and [SciPost Phys. Lect. Notes 8 (2019)](https://scipost.org/10.21468/SciPostPhysLectNotes.8).

---

Each tensor in the network is indexed by a node, a pair (`Tuple`) of `Int`s = `(ll, nn)`.
```@docs
LFTNNode
```
In a `BTTN`, `ll` denotes the layer index and `nn` denotes the tensor index at each layer (see
the image above). The counting for `ll` starts at the bottom (towards the top level), while `nn`
counts from left. In an `LFTN`, the labels can be chosen freely. The structure of the network is
defined by a [`Graph{LFTNNode}`](@ref "The Graph object") object. The link / bond between two
neighboring nodes is denoted by an `LFTNLink` object, an **unordered** pair of nodes.
```@docs
LFTNLink
```
!!! info
    The order of the nodes inside `LFTNLink` is irrelevant, i.e.,
    `LFTNLink(node1, node2) == LFTNLink(node2, node1)`.

---

!!! info
    The `BTTN` can automatically handle system-sizes that are not powers of 2. No special care
    is needed for such system-sizes.

| BTTN for system-size 12 | BTTN for system-size 14|
|------------------------|-----------------------|
| Sites 1, 4, 7, 11 are directly connected to `ll=2` tensors | Sites 5, 12 are directly connected to `ll=2` tensors |
| Nodes (1,1), (1,3), (1,5), (1,7) are removed | Nodes (1,3), (1,7) are removed | 
| ![BTTN size 12](ttn_12.png) | ![BTTN size 14](ttn_14.png) |

!!! tip
    For 2D systems, use a mapping from the 2D lattice to a 1D chain using Hilbert curve, as
    shown in [Quantum **5**, 556 (2021)](https://quantum-journal.org/papers/q-2021-09-29-556/)
