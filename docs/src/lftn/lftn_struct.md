# Networks: `LFTN` and `BTTN`

See [Tree tensor networks](../tutorials/trees.md) and
[Networks on any loop-free graph](../tutorials/graphs.md) for an introduction with examples.

## Nodes and links

Each tensor of a network sits on a node, a pair of integers `(ll, nn)`. In a `BTTN`, `ll` is the
layer (counted from the bottom) and `nn` the position in the layer (counted from the left). In
an `LFTN`, the labels can be chosen freely, except `(0, n)`, which stands for the site `n` in the
links. A link is an unordered pair of neighboring nodes.

```@docs
LFTNNode
LFTNLink
```

## Types

```@docs
AbstractLFTN
LFTN
BTTN
LFTN(psi::BTTN)
numlayers(psi::BTTN)
```

## Functions for both types

```@docs
ITensorMPS.siteinds(psi::AbstractLFTN)
ITensorMPS.siteind(psi::AbstractLFTN, n::Int)
numsites(psi::AbstractLFTN)
getgraph(psi::AbstractLFTN)
Base.getindex(psi::AbstractLFTN, node::LFTNNode)
Base.setindex!(psi::AbstractLFTN, tensor::ITensor, node::LFTNNode)
orthocenter(psi::AbstractLFTN)
Base.copy(psi::LFTN)
hasnode(psi::AbstractLFTN, node::LFTNNode)
isneighbor(psi::AbstractLFTN, node1::LFTNNode, node2::LFTNNode)
ITensorMPS.findsite(psi::AbstractLFTN, is)
ITensorMPS.findsites(psi::AbstractLFTN, is)
findnode(psi::AbstractLFTN, is)
findnodes(psi::AbstractLFTN, is)
sitenode(psi::AbstractLFTN, n::Int)
sitenodes(psi::AbstractLFTN, ns)
nodesites(psi::AbstractLFTN, node::LFTNNode)
ITensorMPS.linkind(psi::AbstractLFTN, node1::LFTNNode, node2::LFTNNode)
ITensorMPS.maxlinkdim(psi::AbstractLFTN)
LinearAlgebra.normalize!(psi::AbstractLFTN)
ITensors.inner(y::AbstractLFTN, x::AbstractLFTN)
LinearAlgebra.norm(psi::AbstractLFTN)
```

!!! info
    To conserve global symmetry, TenNetLib.jl uses a dummy index of dimension one whose flux
    fixes the superselection sector. This dummy index is attached to one of the tensors,
    usually the eccentric central node. Unlike MPS, the fluxes of all tensors are zero.

```@docs
ITensors.hasqns(psi::AbstractLFTN)
qnnode(psi::AbstractLFTN{ITensors.QNBlocks})
ITensorMPS.orthogonalize!(psi::AbstractLFTN, node::LFTNNode; kwargs...)
```
