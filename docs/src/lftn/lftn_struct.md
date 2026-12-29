# LFTN and BTTN

The types of loop-free networks, `LFTN` on any loop-free graph and `BTTN` on a binary tree,
their nodes and links, and the functions to inspect, orthogonalize, add and draw them. See
the tutorial [building networks](tutorial_networks.md) and the [how-to guides](howto.md).
Several functions add methods to functions of ITensors, ITensorMPS or LinearAlgebra, such as
`orthogonalize!`, `linkind`, `inner` and `norm`. Their headers show the module in which the
function is defined.

**On this page:** [`LFTNNode`](@ref LFTNNode), [`LFTNLink`](@ref LFTNLink), [`AbstractLFTN`](@ref AbstractLFTN), [`LFTN`](@ref LFTN), [`BTTN`](@ref BTTN), [`numlayers`](@ref numlayers(psi::BTTN)), [`numsites`](@ref numsites(psi::AbstractLFTN)), [`siteinds`](@ref ITensorMPS.siteinds(psi::AbstractLFTN)), [`siteind`](@ref ITensorMPS.siteind(psi::AbstractLFTN, n::Int)), [`getgraph`](@ref getgraph(psi::AbstractLFTN)), [`hasnode`](@ref hasnode(psi::AbstractLFTN, node::LFTNNode)), [`isneighbor`](@ref isneighbor(psi::AbstractLFTN, node1::LFTNNode, node2::LFTNNode)), [`sitenode`](@ref sitenode(psi::AbstractLFTN, n::Int)), [`sitenodes`](@ref sitenodes(psi::AbstractLFTN, ns)), [`nodesites`](@ref nodesites(psi::AbstractLFTN, node::LFTNNode)), [`findsite`](@ref ITensorMPS.findsite(psi::AbstractLFTN, is)), [`findsites`](@ref ITensorMPS.findsites(psi::AbstractLFTN, is)), [`findnode`](@ref findnode(psi::AbstractLFTN, is)), [`findnodes`](@ref findnodes(psi::AbstractLFTN, is)), [`linkind`](@ref ITensorMPS.linkind(psi::AbstractLFTN, node1::LFTNNode, node2::LFTNNode)), [`maxlinkdim`](@ref ITensorMPS.maxlinkdim(psi::AbstractLFTN)), [`orthocenter`](@ref orthocenter(psi::AbstractLFTN)), [`orthogonalize!`](@ref ITensorMPS.orthogonalize!(psi::AbstractLFTN, node::LFTNNode; kwargs...)), [`normalize!`](@ref LinearAlgebra.normalize!(psi::AbstractLFTN)), [`norm`](@ref LinearAlgebra.norm(psi::AbstractLFTN)), [`inner`](@ref ITensors.inner(y::AbstractLFTN, x::AbstractLFTN)), [`hasqns`](@ref ITensors.hasqns(psi::AbstractLFTN)), [`qnnode`](@ref qnnode(psi::AbstractLFTN{ITensors.QNBlocks})), [`move_qnnode!`](@ref move_qnnode!(psi::AbstractLFTN, node::LFTNNode)), [`+`](@ref Base.:+(psi1::AbstractLFTN, psi2::AbstractLFTN, psis::AbstractLFTN...; kwargs...)), [`-`](@ref -(psi::AbstractLFTN)), [`*`](@ref Base.:*(c::Number, psi::AbstractLFTN)), [`add!`](@ref ITensorMPS.add!(psi::AbstractLFTN, phi::AbstractLFTN, phis::AbstractLFTN...; kwargs...)), [`draw_network`](@ref draw_network(psi::AbstractLFTN)), [`NetworkDrawing`](@ref NetworkDrawing).

## Nodes and links

A node is a pair of integers `(ll, nn)`. In a `BTTN`, `ll` is the layer, counted from the
bottom, and `nn` the position in the layer, counted from the left. In an `LFTN`, the labels can
be chosen freely, except `(0, n)`, which is reserved for the sites. A link is an unordered
pair of neighboring nodes.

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
Base.copy(psi::LFTN)
Base.copy(psi::BTTN)
```

## Sites, nodes and tensors

```@docs
numsites(psi::AbstractLFTN)
ITensorMPS.siteinds(psi::AbstractLFTN)
ITensorMPS.siteind(psi::AbstractLFTN, n::Int)
getgraph(psi::AbstractLFTN)
hasnode(psi::AbstractLFTN, node::LFTNNode)
isneighbor(psi::AbstractLFTN, node1::LFTNNode, node2::LFTNNode)
sitenode(psi::AbstractLFTN, n::Int)
sitenodes(psi::AbstractLFTN, ns)
nodesites(psi::AbstractLFTN, node::LFTNNode)
ITensorMPS.findsite(psi::AbstractLFTN, is)
ITensorMPS.findsites(psi::AbstractLFTN, is)
findnode(psi::AbstractLFTN, is)
findnodes(psi::AbstractLFTN, is)
Base.getindex(psi::AbstractLFTN, node::LFTNNode)
Base.setindex!(psi::AbstractLFTN, tensor::ITensor, node::LFTNNode)
ITensorMPS.linkind(psi::AbstractLFTN, node1::LFTNNode, node2::LFTNNode)
ITensorMPS.maxlinkdim(psi::AbstractLFTN)
```

## Canonical form

```@docs
orthocenter(psi::AbstractLFTN)
ITensorMPS.orthogonalize!(psi::AbstractLFTN, node::LFTNNode; kwargs...)
```

## Norm and overlap

```@docs
LinearAlgebra.normalize!(psi::AbstractLFTN)
LinearAlgebra.norm(psi::AbstractLFTN)
ITensors.inner(y::AbstractLFTN, x::AbstractLFTN)
```

## Symmetries

All the tensors of a network have zero flux. The symmetry sector is fixed by an extra index of
dimension one, tagged `"QN"`, on one node, usually the central one.

```@docs
ITensors.hasqns(psi::AbstractLFTN)
qnnode(psi::AbstractLFTN{ITensors.QNBlocks})
move_qnnode!(psi::AbstractLFTN, node::LFTNNode)
```

## Sums of networks

Networks with the same graph and the same sites on each node can be added. With QNs, they
must also be in the same symmetry sector. The sum is exact before the truncation, and it is
not normalized. `+`, `-` and `*` are methods of the functions of Base, and `add!` of the
function of ITensorMPS, so their headers show these modules.

```@docs
Base.:+(psi1::AbstractLFTN, psi2::AbstractLFTN, psis::AbstractLFTN...; kwargs...)
Base.:-(psi::AbstractLFTN)
Base.:*(c::Number, psi::AbstractLFTN)
ITensorMPS.add!(psi::AbstractLFTN, phi::AbstractLFTN, phis::AbstractLFTN...; kwargs...)
```

## Drawing networks

`draw_network` draws a network, an operator or a graph as an SVG image, which Jupyter, Pluto
and VS Code show in place of the returned `NetworkDrawing`. Examples and figures are in
[Drawing a network](howto.md#Drawing-a-network).

```@docs
draw_network(psi::AbstractLFTN)
NetworkDrawing
```
