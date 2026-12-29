# LFTNO and BTTNO

Operators with the structure of a loop-free tensor network: an `LFTNO` on any graph, and a
`BTTNO` on the binary tree of a `BTTN`. They are built from an `OpStrings`; see
[Operators and their application](advanced.md#Operators-and-their-application). Several functions add methods to
functions of ITensors or ITensorMPS (such as `inner` and `siteinds`); their headers show the
module in which the function is defined.

**On this page:** [`AbstractLFTNO`](@ref AbstractLFTNO), [`LFTNO`](@ref LFTNO), [`BTTNO`](@ref BTTNO), [`inner`](@ref inner(y::AbstractLFTN, H::AbstractLFTNO, x::AbstractLFTN)), [`siteinds`](@ref ITensorMPS.siteinds(H::AbstractLFTNO)), [`linkind`](@ref ITensorMPS.linkind(H::AbstractLFTNO, node1::LFTNNode, node2::LFTNNode)), [`numlayers`](@ref numlayers(H::BTTNO)).

## Types

```@docs
AbstractLFTNO
LFTNO
BTTNO
```

## Expectation value

```@docs
inner(y::AbstractLFTN, H::AbstractLFTNO, x::AbstractLFTN)
```

## Functions

```@docs
ITensorMPS.siteinds(H::AbstractLFTNO)
ITensorMPS.linkind(H::AbstractLFTNO, node1::LFTNNode, node2::LFTNNode)
numlayers(H::BTTNO)
Base.copy(H::LFTNO)
Base.copy(H::BTTNO)
```
