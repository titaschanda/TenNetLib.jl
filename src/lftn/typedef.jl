#################################################################################

"""
    const LFTNNode = Tuple{Int, Int}

Node of a loop-free tensor network, a tuple of two `Int`s `(ll, nn)`. In a `BTTN`, `ll` is
the layer and `nn` the position in the layer. Physical site `n` is treated as the node
`(0, n)` in links. `LFTNNode()` returns `(typemin(Int), typemin(Int))`, which means "no node".
"""
const LFTNNode = Tuple{Int, Int}
LFTNNode() = (typemin(Int), typemin(Int))

#################################################################################

"""
    struct LFTNLink
        first::LFTNNode
        second::LFTNNode
    end

Link / bond between two nodes `first` and `second`. The order of the nodes does not matter.
"""
struct LFTNLink
    first::LFTNNode
    second::LFTNNode
end

Base.hash(obj::LFTNLink, h::UInt) = hash(minmax(obj.first, obj.second), h)
Base.:(==)(obj1::LFTNLink, obj2::LFTNLink) =
    (obj1.first == obj2.first && obj1.second == obj2.second) ||
    (obj1.first == obj2.second && obj1.second == obj2.first)

#################################################################################

"""
    abstract type AbstractLFTN{T}

Supertype of the loop-free tensor networks `LFTN` (any loop-free graph) and `BTTN` (binary
tree). `T` is the storage type of the site `Index`s: `Int` for dense and `QNBlocks` for
QN-conserving ones.

Every subtype has the fields of `LFTN`: `sites`, `graph`, `tensors`, `orthocenter` and
`nodesites`. The functions written for `AbstractLFTN` use only these fields.
"""
abstract type AbstractLFTN{T} end

#################################################################################
