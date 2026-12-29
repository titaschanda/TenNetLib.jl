#################################################################################

"""
    const LFTNNode = Tuple{Int, Int}

Node of a loop-free network: a tuple of two `Int`s `(ll, nn)`. In a `BTTN`, `ll` is the
layer and `nn` the position in the layer. In links, the label `(0, n)` stands for the site
`n`, so it is never a node. `LFTNNode()` returns `(typemin(Int), typemin(Int))`, which means
"no node".
"""
const LFTNNode = Tuple{Int, Int}
LFTNNode() = (typemin(Int), typemin(Int))

#################################################################################

"""
    struct LFTNLink
        first::LFTNNode
        second::LFTNNode
    end

A link (bond) between the nodes `first` and `second`. Their order does not matter for
comparison and as a `Dict` key. `bond_spectrum` with `by_charge = true` labels the sectors by
the side of `first`.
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

Supertype of the loop-free networks: `LFTN` on any loop-free graph and `BTTN` on a binary
tree. `T` is the storage type of the site indices: `Int` for dense and `QNBlocks` for
QN-conserving ones.

Every subtype has the fields of `LFTN`: `sites`, `graph`, `tensors`, `orthocenter` and
`nodesites`. The functions written for `AbstractLFTN` use only these fields.
"""
abstract type AbstractLFTN{T} end

#################################################################################
