
#################################################################################

"""
    const Vector2{T} = Vector{Vector{T}}

A vector of vectors.
"""
const Vector2{T} = Vector{Vector{T}}

#################################################################################

"""
    const IDType = ITensors.IDType

The type of the random ids made by [`gen_rand_id`](@ref TenNetLib.gen_rand_id), usually
`UInt64`.
"""
const IDType = ITensors.IDType

#################################################################################

"""
    const IDTensors = Dict{IDType, ITensor}

A dictionary from random ids to `ITensor`s, such as the terms of a `CouplingModel` on one
site.
"""
const IDTensors = Dict{IDType, ITensor}

#################################################################################

# The element type (e.g., `Float64` or `ComplexF64`) of the tensors of `idt`; `Bool` if it is
# empty
function _scalartype(idt::IDTensors)
    if length(idt) == 0
        return Bool
    else
        return scalartype(collect(values(idt)))
    end
end

#################################################################################
