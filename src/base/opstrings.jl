
#################################################################################

"""
    struct OpString{T <: Number}
        coeff::T
        ops::Vector{Pair{String, Int}}
    end

One term of an `OpStrings`: a coefficient times a product of operators, each given as
`"Op" => site`.
 - `coeff::T`: The coefficient.
 - `ops::Vector{Pair{String, Int}}`: The operators, as pairs of an operator name and a site.
"""
struct OpString{T <: Number}
    coeff::T
    ops::Vector{Pair{String, Int}}
end

#################################################################################

"""
    function Base.copy(opstr::OpString)

Shallow copy of `OpString`.
"""
Base.copy(opstr::OpString) = OpString(Base.copy(opstr.coeff), Base.copy(opstr.ops))

#################################################################################

"""
    function Base.show(io::IO, opstr::OpString)

Prints an `OpString` as it is written in `os += ...`, e.g., `(0.5, "S+" => 1, "S-" => 2)`.
"""
function Base.show(io::IO, opstr::OpString)
    print(io, "(", coefficient(opstr))
    for op in operators(opstr)
        print(io, ", ", repr(op.first), " => ", op.second)
    end
    print(io, ")")
end

#################################################################################

"""
    function coefficient(opstr::OpString)

Returns the coefficient of the `OpString`.
"""
coefficient(opstr::OpString)::Number =
    abs(imag(opstr.coeff)) < Float64_threshold() ? real(opstr.coeff) : opstr.coeff

#################################################################################

"""
    function operators(opstr::OpString)

Returns the operators of the `OpString`, as a `Vector` of `"Op" => site` pairs.
"""
operators(opstr::OpString) = opstr.ops

#################################################################################

"""
    function minsite(opstr::OpString)

Returns the lowest site position in the operator string of the `OpString`.
"""
minsite(opstr::OpString) = minimum(x -> x.second, operators(opstr))

#################################################################################

"""
    function maxsite(opstr::OpString)

Returns the highest site position in the operator string of the `OpString`.
"""
maxsite(opstr::OpString) = maximum(x -> x.second, operators(opstr))

#################################################################################

"""
    function Base.length(opstr::OpString)

Returns the length of the operator string in the `OpString`.
"""
Base.length(opstr::OpString) = Base.length(opstr.ops)

#################################################################################

"""
    function Base.isless(opstr1::OpString{T1},
                         opstr2::OpString{T2}) where {T1 <: Number, T2 <: Number}

Orders `OpString`s by the site of their first operator, then by their number of operators;
used by `mergeterms`.
"""
function Base.isless(opstr1::OpString{T1},
                     opstr2::OpString{T2}) where {T1 <: Number, T2 <: Number}
    ops1 = operators(opstr1)
    ops2 = operators(opstr2)

    if ops1[begin].second != ops2[begin].second
        return ops1[begin].second < ops2[begin].second
    else
        return length(ops1) < length(ops2)
    end
end

#################################################################################

"""
    function removeIds(opstr::OpString{T}) where {T <: Number}

Returns an `OpString` with all "Id" operators removed from the original. If the original
has only "Id" operators (i.e., a constant term), the first one is kept.
"""
function removeIds(opstr::OpString{T})::OpString{T} where {T <: Number}
    coeff = opstr.coeff
    ops = opstr.ops

    hasId = any(x -> x.first == "Id", ops)
    if hasId
        newops = filter(x -> x.first != "Id", ops)
        length(newops) == 0 && (newops = ops[begin:begin])
        return OpString(coeff, newops)
    else
        return opstr
    end
end

#################################################################################

"""
    function bosonize(opstr::OpString{T1},
                      sites::Vector{Index{T2}}) where {T1 <: Number, T2}

Returns the `OpString` with the Jordan-Wigner strings of its fermionic operators added; see
[`bosonize` of operator pairs](@ref bosonize(oppair::Vector{Pair{String, Int}}, sites::Vector{Index{T}}) where T).
"""
function bosonize(opstr::OpString{T1},
                  sites::Vector{Index{T2}}
                  )::OpString{T1} where {T1 <: Number, T2}
    coeff = opstr.coeff
    numperm, ops = bosonize(opstr.ops, sites)
    return OpString(numperm * coeff, ops)
end


#################################################################################

"""
    const OpStrings{T} = Vector{OpString{T}}

A vector of `OpString` terms, i.e., a sum of operator strings. `OpStrings()` returns an
empty `OpStrings{ComplexF64}`.

#### Syntax:
    os = OpStrings()
    os += 1, "Sz" => i, "Sz" => j, "Sz" => k, ...
    os += "Sz" => i, "Sz" => j, "Sz" => k, ...

#### Example:
    os = OpStrings()
    for j = 1 : N - 1
        os += 1.0, "Sz" => j, "Sz" => j + 1
        os += 0.5, "S+" => j, "S-" => j + 1
        os += 0.5, "S-" => j, "S+" => j + 1
    end
"""
const OpStrings{T} = Vector{OpString{T}}

#################################################################################

# An empty `OpStrings` (see the docstring of `OpStrings`)
OpStrings() = Vector{OpString{ComplexF64}}()

#################################################################################

"""
    function ITensorMPS.add!(os::OpStrings, coeff::Number, ops::Pair{String, Int}...)
    function ITensorMPS.add!(os::OpStrings, ops::Pair{String, Int}...)
    function ITensorMPS.add!(os::OpStrings, coeff::Number,
                             ops::Vector{Pair{String, Int}})
    function ITensorMPS.add!(os::OpStrings, ops::Vector{Pair{String, Int}})
    function ITensorMPS.add!(os::OpStrings, term::Tuple)

Adds a term to `os::OpStrings` in-place. If `coeff` is not given, it is set to `1`.

**Note**: `os += term` creates a new `OpStrings` by copying `os` every time. For a large number
of terms, `add!` is much faster.

#### Example:
    os = OpStrings()
    add!(os, 0.5, "S+" => 1, "S-" => 2)
    add!(os, "Sz" => 1, "Sz" => 2)            # coefficient 1
    add!(os, 0.5, ["S-" => 1, "S+" => 2])     # operators as a vector
"""
function ITensorMPS.add!(os::OpStrings{T},
                         coeff::Number,
                         ops::Vector{Pair{String, Int}}) where T <: Number
    if isempty(ops)
        error("`add!()`: A term must have at least one operator !!")
    end
    return push!(os, OpString(T(coeff), copy(ops)))
end

ITensorMPS.add!(os::OpStrings, ops::Vector{Pair{String, Int}}) = add!(os, 1.0, ops)

ITensorMPS.add!(os::OpStrings,
                coeff::Number,
                op1::Pair{String, Int},
                ops::Pair{String, Int}...) = add!(os, coeff, [op1, ops...])

ITensorMPS.add!(os::OpStrings,
                op1::Pair{String, Int},
                ops::Pair{String, Int}...) = add!(os, 1.0, [op1, ops...])

ITensorMPS.add!(os::OpStrings, term::Tuple) = add!(os, term...)

#################################################################################

Base.:+(os::OpStrings,
        term::Tuple{Number, Vararg{Pair{String, Int}}}) = add!(copy(os), term)

Base.:+(os::OpStrings,
        term::Tuple{Vararg{Pair{String, Int}}}) = add!(copy(os), term)

Base.:+(os::OpStrings, term::Pair{String, Int}) = add!(copy(os), term)

Base.:+(os::OpStrings, ops::Vector{Pair{String, Int}}) = add!(copy(os), ops)

#################################################################################

"""
    function removeIdsZeros(os::OpStrings{T}) where {T <: Number}

Returns an `OpStrings` with all "Id" operators removed from the original (except for
constant terms, see [`removeIds`](@ref)), as well as any `OpString` term whose `coeff` has an
absolute value not larger than `Float64_threshold()`.
"""
function removeIdsZeros(os::OpStrings{T})::OpStrings{T} where T <: Number
    osnew = removeIds.(os)
    return filter(x -> abs(coefficient(x)) > Float64_threshold(), osnew)
end

#################################################################################

"""
    function bosonize(os::OpStrings{T1},
                      sites::Vector{Index{T2}}) where {T1 <: Number, T2}

Returns the `OpStrings` with the Jordan-Wigner strings of the fermionic operators added to
every term; see
[`bosonize` of operator pairs](@ref bosonize(oppair::Vector{Pair{String, Int}}, sites::Vector{Index{T}}) where T).
"""
function bosonize(os::OpStrings{T1},
                  sites::Vector{Index{T2}}
                  )::OpStrings{T1} where {T1 <: Number, T2}
    return bosonize.(os, Ref(sites))
end

#################################################################################

"""
    function mergeterms(os::OpStrings{T}) where T <: Number

Returns an `OpStrings` where `OpString` elements with exactly the same operator
strings have been merged by adding the coefficients. The terms are then sorted (see
`Base.isless(::OpString, ::OpString)`): by the site of their first operator, then by their
number of operators.
"""
function mergeterms(os::OpStrings{T})::OpStrings{T} where T <: Number
    merged_dict = Dict{Vector{Pair{String, Int}}, T}()
    for term in os
        if haskey(merged_dict, operators(term))
            merged_dict[operators(term)] += term.coeff
        else
            merged_dict[operators(term)] = term.coeff
        end
    end

    osnew = OpString{T}[OpString(coeff, ops) for (ops, coeff) in merged_dict]
    sort!(osnew, lt = isless)
    return osnew
end

#################################################################################
