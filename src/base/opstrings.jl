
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

Returns a shallow copy of the `OpString`.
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

Returns the coefficient of the `OpString`. A complex coefficient whose imaginary part is
below `Float64_threshold()` in absolute value is returned as a real number.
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

Returns the smallest site on which the `OpString` acts.
"""
minsite(opstr::OpString) = minimum(x -> x.second, operators(opstr))

#################################################################################

"""
    function maxsite(opstr::OpString)

Returns the largest site on which the `OpString` acts.
"""
maxsite(opstr::OpString) = maximum(x -> x.second, operators(opstr))

#################################################################################

"""
    function Base.length(opstr::OpString)

Returns the number of operators of the `OpString`.
"""
Base.length(opstr::OpString) = Base.length(opstr.ops)

#################################################################################

"""
    function Base.isless(opstr1::OpString{T1},
                         opstr2::OpString{T2}) where {T1 <: Number, T2 <: Number}

Returns whether `opstr1` comes before `opstr2`: `OpString`s are ordered by the site of their
first operator, then by their number of operators. Used by `mergeterms`.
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

Returns the `OpString` without its `"Id"` operators. A constant term, made only of `"Id"`
operators, keeps the first of them.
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

Returns the `OpString` with the Jordan-Wigner strings of its fermionic operators added, as by
[`bosonize`](@ref bosonize(::Vector{Pair{String, Int}}, ::Vector{Index{T}}) where T) of
operator pairs. The sign of the reordering multiplies the coefficient.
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

A sum of operator strings, such as a Hamiltonian. It is a vector of terms, each an
`OpString`: a coefficient times a product of operators on sites. It is converted to the
operator that an algorithm needs by
[`MPO(os, sites)`](@ref ITensorMPS.MPO(::OpStrings{Float64}, ::Vector{Index{Int}})),
[`CouplingModel`](@ref), [`LFTNO`](@ref), [`BTTNO`](@ref) or [`UnitCellMPO`](@ref). The
functions of CAMPS take it as it is.
 - `OpStrings()` returns an empty `OpStrings{ComplexF64}`, and `OpStrings{Float64}()` an
   empty one with real coefficients. Either way, if every coefficient and every operator is
   real, the tensors built from it are real.
 - `os += coeff, "Op1" => i, "Op2" => j, ...` adds a term: the coefficient, then the
   operators as pairs of an operator name and a site. Without `coeff`, the coefficient is
   `1`. The sites can be in any order. For fermionic operators, the order sets the sign.
 - `os += ...` copies `os`.
   [`add!`](@ref ITensorMPS.add!(os::OpStrings{T}, coeff::Number, ops::Vector{Pair{String, Int}}) where T <: Number)
   adds the term in place, which is faster for many terms.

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

Adds the term `coeff` times the operators `ops` to `os`, in place, and returns `os`. The
operators are pairs of an operator name and a site. Without `coeff`, the coefficient is `1`.
A `term` tuple is written as after `os +=`: `(coeff, "Op1" => i, "Op2" => j, ...)`.

`os += term` copies `os` every time, so for many terms `add!` is much faster.

#### Example:
    os = OpStrings()
    for j = 1 : N - 1
        add!(os, 1.0, "Sz" => j, "Sz" => j + 1)
        add!(os, 0.5, "S+" => j, "S-" => j + 1)
        add!(os, 0.5, "S-" => j, "S+" => j + 1)
    end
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

Returns the `OpStrings` without its `"Id"` operators and without the terms whose coefficient
is at most `Float64_threshold()` in absolute value. The `"Id"` operators are removed as by
[`removeIds`](@ref), which keeps one in a constant term.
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
every term, as by
[`bosonize`](@ref bosonize(::Vector{Pair{String, Int}}, ::Vector{Index{T}}) where T) of
operator pairs. The sign of each reordering multiplies the coefficient of its term.
"""
function bosonize(os::OpStrings{T1},
                  sites::Vector{Index{T2}}
                  )::OpStrings{T1} where {T1 <: Number, T2}
    return bosonize.(os, Ref(sites))
end

#################################################################################

"""
    function mergeterms(os::OpStrings{T}) where T <: Number

Returns the `OpStrings` with the terms that have the same operators merged into one term,
whose coefficient is the sum of theirs. Two terms have the same operators if they have the
same names on the same sites, in the same order. The terms are sorted by the site of their
first operator, then by their number of operators.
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
