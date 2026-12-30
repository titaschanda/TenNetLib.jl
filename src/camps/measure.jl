#################################################################################
#
# Clifford-augmented MPS (CAMPS): expectation values of a state |Ψ> = C^† |φ>.
#
# <Ψ|O|Ψ> = <φ|C O C^†|φ>: the operator is rotated into Pauli strings by
# `_clifford_rotate_opstrings`, and measured either one string at a time as products of
# single-site operators (`measure(ComplexF64, φ, ::Vector{ITensor})`), or through the MPO
# of all of them, whichever is cheaper. One at a time costs about the sum of the spans of
# the strings, and the MPO about `N w` (`w` its largest bond dimension), both times χ^3.
# Measured with N = 32 and 100, χ = 64 and 128 (1 to 591 strings), one at a time is faster
# below a sum of the spans of about 0.4 to 0.7 `N w`; it is used below `0.4 N w`, which
# was at most 1.3 times slower than the faster route in these cases. The strings are
# measured in the order of their first site, so the center moves by N at most.
# The measurements are done on a shallow copy of φ, so the orthogonality center of φ is
# not moved.
#
#################################################################################

# The value `val` as `T`, with a warning for `T = Float64` if it is complex
function _clifford_measure_value(::Type{T},
                                 val::ComplexF64)::T where T <: Union{ComplexF64, Float64}
    T <: Complex && return val
    abs(imag(val)) > 100 * Float64_threshold() &&
        @warn "`measure(::Float64)`: Got complex number with |imaginary part| > " *
              "$(100 * Float64_threshold())."
    return real(val)
end

#################################################################################

# <φ|C O C^†|φ> / <φ|φ> for the operator `os`
function _clifford_expect(circuit::CliffordCircuit, phi::MPS, os::OpStrings)::ComplexF64
    sites = siteinds(phi)
    # With QNs, the terms that change them have no expectation value
    paulis = _clifford_rotate_opstrings(circuit, os, sites, "measure";
                                        conserving_only = any(hasqns, sites))
    isempty(paulis) && return 0.0im
    M = MPO(paulis, sites)
    span = sum(term -> maxsite(term) - minsite(term) + 1, paulis; init = 0)
    5 * span >= 2 * length(phi) * maxlinkdim(M) &&
        return complex(inner(phi', M, phi)) / inner(phi, phi)
    psi = copy(phi)
    val = 0.0im
    # Each string moves the center of `psi` to its first site: in this order, by N at most
    for term in sort(collect(paulis); by = minsite)
        if operators(term) == ["Id" => 1]
            val += term.coeff
        else
            optens = ITensor[op(name, sites[n]) for (name, n) in operators(term)]
            val += term.coeff * measure(ComplexF64, psi, optens)
        end
    end
    return val
end

#################################################################################

"""
    function measure(::Type{T} = ComplexF64, circuit::CliffordCircuit, phi::MPS,
                     opstr::String, pos::Int)

Returns the expectation value of the operator named `opstr` on the site `pos` in the state
``|\\Psi\\rangle = C^\\dagger |\\phi\\rangle``, as a `ComplexF64`, or as a `Float64` if
`T = Float64`. `phi` is the MPS part and `circuit` the Clifford circuit ``C`` (e.g., from
[`clifford_dmrg`](@ref) or
[`clifford_disentangle`](@ref clifford_disentangle(psi::MPS; kwargs...))).

The operator is rotated through the circuit into Pauli strings, since
``\\langle\\Psi|O|\\Psi\\rangle = \\langle\\phi|C O C^\\dagger|\\phi\\rangle``. `phi` need
not be normalized, and its orthogonality center is not moved.

Works with `"S=1/2"` and `"Qubit"` sites, without QNs or conserving Sz or its parity. With
QNs, the terms that would change them cannot have an expectation value and are left out:
with Sz conserved, `"Sx"` gives 0.

With `T = Float64`, the real part is returned, with a warning if the imaginary part is larger
than `100 * Float64_threshold()`.

#### Example:
    phi, circuit = clifford_disentangle(psi)
    sx3 = measure(circuit, phi, "Sx", 3)  # the same as measure(psi, "Sx", 3)
"""
measure(::Type{T}, circuit::CliffordCircuit, phi::MPS, opstr::String,
        pos::Int) where T <: Union{ComplexF64, Float64} =
    _clifford_measure_value(T, _clifford_expect(circuit, phi,
                                                add!(OpStrings(), 1.0, opstr => pos)))

measure(circuit::CliffordCircuit, phi::MPS, opstr::String, pos::Int) =
    measure(ComplexF64, circuit, phi, opstr, pos)

#################################################################################

"""
    function measure(::Type{T} = ComplexF64, circuit::CliffordCircuit, phi::MPS,
                     opstr::String; sites = 1 : length(phi))

Returns the expectation values of the operator named `opstr` on every site, or on the sites
`sites`, in the state ``|\\Psi\\rangle = C^\\dagger |\\phi\\rangle``, as a
`Vector{ComplexF64}`, or as a `Vector{Float64}` if `T = Float64`. See
[`measure(circuit, phi, opstr, pos)`](@ref measure(::Type{T}, circuit::CliffordCircuit, phi::MPS, opstr::String, pos::Int) where T <: Union{ComplexF64, Float64}).

#### Example:
    sz = measure(Float64, circuit, phi, "Sz")
    sz123 = measure(circuit, phi, "Sz"; sites = [1, 2, 3])
"""
function measure(::Type{T}, circuit::CliffordCircuit, phi::MPS, opstr::String;
                 kwargs...)::Vector{T} where T <: Union{ComplexF64, Float64}
    _check_known_options("measure", kwargs, (:sites,))
    sites = get(kwargs, :sites, 1 : length(phi))
    return T[measure(T, circuit, phi, opstr, pos) for pos in sites]
end

measure(circuit::CliffordCircuit, phi::MPS, opstr::String; kwargs...) =
    measure(ComplexF64, circuit, phi, opstr; kwargs...)

#################################################################################

"""
    function measure(::Type{T} = ComplexF64, circuit::CliffordCircuit, phi::MPS,
                     oppairs::Vector{Pair{String, Int}})

Returns the expectation value of a product of operators in the state
``|\\Psi\\rangle = C^\\dagger |\\phi\\rangle``, as a `ComplexF64`, or as a `Float64` if
`T = Float64`. `oppairs` contains pairs of operator names and sites, e.g.,
`["Sz" => i, "Sz" => j]`. Operators on the same site are multiplied in the given order. See
[`measure(circuit, phi, opstr, pos)`](@ref measure(::Type{T}, circuit::CliffordCircuit, phi::MPS, opstr::String, pos::Int) where T <: Union{ComplexF64, Float64}).

#### Example:
    czz = measure(circuit, phi, ["Sz" => 1, "Sz" => 7])
"""
function measure(::Type{T}, circuit::CliffordCircuit, phi::MPS,
                 oppairs::Vector{Pair{String, Int}})::T where T <: Union{ComplexF64, Float64}
    isempty(oppairs) && error("`measure()`: No operators are given !!")
    return _clifford_measure_value(T, _clifford_expect(circuit, phi,
                                                       add!(OpStrings(), 1.0, oppairs)))
end

measure(circuit::CliffordCircuit, phi::MPS, oppairs::Vector{Pair{String, Int}}) =
    measure(ComplexF64, circuit, phi, oppairs)

#################################################################################

"""
    function measure(::Type{T} = ComplexF64, circuit::CliffordCircuit, phi::MPS,
                     os::OpStrings)

Returns the expectation value of the sum of operator strings `os`, e.g., a Hamiltonian, in
the state ``|\\Psi\\rangle = C^\\dagger |\\phi\\rangle``, as a `ComplexF64`, or as a
`Float64` if `T = Float64`. See
[`measure(circuit, phi, opstr, pos)`](@ref measure(::Type{T}, circuit::CliffordCircuit, phi::MPS, opstr::String, pos::Int) where T <: Union{ComplexF64, Float64}).

#### Example:
    energy = measure(Float64, circuit, phi, os)
"""
measure(::Type{T}, circuit::CliffordCircuit, phi::MPS,
        os::OpStrings) where T <: Union{ComplexF64, Float64} =
    _clifford_measure_value(T, _clifford_expect(circuit, phi, os))

measure(circuit::CliffordCircuit, phi::MPS, os::OpStrings) =
    measure(ComplexF64, circuit, phi, os)

#################################################################################
