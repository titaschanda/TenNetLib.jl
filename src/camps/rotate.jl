#################################################################################
#
# Clifford-augmented MPS (CAMPS): rotation of operators by the Clifford gates.
#
# With the circuit C = u_K ⋯ u_1 (`CliffordCircuit`) of `clifford_disentangle`, an operator
# is rotated as O_C = C O C^†. The operator is given as `OpStrings`. Every term is written
# as a sum of Pauli strings (the operators of each site are expanded in I, X, Y, Z), and a
# Clifford gate maps a Pauli string to one Pauli string times ±1. The rotation is therefore
# exact and needs no SVD: each Pauli string is carried through the gates (u_1 first) with
# a table of the images of the 16 two-site Pauli strings under each distinct gate. Equal
# strings are summed at the end.
#
# Paulis are labelled 0 = I, 1 = X, 2 = Y, 3 = Z.
#
# Without QNs or with the parity of Sz, the strings are written with "X", "iY" and "Z", with
# "iY" = i Y, a real matrix, and the phase (-i)^k of k factors Y moved to the coefficient.
# A real operator has only strings with an even number of Y (a string with an odd number is
# an imaginary matrix), so its coefficients and its MPO stay real; with "Y", the MPO of
# every rotated operator would be complex.
#
# With QNs, the terms of the MPO must have a definite flux. With the parity of Sz, X, Y and
# Z have one. With Sz, X and Y do not, so the strings are written with "S+", "S-" and "Z"
# (X = S+ + S-, Y = -i S+ + i S-); the gates that conserve Sz conserve the number of X and
# Y of a string, so a term of the Hamiltonian gives at most 4 such strings. The terms of
# nonzero flux of a rotated conserved operator cancel when the strings are summed.
#
#################################################################################

const _pauli_names = ("X", "Y", "Z")

# The names of the operators of the rotated strings: real matrices (`iY = i Y`)
const _pauli_op_names = ("X", "iY", "Z")

#################################################################################

# The Pauli matrix of label `p` (0 = I, 1 = X, 2 = Y, 3 = Z)
function _pauli_matrix(p::Int)::Matrix{ComplexF64}
    p == 0 && return ComplexF64[1 0; 0 1]
    p == 1 && return ComplexF64[0 1; 1 0]
    p == 2 && return ComplexF64[0 -im; im 0]
    return ComplexF64[1 0; 0 -1]
end

#################################################################################

# The table of the gate `U` (a `4 × 4` matrix on `(i1, i2)`, `i1` running fastest): for
# the Pauli string `a ⊗ b` at position `1 + a + 4 b`, the labels `(a', b')` and the sign
# `c = ±1` of `U (a ⊗ b) U^† = c (a' ⊗ b')`.
function _clifford_pauli_table(U::Matrix, fname::String)::Vector{Tuple{Int, Int, Float64}}
    table = Vector{Tuple{Int, Int, Float64}}(undef, 16)
    for aa = 0 : 3, bb = 0 : 3
        M = U * _kron_sites(_pauli_matrix(aa), _pauli_matrix(bb)) * U'
        found = false
        for ap = 0 : 3, bp = 0 : 3
            c = tr(_kron_sites(_pauli_matrix(ap), _pauli_matrix(bp)) * M) / 4
            if abs(c) > 0.5
                (abs(imag(c)) > 1e-8 || abs(abs(c) - 1.0) > 1e-8) &&
                    error("`$fname()`: A gate is not a Clifford gate !!")
                table[1 + aa + 4 * bb] = (ap, bp, real(c))
                found = true
                break
            end
        end
        !found && error("`$fname()`: A gate is not a Clifford gate !!")
    end
    return table
end

#################################################################################

# Adds the term `coeff * ops` (operators of one site multiplied in the order in which they
# appear) to `strings`, as a sum of Pauli strings.
function _add_pauli_strings!(strings::Dict{Vector{UInt8}, ComplexF64}, coeff::Number,
                             ops::Vector{Pair{String, Int}}, sites::Vector{<:Index})::Nothing
    N = length(sites)
    mats = Dict{Int, Matrix{ComplexF64}}()
    for (name, n) in ops
        # The matrix without QNs, for operators without a definite flux (e.g. "Sx")
        s = removeqns(sites[n])
        O = Matrix{ComplexF64}(Array(op(name, s), prime(s), s))
        mats[n] = haskey(mats, n) ? mats[n] * O : O
    end
    # Components `tr(P O) / 2` on each site of the term
    expansion = [(Pair{Int, Int}[], ComplexF64(coeff))]
    for n in sort(collect(keys(mats)))
        newexp = Tuple{Vector{Pair{Int, Int}}, ComplexF64}[]
        for p = 0 : 3
            c = tr(_pauli_matrix(p) * mats[n]) / 2
            abs(c) <= Float64_threshold() && continue
            for (paulis, cc) in expansion
                push!(newexp, (vcat(paulis, [n => p]), cc * c))
            end
        end
        expansion = newexp
    end
    for (paulis, cc) in expansion
        key = zeros(UInt8, N)
        for (n, p) in paulis
            key[n] = UInt8(p)
        end
        strings[key] = get(strings, key, 0.0im) + cc
    end
    return nothing
end

#################################################################################

"""
    function clifford_rotate_opstrings(circuit::CliffordCircuit, os::OpStrings,
                                       sites::Vector{<:Index})::OpStrings

Returns the operator `os` rotated by the Clifford circuit `C = u_K ⋯ u_2 u_1`, `C O C^†`, as
`OpStrings` of Pauli strings (the operators `"X"`, `"iY"` and `"Z"`, where `"iY"` is
``iY``, a real matrix, so that a real operator stays real; with sites that conserve Sz,
`"S+"`, `"S-"` and `"Z"`, which have a definite flux). See
`clifford_rotate(circuit, os, sites)`, which returns the `MPO` of the same operator.

The operators on each site of every term of `os` are expanded in `I, X, Y, Z`, and each
Pauli string is carried through the gates: a
Clifford gate maps a Pauli string to one Pauli string times ±1, so the rotation is exact.
Equal strings are summed, and the terms with a coefficient not larger than
`Float64_threshold()` are removed. The number of Pauli strings does not change with the
gates; only their length does. A term on `n` sites becomes at most `4^n` Pauli strings
(e.g. `S+ S-` becomes `XX`, `YY`, `XY` and `YX`).

Works with `"S=1/2"` and `"Qubit"` sites, without QNs or conserving Sz or its parity. With
QNs, the gates of the circuit must conserve them.

#### Example:
    phi, circuit = clifford_disentangle(psi)
    osC = clifford_rotate_opstrings(circuit, os, sites)
    length(osC)                    # number of Pauli strings
    HC = CouplingModel(osC, sites)
"""
clifford_rotate_opstrings(circuit::CliffordCircuit, os::OpStrings,
                          sites::Vector{<:Index})::OpStrings =
    _clifford_rotate_opstrings(circuit, os, sites, "clifford_rotate_opstrings")

#################################################################################

# `clifford_rotate_opstrings`; `fname` is the name of the calling function, for the errors.
# With `conserving_only = true` and QNs, only the terms of zero flux are kept (the others
# have no expectation value in a state of definite QNs).
function _clifford_rotate_opstrings(circuit::CliffordCircuit, os::OpStrings,
                                    sites::Vector{<:Index}, fname::String;
                                    conserving_only::Bool = false)::OpStrings
    mode = _clifford_check_sites(sites, fname)
    N = length(sites)
    any(bond -> bond >= N, circuit.bonds) &&
        error("`$fname()`: A gate of the circuit does not fit in $N sites !!")
    _clifford_check_circuit(circuit, mode, fname)

    # Table of each distinct gate, and of each gate of the circuit (shared)
    tables = Dict{String, Vector{Tuple{Int, Int, Float64}}}()
    for name in unique(circuit.gates)
        tables[name] = _clifford_pauli_table(_clifford_gate_matrix(name, fname), fname)
    end
    gate_tables = [tables[name] for name in circuit.gates]

    # Pauli strings of the operator
    strings = Dict{Vector{UInt8}, ComplexF64}()
    for term in os
        _add_pauli_strings!(strings, term.coeff, operators(term), sites)
    end

    # Each string through the gates
    rotated = Dict{Vector{UInt8}, ComplexF64}()
    for (key, coeff) in strings
        str = copy(key)
        for kk = 1 : length(circuit)
            j = circuit.bonds[kk]
            aa, bb = str[j], str[j+1]
            (aa == 0 && bb == 0) && continue
            ap, bp, c = gate_tables[kk][1 + aa + 4 * bb]
            str[j], str[j+1] = ap, bp
            coeff *= c
        end
        rotated[str] = get(rotated, str, 0.0im) + coeff
    end

    osC = OpStrings()
    for (str, coeff) in rotated
        if mode == :u1
            _add_u1_strings!(osC, str, coeff, conserving_only)
            continue
        end
        # The parity of Sz: X and Y have an odd flux
        conserving_only && mode == :parity && isodd(count(p -> p == 1 || p == 2, str)) &&
            continue
        ops = Pair{String, Int}[_pauli_op_names[str[n]] => n for n = 1 : N if str[n] != 0]
        isempty(ops) && (ops = ["Id" => 1])
        # Y = -i (iY)
        push!(osC, OpString(coeff * (-im)^count(==(2), str), ops))
    end
    return removeIdsZeros(mergeterms(osC))
end

#################################################################################

# Adds the Pauli string `str` times `coeff` to `os` with the operators "S+", "S-" and "Z",
# which have a definite flux of Sz: X = S+ + S-, Y = -i S+ + i S-. With `conserving_only`,
# only the terms of zero flux are added.
function _add_u1_strings!(os::OpStrings, str::Vector{UInt8}, coeff::ComplexF64,
                          conserving_only::Bool)::Nothing
    xy = findall(p -> p == 1 || p == 2, str)
    for bits = 0 : 2^length(xy) - 1
        c = coeff
        flux = 0
        ops = Pair{String, Int}[]
        kk = 0
        for n = 1 : length(str)
            str[n] == 0 && continue
            if str[n] == 3
                push!(ops, "Z" => n)
                continue
            end
            kk += 1
            raise = iseven(bits >> (kk - 1))
            push!(ops, (raise ? "S+" : "S-") => n)
            flux += raise ? 1 : -1
            str[n] == 2 && (c *= raise ? -im : im)
        end
        conserving_only && flux != 0 && continue
        isempty(ops) && (ops = ["Id" => 1])
        push!(os, OpString(c, ops))
    end
    return nothing
end

#################################################################################

"""
    function clifford_rotate(circuit::CliffordCircuit, os::OpStrings,
                             sites::Vector{Index{T}}; kwargs...)::MPO where T

Returns the `MPO` of the operator `os` rotated by the Clifford circuit
`C = u_K ⋯ u_2 u_1` of `clifford_disentangle`: `C O C^†`. If `phi` is the MPS part
returned by `clifford_disentangle(psi)`, the expectation value of `os` in `psi` is that of
the returned MPO in `phi`.

The operators on each site of every term of `os` are expanded in the Pauli operators
`I, X, Y, Z`. A Clifford gate maps a Pauli string
to one Pauli string times ±1, so the rotation itself is exact: the number of Pauli strings
does not change, only their length grows as the gates spread them. The MPO is then built
from the rotated Pauli strings as `MPO(::OpStrings, sites)` does, with one SVD of the
coefficient matrix per bond. `clifford_rotate_opstrings(circuit, os, sites)` returns the
rotated Pauli strings themselves.

Works with `"S=1/2"` and `"Qubit"` sites, without QNs or conserving Sz or its parity. With
QNs, the gates of the circuit must conserve them, and all the terms of the operator must
change them by the same amount, as for any `MPO` with QNs.

#### Arguments:
 - `circuit::CliffordCircuit`: The Clifford gates, in the order in which they were
   applied to the state.
 - `os::OpStrings`: The operator to rotate. It is not changed.
 - `sites::Vector{Index{T}}`: The site indices.

#### Named arguments and their default values:
 - `cutoff::Float64 = Float64_threshold()`: Cutoff for the SVD of the coefficient matrix of
   each bond of the MPO, as in `MPO(::OpStrings, sites)`.
 - `maxdim::Int = typemax(Int)`: Maximum number of singular values kept on each bond of the
   MPO, as in `MPO(::OpStrings, sites)`. The bond also carries the identity and the
   completed terms, so its dimension can be up to `maxdim + 2`.

#### Return values:
 - `::MPO`: The rotated operator.

#### Example:
    phi, circuit = clifford_disentangle(psi; cutoff = 1e-12)
    HC = clifford_rotate(circuit, os, sites)
    energy, phi = dmrg2(phi, HC, params)
"""
function clifford_rotate(circuit::CliffordCircuit, os::OpStrings,
                         sites::Vector{Index{T}}; kwargs...)::MPO where T
    _camps_check_options("clifford_rotate", kwargs, (:cutoff, :maxdim))
    cutoff::Float64 = get(kwargs, :cutoff, Float64_threshold())
    maxdim::Int = get(kwargs, :maxdim, typemax(Int))
    return MPO(_clifford_rotate_opstrings(circuit, os, sites, "clifford_rotate"), sites;
               cutoff = cutoff,
               maxdim = maxdim)
end

clifford_rotate(circuit::CliffordCircuit, os::OpStrings, sites::Vector{Index};
                kwargs...)::MPO =
    clifford_rotate(circuit, os, _concrete_inds("clifford_rotate", sites); kwargs...)

#################################################################################
