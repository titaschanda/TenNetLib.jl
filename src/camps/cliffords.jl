#################################################################################
#
# Clifford-augmented MPS (CAMPS): the two-site Clifford gates and `CliffordCircuit`.
#
# A two-site Clifford gate `u` and the gate `(a ⊗ b) u`, with single-site Cliffords `a` and
# `b`, give the same Schmidt values on every state. Only one gate per class of the left
# cosets of the single-site Clifford group in the two-site Clifford group (both taken
# modulo Paulis and phases) has to be tried: there are 20 classes.
#
# Gates are named by products of the standard gates below, written as in ITensors (`*`
# with a space on each side) and in operator order: "CX12 * H1" is CX12 · H1 (H1 acts
# first). Names are normalized to this form. The names of the 20 classes are the shortest
# products with the fewest complex gates (18 classes have a real representative); they were
# found by a search over the products of up to five standard gates, and the tests check that
# they are 20 distinct classes.
#
# Two-site matrices act on the combined index `(i1, i2)` with `i1` (the left site)
# running fastest, as `reshape` of an array `[i1, i2]` gives.
#
# With QNs, a gate must conserve them: the number of sites in their second state (spin
# down, or |1>), or its parity. Only 4 of the 20 classes have a gate that conserves Sz, and
# 12 one that conserves its parity; `_clifford_class_names_u1` and
# `_clifford_class_names_parity` name such a gate of each (real if possible). They were
# found by a search over the whole two-site Clifford group (11520 gates up to a phase); a
# gate and one of the same class give the same Schmidt values, so the search is the same
# as without QNs, over fewer classes.
#
#################################################################################

# The names of the 20 classes. The first one is the identity.
const _clifford_class_names = ("Id", "CX12", "CX21", "CZ", "SWAP",
                               "CX12 * CX21", "CX12 * CZ", "CX12 * H1", "CX12 * SWAP",
                               "CX21 * CZ", "CZ * SWAP", "CX12 * CX21 * CZ",
                               "CX12 * CX21 * H1", "CX12 * CZ * H1", "CX12 * CZ * SWAP",
                               "CX12 * H1 * CX12", "CX12 * H1 * iSWAP",
                               "CX12 * CX21 * CZ * H1", "CX12 * CX21 * H1 * CX12",
                               "CX12 * CX21 * H1 * iSWAP")

# The gates of the classes that have a gate conserving Sz, and its parity
const _clifford_class_names_u1 = ("Id", "CZ", "SWAP", "CZ * SWAP")
const _clifford_class_names_parity = ("Id", "CZ", "SWAP", "CX21 * H2 * CX21 * S2",
                                      "CZ * SWAP", "H2 * H1 * iSWAP * H2 * H1",
                                      "CX21 * H2 * CX21", "CX12 * H1 * CX12",
                                      "CX12 * H1 * CX12 * S2", "CX21 * H2 * CX21 * CZ",
                                      "CZ * CX21 * H2 * CX21", "CX12 * H1 * iSWAP * CX21")

# The matrix of a gate: real if all its entries are real
const _CliffordMatrix = Union{Matrix{Float64}, Matrix{ComplexF64}}

# Cache of the matrices of gate names
const _clifford_gate_cache = Dict{String, _CliffordMatrix}()
const _clifford_gate_lock = ReentrantLock()

#################################################################################

# The product `A ⊗ B` (A on the left site) on the combined index `(i1, i2)`
_kron_sites(A::AbstractMatrix, B::AbstractMatrix) = kron(B, A)

#################################################################################

# The matrix of a standard two-site gate: "Id", "H1", "H2", "S1", "S2", "CX12" (control on
# the left site), "CX21", "CZ", "SWAP" or "iSWAP". Returns `nothing` for any other name.
function _clifford_token_matrix(name::AbstractString)
    Id = Matrix{ComplexF64}(I, 2, 2)
    Hd = ComplexF64[1 1; 1 -1] / sqrt(2.0)
    Sp = ComplexF64[1 0; 0 im]
    name == "Id" && return Matrix{ComplexF64}(I, 4, 4)
    name == "H1" && return _kron_sites(Hd, Id)
    name == "H2" && return _kron_sites(Id, Hd)
    name == "S1" && return _kron_sites(Sp, Id)
    name == "S2" && return _kron_sites(Id, Sp)
    name == "CZ" && return diagm(ComplexF64[1, 1, 1, -1])
    name == "SWAP" && return ComplexF64[1 0 0 0; 0 0 1 0; 0 1 0 0; 0 0 0 1]
    name == "iSWAP" && return ComplexF64[1 0 0 0; 0 0 im 0; 0 im 0 0; 0 0 0 1]
    if name == "CX12" || name == "CX21"
        U = zeros(ComplexF64, 4, 4)
        for aa = 0 : 1
            for bb = 0 : 1
                name == "CX12" ? (U[1 + aa + 2 * mod(aa + bb, 2), 1 + aa + 2 * bb] = 1.0) :
                                 (U[1 + mod(aa + bb, 2) + 2 * bb, 1 + aa + 2 * bb] = 1.0)
            end
        end
        return U
    end
    return nothing
end

#################################################################################

# The name of a gate in the normal form "A * B * C"
_clifford_gate_name(name::AbstractString)::String = join(strip.(split(name, "*")), " * ")

#################################################################################

# The `4 × 4` matrix of the gate `name`, a product of standard gates separated by `*` (see
# `_clifford_token_matrix`), real if all its entries are real. Cached.
function _clifford_gate_matrix(name::AbstractString, fname::String)::_CliffordMatrix
    name = _clifford_gate_name(name)
    lock(_clifford_gate_lock) do
        haskey(_clifford_gate_cache, name) && return _clifford_gate_cache[name]
        U = Matrix{ComplexF64}(I, 4, 4)
        for token in split(name, " * ")
            T = _clifford_token_matrix(token)
            isnothing(T) &&
                error("`$fname()`: Unknown gate \"$token\" in \"$name\" (known: Id, H1, H2, " *
                      "S1, S2, CX12, CX21, CZ, SWAP, iSWAP) !!")
            U = U * T
        end
        # Round-off zeros made exact: with QNs, they would be blocks of the wrong flux
        tol = 10 * Float64_threshold()
        U = complex.(ifelse.(abs.(real.(U)) .< tol, 0.0, real.(U)),
                     ifelse.(abs.(imag.(U)) .< tol, 0.0, imag.(U)))
        Ur::_CliffordMatrix = maximum(abs.(imag.(U))) < tol ? real.(U) : U
        _clifford_gate_cache[name] = Ur
        return Ur
    end
end

#################################################################################

# The names of the gates tried by the disentangling for the QNs `mode` of the sites (see
# `_clifford_check_sites`)
_clifford_class_table(mode::Symbol)::Tuple =
    mode == :u1 ? _clifford_class_names_u1 :
    mode == :parity ? _clifford_class_names_parity : _clifford_class_names

#################################################################################

# The matrices of the gates of `_clifford_class_table(mode)`
_clifford_classes(mode::Symbol = :dense)::Vector{_CliffordMatrix} =
    _CliffordMatrix[_clifford_gate_matrix(nn, "_clifford_classes")
                    for nn in _clifford_class_table(mode)]

#################################################################################

# Whether the gate `U` conserves the QNs of `mode`: the number of its two sites in their
# second state, or its parity
function _clifford_conserves(U::_CliffordMatrix, mode::Symbol)::Bool
    mode == :dense && return true
    for ii = 0 : 3, jj = 0 : 3
        abs(U[ii+1, jj+1]) < 1e-12 && continue
        dn = count_ones(ii) - count_ones(jj)
        (mode == :u1 ? dn != 0 : isodd(dn)) && return false
    end
    return true
end

#################################################################################

# The gate `U` (a `4 × 4` matrix) as an ITensor on the sites `s1` and `s2`, with the primed
# indices as output
_clifford_itensor(U::_CliffordMatrix, s1::Index, s2::Index) =
    ITensor(reshape(U, 2, 2, 2, 2), prime(s1), prime(s2), dag(s1), dag(s2))

#################################################################################

# Checks that the site indices are "S=1/2" or "Qubit" sites, dense or conserving Sz or its
# parity, and returns their QNs: `:dense`, `:u1` ("Sz" of "S=1/2" or "Number" of "Qubit",
# with or without their parity) or `:parity` ("SzParity" or "Parity" only)
function _clifford_check_sites(sites::Vector{<:Index}, fname::String)::Symbol
    any(s -> dim(s) != 2 || !(hastags(s, "S=1/2") || hastags(s, "Qubit")), sites) &&
        error("`$fname()`: CAMPS works only with \"S=1/2\" or \"Qubit\" sites !!")
    qns = Bool[hasqns(s) for s in sites]
    any(qns) && !all(qns) && error("`$fname()`: Only some of the sites have QNs !!")
    modes = unique(_clifford_site_mode(s, fname) for s in sites)
    length(modes) > 1 && error("`$fname()`: All the sites must conserve the same QNs !!")
    return modes[1]
end

# The QNs of one site (see `_clifford_check_sites`)
function _clifford_site_mode(s::Index, fname::String)::Symbol
    hasqns(s) || return :dense
    names = Set{String}()
    for (q, _) in space(s), v in q
        ITensors.isactive(v) && push!(names, String(ITensors.name(v)))
    end
    issubset(names, ("Sz", "Number", "SzParity", "Parity")) ||
        error("`$fname()`: CAMPS conserves only Sz (\"Sz\" or \"Number\") or its parity " *
              "(\"SzParity\" or \"Parity\") !!")
    return ("Sz" in names || "Number" in names) ? :u1 : :parity
end

#################################################################################

# Checks that the gates of `circuit` conserve the QNs `mode` of the sites
function _clifford_check_circuit(circuit, mode::Symbol, fname::String)::Nothing
    mode == :dense && return nothing
    for name in unique(circuit.gates)
        _clifford_conserves(_clifford_gate_matrix(name, fname), mode) ||
            error("`$fname()`: The gate \"$name\" does not conserve the QNs of the sites !!")
    end
    return nothing
end

#################################################################################

# Rejects options that a CAMPS function does not know
function _camps_check_options(fname::String, kwargs, allowed::Tuple)::Nothing
    for key in keys(kwargs)
        !(key in allowed) && error("`$fname()`: Unknown option `$key` !!")
    end
    return nothing
end

#################################################################################

"""
    struct CliffordCircuit
        bonds::Vector{Int}
        gates::Vector{String}
    end

A circuit of two-site Clifford gates on a chain of qubits (experimental). It is the circuit
``C = u_K \\cdots u_2 u_1`` of a Clifford-augmented MPS
``|\\Psi\\rangle = C^\\dagger |\\phi\\rangle``. `clifford_disentangle` and `clifford_dmrg`
return one, and `clifford_rotate`, `measure`, `apply` and `inner` take one.

Gate `k` acts on the sites `bonds[k]` and `bonds[k] + 1`. The gates act in the order in
which they are stored, ``u_1`` first.

A gate is named by a product of standard gates in operator order, written as in ITensors:
`"CX12 * H1"` is `CX12 · H1`, so `H1` acts first. Names are normalized to this form
(`"CX12*H1"` is stored as `"CX12 * H1"`). The standard gates are:
 - `"Id"`: The identity.
 - `"H1"`, `"H2"`: The Hadamard gate on the left or the right site.
 - `"S1"`, `"S2"`: The phase gate on the left or the right site.
 - `"CX12"`, `"CX21"`: The CNOT gate with its control on the left or the right site.
 - `"CZ"`, `"SWAP"`, `"iSWAP"`: The controlled-Z, SWAP and iSWAP gates.

With sites that conserve Sz or its parity, every gate must conserve it too: the functions
that apply a circuit or rotate by it raise an error for a gate that does not.

The constructors and methods of a `CliffordCircuit`:
 - `CliffordCircuit()`: An empty circuit.
 - `CliffordCircuit(bonds, gates)`: The circuit with gate `gates[k]` on bond `bonds[k]`.
   The names are checked and normalized as in `push!`.
 - `push!(circuit, bond => name)`, `append!(circuit, other)`: Add gates at the end.
 - `length`, `isempty`, `circuit[k]` (gives `bond => name`), iteration, `copy`, `==`.
 - `ops(circuit, sites)`: The gates as ITensors, with indices `(s_j', s_{j+1}', s_j, s_{j+1})`.
 - `apply(circuit, psi; kwargs...)`: Applies the circuit to the MPS `psi` (as `apply` of
   ITensors with the gates of `ops`).

`clifford_disentangle` and `clifford_dmrg` try 20 gates: one of each class of gates that
differ only by single-site Cliffords applied after them. With QNs, they try fewer. The names
of these gates are shared, so a gate of the circuit costs an `Int` and a pointer.

#### Example:
    circuit = CliffordCircuit()
    push!(circuit, 3 => "CX12 * H1")

    phi = apply(circuit, psi; cutoff = 1e-12)
"""
struct CliffordCircuit
    bonds::Vector{Int}
    gates::Vector{String}
    CliffordCircuit() = new(Int[], String[])
end

#################################################################################

function CliffordCircuit(bonds::Vector{Int},
                         gates::Vector{<:AbstractString})::CliffordCircuit
    length(bonds) != length(gates) &&
        error("`CliffordCircuit()`: `bonds` and `gates` must have the same length !!")
    circuit = CliffordCircuit()
    for kk = 1 : length(bonds)
        _clifford_push!(circuit, bonds[kk], gates[kk], "CliffordCircuit")
    end
    return circuit
end

#################################################################################

Base.length(circuit::CliffordCircuit) = length(circuit.bonds)
Base.isempty(circuit::CliffordCircuit) = isempty(circuit.bonds)
Base.getindex(circuit::CliffordCircuit, kk::Int) = circuit.bonds[kk] => circuit.gates[kk]
Base.iterate(circuit::CliffordCircuit, kk::Int = 1) =
    kk > length(circuit) ? nothing : (circuit[kk], kk + 1)
Base.copy(circuit::CliffordCircuit) = append!(CliffordCircuit(), circuit)
Base.:(==)(c1::CliffordCircuit, c2::CliffordCircuit) =
    c1.bonds == c2.bonds && c1.gates == c2.gates

#################################################################################

Base.push!(circuit::CliffordCircuit, gate::Pair{Int, <:AbstractString}) =
    _clifford_push!(circuit, gate.first, gate.second, "push!")

#################################################################################

function _clifford_push!(circuit::CliffordCircuit, bond::Int, gname::AbstractString,
                         fname::String)::CliffordCircuit
    name = _clifford_gate_name(gname)
    bond < 1 && error("`$(fname)()`: The bond of a gate must be positive !!")
    _clifford_gate_matrix(name, fname)
    # Share the name of a class
    for table in (_clifford_class_names, _clifford_class_names_parity)
        kk = findfirst(==(name), table)
        isnothing(kk) || (name = table[kk]; break)
    end
    push!(circuit.bonds, bond)
    push!(circuit.gates, name)
    return circuit
end

#################################################################################

function Base.append!(circuit::CliffordCircuit, other::CliffordCircuit)::CliffordCircuit
    append!(circuit.bonds, other.bonds)
    append!(circuit.gates, other.gates)
    return circuit
end

#################################################################################

function Base.show(io::IO, circuit::CliffordCircuit)
    print(io, "CliffordCircuit with $(length(circuit)) gates")
    nn = min(length(circuit), 10)
    for kk = 1 : nn
        print(io, "\n  ", circuit.bonds[kk], " => ", repr(circuit.gates[kk]))
    end
    length(circuit) > nn && print(io, "\n  ⋮")
end

#################################################################################

function ITensors.ops(circuit::CliffordCircuit, sites::Vector{<:Index})::Vector{ITensor}
    _clifford_check_circuit(circuit, _clifford_check_sites(sites, "ops"), "ops")
    N = length(sites)
    gates = ITensor[]
    for (bond, name) in circuit
        bond >= N && error("`ops()`: A gate on bond $bond does not fit in $N sites !!")
        push!(gates, _clifford_itensor(_clifford_gate_matrix(name, "ops"), sites[bond],
                                       sites[bond+1]))
    end
    return gates
end

#################################################################################

ITensors.apply(circuit::CliffordCircuit, psi::MPS; kwargs...)::MPS =
    isempty(circuit) ? copy(psi) : apply(ops(circuit, siteinds(psi)), psi; kwargs...)

#################################################################################
