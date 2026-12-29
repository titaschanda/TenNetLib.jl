#################################################################################
#
# Clifford-augmented MPS (CAMPS): operators applied to a state |Ψ> = C^† |φ>, and overlaps
# of states in different frames.
#
# O |Ψ> = C^† (C O C^†) |φ>: the circuit stays, and the MPS part becomes (C O C^†) |φ>. The
# operator is rotated into Pauli strings by `_clifford_rotate_opstrings`. One Pauli string
# is a product of single-site Paulis, which are unitary: it is applied site by site, exactly
# and without changing the bond dimensions or the orthogonality center. A sum of strings is
# applied as its MPO. A gate (an ITensor) is first expanded in Pauli strings.
#
#################################################################################

# Applies the single string `term` (`"X"`, `"iY"`, `"Z"`, or `"Id"`) to a copy of `phi`
function _clifford_apply_string(term, phi::MPS)::MPS
    psi = copy(phi)
    sites = siteinds(psi)
    llim, rlim = ITensorMPS.leftlim(psi), ITensorMPS.rightlim(psi)
    for (name, n) in operators(term)
        name == "Id" && continue
        psi[n] = noprime(op(name, sites[n]) * psi[n])
    end
    # Unitary on the site indices: the orthogonality is kept
    ITensorMPS.setleftlim!(psi, llim)
    ITensorMPS.setrightlim!(psi, rlim)
    coeff = abs(imag(term.coeff)) <= Float64_threshold() ? real(term.coeff) : term.coeff
    nc = isortho(psi) ? orthocenter(psi) : 1
    psi[nc] = coeff * psi[nc]
    return psi
end

#################################################################################

# The gate `gate` (an ITensor with the pairs of indices `(s', s)` of some sites of `sites`)
# as `OpStrings` of Pauli strings: the coefficient of `P` is `Tr(P gate) / 2^n`. Computed
# without QNs (a Pauli need not have a definite flux).
function _clifford_gate_opstrings(gate::ITensor, sites::Vector{<:Index},
                                  fname::String)::OpStrings
    gate = removeqns(gate)
    sites = removeqns.(sites)
    ns = Int[]
    for s in inds(gate; plev = 0)
        n = findfirst(==(s), sites)
        (isnothing(n) || !hasind(gate, prime(s))) &&
            error("`$fname()`: The gate must have the indices `(s', s)` of sites of the " *
                  "MPS !!")
        push!(ns, n)
    end
    (isempty(ns) || length(inds(gate)) != 2 * length(ns)) &&
        error("`$fname()`: The gate must have the indices `(s', s)` of sites of the MPS !!")
    sort!(ns)
    nn = length(ns)
    gateT = swapprime(gate, 0, 1)
    os = OpStrings()
    for code = 0 : 4^nn - 1
        labels = digits(code; base = 4, pad = nn)
        P = ITensor(1.0)
        for kk = 1 : nn
            P *= op(labels[kk] == 0 ? "Id" : _pauli_names[labels[kk]], sites[ns[kk]])
        end
        coeff = scalar(P * gateT) / 2^nn
        abs(coeff) <= Float64_threshold() && continue
        ops = Pair{String, Int}[_pauli_names[labels[kk]] => ns[kk] for kk = 1 : nn
                                if labels[kk] != 0]
        isempty(ops) && (ops = ["Id" => ns[1]])
        add!(os, coeff, ops)
    end
    return os
end

#################################################################################

"""
    function apply(os::OpStrings, circuit::CliffordCircuit, phi::MPS; kwargs...)::MPS
    function apply(gate::ITensor, circuit::CliffordCircuit, phi::MPS; kwargs...)::MPS
    function apply(gates::Vector{ITensor}, circuit::CliffordCircuit, phi::MPS;
                   kwargs...)::MPS

Applies an operator ``O`` to the state ``|\\Psi\\rangle = C^\\dagger |\\phi\\rangle``, and
returns the new MPS part ``(C O C^\\dagger) |\\phi\\rangle``. `phi` is the MPS part and
`circuit` the Clifford circuit ``C`` (e.g., from `clifford_dmrg` or `clifford_disentangle`).
The circuit stays the same, since
``O |\\Psi\\rangle = C^\\dagger (C O C^\\dagger) |\\phi\\rangle``. `phi` is not changed, and
the result is not normalized.

The operator is given as one of:
 - `OpStrings`.
 - A gate: an ITensor with the indices `(s', s)` of one or more sites, e.g.,
   `op("Sx", sites[3])`. A gate on ``n`` sites is expanded in the ``4^n`` Pauli strings.
 - A list of gates, applied one after the other, the first one first.

The operator is rotated through the circuit into Pauli strings (see
`clifford_rotate_opstrings`). If the result is one Pauli string (e.g., for `"Sx"` or `"Sz"`
on one site), it is applied site by site: exactly, without changing the bond dimensions or
the orthogonality center. Otherwise its MPO is applied (`apply(::MPO, ::MPS)` of
ITensorMPS), with `cutoff` and `maxdim`.

Works with `"S=1/2"` and `"Qubit"` sites, without QNs or conserving Sz or its parity. With
QNs, the operator must change them by a definite amount: with Sz conserved, `"S+"` and
`"Sz"` work, but `"Sx"` does not.

#### Named arguments and their default values:
 - `cutoff::Float64 = Float64_threshold()`: Cutoff of the MPO-MPS product.
 - `maxdim::Int = typemax(Int)`: Maximum bond dimension of the MPO-MPS product.

#### Example:
    energy, phi, circuit = clifford_dmrg(psi0, os, params)

    # the MPS part of S^x_j |Ψ_0>, with the same circuit
    osx = OpStrings()
    osx += 1.0, "Sx" => j
    phix = apply(osx, circuit, phi)

    # the same, with a gate
    gate = op("Sx", sites[j])
    phig = apply(gate, circuit, phi)

    # its time evolution, in the same frame
    engine = CliffordTDVPEngine(phix, circuit, os)
"""
function ITensors.apply(os::OpStrings, circuit::CliffordCircuit, phi::MPS; kwargs...)::MPS
    _camps_check_options("apply", kwargs, (:cutoff, :maxdim))
    cutoff::Float64 = get(kwargs, :cutoff, Float64_threshold())
    maxdim::Int = get(kwargs, :maxdim, typemax(Int))
    sites = siteinds(phi)
    paulis = _clifford_rotate_opstrings(circuit, os, sites, "apply")
    isempty(paulis) && error("`apply()`: The operator is zero !!")
    # One string of Paulis (not of "S+" and "S-", as with Sz conserved): exact
    length(paulis) == 1 &&
        all(o -> o.first in ("X", "iY", "Z", "Id"), operators(first(paulis))) &&
        return _clifford_apply_string(first(paulis), phi)
    return apply(MPO(paulis, sites), phi; cutoff = cutoff, maxdim = maxdim)
end

function ITensors.apply(gate::ITensor, circuit::CliffordCircuit, phi::MPS; kwargs...)::MPS
    _check_qns("apply", hasqns(gate), hasqns(phi), "the gate and the MPS")
    return apply(_clifford_gate_opstrings(gate, siteinds(phi), "apply"), circuit, phi;
                 kwargs...)
end

function ITensors.apply(gates::Vector{ITensor}, circuit::CliffordCircuit, phi::MPS;
                        kwargs...)::MPS
    psi = copy(phi)
    for gate in gates
        psi = apply(gate, circuit, psi; kwargs...)
    end
    return psi
end

#################################################################################

# Whether the circuit `c1` is the start of the circuit `c2`
_clifford_isprefix(c1::CliffordCircuit, c2::CliffordCircuit)::Bool =
    length(c1) <= length(c2) && c1.bonds == c2.bonds[1 : length(c1)] &&
    c1.gates == c2.gates[1 : length(c1)]

#################################################################################

"""
    function inner(phi_a::MPS, circuit_a::CliffordCircuit, phi_b::MPS,
                   circuit_b::CliffordCircuit; kwargs...)

Returns the overlap ``\\langle\\Psi_a|\\Psi_b\\rangle`` of the states
``|\\Psi_a\\rangle = C_a^\\dagger |\\phi_a\\rangle`` and
``|\\Psi_b\\rangle = C_b^\\dagger |\\phi_b\\rangle``. One circuit must be the start of the
other, as for a ground state of `clifford_dmrg` and a state of a `CliffordTDVPEngine` built
from it, or for the input and the result of `clifford_disentangle(phi, circuit)`. The states
are not changed.

If ``C_b = U C_a``, the overlap is ``\\langle U \\phi_a|\\phi_b\\rangle``: only the extra
gates ``U`` are applied to ``|\\phi_a\\rangle``, with `cutoff` and `maxdim`. If ``C_a`` is
the longer circuit, its extra gates are applied to ``|\\phi_b\\rangle``.

Works with `"S=1/2"` and `"Qubit"` sites, without QNs or conserving Sz or its parity.

#### Named arguments and their default values:
 - `cutoff::Float64 = Float64_threshold()`: Cutoff of the application of the extra gates.
 - `maxdim::Int = typemax(Int)`: Maximum bond dimension of the application of the extra
   gates.

#### Example:
    energy, phi, circuit = clifford_dmrg(psi0, os, params)

    # S^x_j |Ψ_0>, evolved in time
    phix = apply(osx, circuit, phi)
    engine = CliffordTDVPEngine(phix, circuit, os)

    # ... `tdvpsweep!` and `clifford_disentangle!` ...

    # the overlap of S^x_j |Ψ_0> and the evolved state, written with different
    # circuits: <Ψ_0| S^x_j(t) S^x_j |Ψ_0> = e^{i E_0 t} norm(phix) ovl
    phit = getpsi(engine)
    Ct = getcircuit(engine)
    ovl = inner(phix, circuit, phit, Ct)
"""
function ITensors.inner(phi_a::MPS, circuit_a::CliffordCircuit, phi_b::MPS,
                        circuit_b::CliffordCircuit; kwargs...)
    _camps_check_options("inner", kwargs, (:cutoff, :maxdim))
    cutoff::Float64 = get(kwargs, :cutoff, Float64_threshold())
    maxdim::Int = get(kwargs, :maxdim, typemax(Int))
    _clifford_check_sites(siteinds(phi_a), "inner")
    _clifford_check_sites(siteinds(phi_b), "inner")
    _check_qns("inner", hasqns(phi_a), hasqns(phi_b), "the two MPS")
    la, lb = length(circuit_a), length(circuit_b)
    if _clifford_isprefix(circuit_a, circuit_b)
        U = CliffordCircuit(circuit_b.bonds[la+1 : lb], circuit_b.gates[la+1 : lb])
        return inner(apply(U, phi_a; cutoff = cutoff, maxdim = maxdim), phi_b)
    elseif _clifford_isprefix(circuit_b, circuit_a)
        V = CliffordCircuit(circuit_a.bonds[lb+1 : la], circuit_a.gates[lb+1 : la])
        return inner(phi_a, apply(V, phi_b; cutoff = cutoff, maxdim = maxdim))
    end
    error("`inner()`: One circuit must be the start of the other !!")
end

#################################################################################
