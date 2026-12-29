#################################################################################
#
# Clifford-augmented MPS (CAMPS): time evolution with Clifford disentangling between
# TDVP sweeps.
#
# The state is |Ψ> = C^† |φ>: the `TDVPEngine` inside evolves the MPS part φ with the
# Hamiltonian H_C = C H C^†, which is exact for a fixed circuit C:
# e^{t H} C^† |φ> = C^† e^{t H_C} |φ>. `clifford_disentangle!` disentangles φ in place with
# new gates U, so that C becomes U C, and rotates the Pauli strings of H_C by U only. Until
# the first accepted round, the circuit is empty and the MPO of H is built from the
# `OpStrings` as they are, so the engine is the same as a `TDVPEngine` of that MPO.
#
#################################################################################

"""
    mutable struct CliffordTDVPEngine{T, S}
        engine::TDVPEngine{T, S}
        os::OpStrings{ComplexF64}
        paulis::OpStrings{ComplexF64}
        circuit::CliffordCircuit
        mpo_cutoff::Float64
        mpo_maxdim::Int
    end

TDVP engine of a Clifford-augmented MPS (experimental): the state is `|Ψ> = C^† |φ>`, with
`φ` an MPS (the MPS part) and `C` a `CliffordCircuit`. It has the same functions as
`TDVPEngine` (`tdvpsweep!`, `krylov_extend!`, `updateH!`, `getpsi`, `sweepcount`,
`getenergy`, `getentropy`, `maxchi`, `totalerror`, `sweeperror`, `sweepdata`, `abstime`),
and without `clifford_disentangle!` it gives the same results as a `TDVPEngine` of the MPO of
the Hamiltonian. `clifford_disentangle!(engine)` disentangles `φ` with new Clifford gates
and rotates the Hamiltonian accordingly. Expectation values of `|Ψ>` are given by
`measure(engine, ...)`.

The functions that return properties of the state (`getpsi`, `getentropy`, `maxchi`) refer
to the MPS part `φ`, not to `|Ψ>`; the entanglement of `|Ψ>` is not available.

The Hamiltonian is given as `OpStrings`; only one Hamiltonian, no penalty states. Only
`"S=1/2"` and `"Qubit"` sites are accepted, without QNs or conserving Sz or its parity.
With QNs, `clifford_disentangle!` can use only the gates that conserve them, and gains less
(see the warning of `clifford_disentangle`).

Fields:
 - `engine::TDVPEngine{T, S}`: The engine of the MPS part.
 - `os::OpStrings{ComplexF64}`: The Hamiltonian, in the original frame.
 - `paulis::OpStrings{ComplexF64}`: The Hamiltonian `C H C^†` as Pauli strings (empty while
   `C` is).
 - `circuit::CliffordCircuit`: The circuit `C`.
 - `mpo_cutoff::Float64`, `mpo_maxdim::Int`: Options of the MPO of the Hamiltonian.
"""
mutable struct CliffordTDVPEngine{T, S}
    engine::TDVPEngine{T, S}
    os::OpStrings{ComplexF64}
    paulis::OpStrings{ComplexF64}
    circuit::CliffordCircuit
    mpo_cutoff::Float64
    mpo_maxdim::Int
end

#################################################################################

# A copy of `os` with complex coefficients, as stored in the engine. The MPO of a term with a
# real coefficient stays real.
_complex_opstrings(os::OpStrings)::OpStrings{ComplexF64} =
    OpString{ComplexF64}[OpString(ComplexF64(term.coeff), copy(operators(term)))
                         for term in os]

#################################################################################

"""
    function CliffordTDVPEngine(psi::MPS, os::OpStrings; kwargs...)
    function CliffordTDVPEngine(phi::MPS, circuit::CliffordCircuit, os::OpStrings; kwargs...)

Constructor of the `CliffordTDVPEngine` of the Hamiltonian `os`. The first form starts
from the state `psi` with an empty circuit. The second form starts from the state
`|Ψ> = C^† |φ>` with the MPS part `phi` and the circuit `C` (e.g. from `clifford_dmrg`):
the Hamiltonian is rotated through `C`, and `clifford_disentangle!` appends its new gates to
a copy of `C`. `os` need not be the Hamiltonian that gave `C` (e.g. a quench).

#### Named arguments and their default values:
 - `mpo_cutoff::Float64 = Float64_threshold()`: Cutoff of the MPO of the Hamiltonian, as in
   `MPO(::OpStrings, sites)`.
 - `mpo_maxdim::Int = typemax(Int)`: Maximum number of singular values kept on each bond of
   the MPO of the Hamiltonian, as in `MPO(::OpStrings, sites)`.

#### Example:
    sites = siteinds("S=1/2", N)
    engine = CliffordTDVPEngine(psi0, os)
    for step = 1 : nsteps
        tdvpsweep!(engine, -im * dt; nsite = 2, maxdim = 128, cutoff = 1e-12)
        step % 10 == 0 && clifford_disentangle!(engine; outputlevel = 0)
        push!(sz, measure(Float64, engine, "Sz", N ÷ 2))
    end

    # from a ground state of `clifford_dmrg`, after a local quench
    E0, phi0, C0 = clifford_dmrg(psi0, os, params)
    engine = CliffordTDVPEngine(apply(osx, C0, phi0), C0, os)
"""
CliffordTDVPEngine(psi::MPS, os::OpStrings; kwargs...) =
    CliffordTDVPEngine(psi, CliffordCircuit(), os; kwargs...)

function CliffordTDVPEngine(phi::MPS, circuit::CliffordCircuit, os::OpStrings; kwargs...)
    _camps_check_options("CliffordTDVPEngine", kwargs, (:mpo_cutoff, :mpo_maxdim))
    mpo_cutoff::Float64 = get(kwargs, :mpo_cutoff, Float64_threshold())
    mpo_maxdim::Int = get(kwargs, :mpo_maxdim, typemax(Int))

    sites = siteinds(phi)
    _clifford_check_sites(sites, "CliffordTDVPEngine")
    paulis = isempty(circuit) ? OpStrings() :
        _clifford_rotate_opstrings(circuit, os, sites, "CliffordTDVPEngine")
    H = MPO(isempty(circuit) ? os : paulis, sites; cutoff = mpo_cutoff, maxdim = mpo_maxdim)
    return CliffordTDVPEngine(TDVPEngine(phi, H), _complex_opstrings(os), paulis,
                              copy(circuit), mpo_cutoff, mpo_maxdim)
end

#################################################################################

"""
    function Base.copy(engine::CliffordTDVPEngine)

Shallow copy of `CliffordTDVPEngine`.
"""
Base.copy(ce::CliffordTDVPEngine) = CliffordTDVPEngine(copy(ce.engine), copy(ce.os),
                                                       copy(ce.paulis), copy(ce.circuit),
                                                       ce.mpo_cutoff, ce.mpo_maxdim)

#################################################################################

"""
    function getpsi(engine::CliffordTDVPEngine)
    function sweepcount(engine::CliffordTDVPEngine)
    function getenergy(engine::CliffordTDVPEngine)
    function getentropy(engine::CliffordTDVPEngine)
    function maxchi(engine::CliffordTDVPEngine)
    function totalerror(engine::CliffordTDVPEngine)
    function sweeperror(engine::CliffordTDVPEngine)
    function sweepdata(engine::CliffordTDVPEngine)
    function abstime(engine::CliffordTDVPEngine)

As for `TDVPEngine`. `getpsi` returns (a shallow copy of) the MPS part `φ`, and `getentropy`
and `maxchi` refer to `φ`, not to the state `|Ψ> = C^† |φ>`. `totalerror` and `sweeperror`
are the errors of the TDVP sweeps; those of `clifford_disentangle!` are returned by it.
"""
getpsi(ce::CliffordTDVPEngine) = getpsi(ce.engine)
sweepcount(ce::CliffordTDVPEngine) = sweepcount(ce.engine)
getenergy(ce::CliffordTDVPEngine) = getenergy(ce.engine)
getentropy(ce::CliffordTDVPEngine) = getentropy(ce.engine)
maxchi(ce::CliffordTDVPEngine) = maxchi(ce.engine)
totalerror(ce::CliffordTDVPEngine) = totalerror(ce.engine)
sweeperror(ce::CliffordTDVPEngine) = sweeperror(ce.engine)
sweepdata(ce::CliffordTDVPEngine) = sweepdata(ce.engine)
abstime(ce::CliffordTDVPEngine) = abstime(ce.engine)

#################################################################################

"""
    function getcircuit(engine::CliffordTDVPEngine)::CliffordCircuit

Returns (a copy of) the Clifford circuit `C` of the state `|Ψ> = C^† |φ>`.
"""
getcircuit(ce::CliffordTDVPEngine)::CliffordCircuit = copy(ce.circuit)

#################################################################################

"""
    function tdvpsweep!(engine::CliffordTDVPEngine, time_step::Union{Float64, ComplexF64};
                        kwargs...)

Performs one TDVP sweep of the MPS part, as `tdvpsweep!` of `TDVPEngine`, with the same
named arguments.
"""
tdvpsweep!(ce::CliffordTDVPEngine, time_step::Union{Float64, ComplexF64}; kwargs...) =
    tdvpsweep!(ce.engine, time_step; kwargs...)

#################################################################################

"""
    function krylov_extend!(engine::CliffordTDVPEngine; kwargs...)

Global Subspace Expansion of the MPS part, as `krylov_extend!` of `TDVPEngine`, with the
same named arguments.
"""
krylov_extend!(ce::CliffordTDVPEngine; kwargs...) = krylov_extend!(ce.engine; kwargs...)

#################################################################################

"""
    function updateH!(engine::CliffordTDVPEngine, os::OpStrings)

Replaces the Hamiltonian by `os`, given in the original frame: it is rotated through the
circuit of the engine. All the environments are recalculated.

#### Example:
    # H(t): a function that returns the `OpStrings` at time t
    for step = 1 : 100
        updateH!(engine, H((step - 0.5) * dt))
        tdvpsweep!(engine, -im * dt; nsite = 2, maxdim = 128, cutoff = 1e-12)
    end
"""
function updateH!(ce::CliffordTDVPEngine, os::OpStrings)::CliffordTDVPEngine
    # Everything is built before the engine is changed, so that an error leaves it as it was
    sites = siteinds(ce.engine.sysenv.psi)
    paulis = isempty(ce.circuit) ? OpStrings() :
        _clifford_rotate_opstrings(ce.circuit, os, sites, "updateH!")
    H = MPO(isempty(ce.circuit) ? os : paulis, sites;
            cutoff = ce.mpo_cutoff,
            maxdim = ce.mpo_maxdim)
    updateH!(ce.engine, H)
    ce.os = _complex_opstrings(os)
    ce.paulis = paulis
    return ce
end

#################################################################################

"""
    function clifford_disentangle!(engine::CliffordTDVPEngine; kwargs...)::NamedTuple

Disentangles the MPS part `φ` of the engine in place with two-site Clifford gates, as
`clifford_disentangle` does, and keeps the new gates `U` only if they lower the sum over
all bonds of the entropy of `criterion`. If they are kept, the circuit becomes `U C`, the
Hamiltonian is rotated by `U` and all the environments are recalculated (`updateH!` is
called internally). Otherwise the engine is not changed.

After the gates are kept, the bond dimension of `φ` may be lower: a one-site TDVP sweep
cannot raise it, so use `nsite = 2` or `"dynamic"`, or `krylov_extend!`.

#### Named arguments and their default values:
Those of `clifford_disentangle` (`criterion`, `nscreen`, `nsweeps`, `entanglement_tol`,
`entanglement_rtol`, `maxdim`, `mindim`, `cutoff`, `svd_alg`, `outputlevel`), with the same
defaults.

#### Return values:
 - `::NamedTuple`: `accepted::Bool` (the gates were kept), `ngates::Int` (gates added to
   the circuit), `entropy_before::Float64` and `entropy_after::Float64` (sums over the bonds
   of the entropy of `criterion`), `truncerr::Float64` (largest truncation error), and
   `mpo_maxlinkdim::Int` (largest bond dimension of the MPO of the Hamiltonian).

#### Example:
    res = clifford_disentangle!(engine; outputlevel = 0)
    res.accepted && println("added ", res.ngates, " gates")
"""
function clifford_disentangle!(ce::CliffordTDVPEngine; kwargs...)::NamedTuple
    sysenv = ce.engine.sysenv
    # Disentangled on a copy: the engine changes only if the gates are kept
    phi = copy(sysenv.psi)
    circuit, ent_before, ent_after, truncerr = _clifford_disentangle!(phi,
                                                                      "clifford_disentangle!";
                                                                      kwargs...)
    # Each gate gained more than `entanglement_tol` and `entanglement_rtol` allow; the
    # truncation may still undo it
    accepted = !isempty(circuit) && ent_after < ent_before
    if accepted
        sites = siteinds(phi)
        paulis = _clifford_rotate_opstrings(circuit, isempty(ce.circuit) ? ce.os : ce.paulis,
                                            sites, "clifford_disentangle!")
        H = MPO(paulis, sites; cutoff = ce.mpo_cutoff, maxdim = ce.mpo_maxdim)
        # `updateH!` recalculates all the environments, also those of the new `phi`
        sysenv.psi = phi
        updateH!(ce.engine, H)
        ce.paulis = paulis
        append!(ce.circuit, circuit)
    end
    mpo_maxlinkdim = maxlinkdim(ce.engine.sysenv.PH.H)
    return (accepted = accepted,
            ngates = accepted ? length(circuit) : 0,
            entropy_before = ent_before,
            entropy_after = ent_after,
            truncerr = truncerr,
            mpo_maxlinkdim = mpo_maxlinkdim)
end

#################################################################################

"""
    function measure(::Type{T} = ComplexF64, engine::CliffordTDVPEngine, opstr::String,
                     pos::Int)
    function measure(::Type{T} = ComplexF64, engine::CliffordTDVPEngine, opstr::String;
                     sites = 1 : N)
    function measure(::Type{T} = ComplexF64, engine::CliffordTDVPEngine,
                     oppairs::Vector{Pair{String, Int}})
    function measure(::Type{T} = ComplexF64, engine::CliffordTDVPEngine, os::OpStrings)

Expectation values in the state `|Ψ> = C^† |φ>` of the engine, as
`measure(T, getcircuit(engine), getpsi(engine), ...)`. The engine is not changed.

#### Example:
    sz = measure(Float64, engine, "Sz")
    czz = measure(Float64, engine, ["Sz" => 1, "Sz" => 5])
"""
measure(::Type{T}, ce::CliffordTDVPEngine, args...;
        kwargs...) where T <: Union{ComplexF64, Float64} =
    measure(T, ce.circuit, ce.engine.sysenv.psi, args...; kwargs...)

measure(ce::CliffordTDVPEngine, args...; kwargs...) =
    measure(ComplexF64, ce.circuit, ce.engine.sysenv.psi, args...; kwargs...)

#################################################################################
