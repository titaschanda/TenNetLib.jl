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

A TDVP time evolution in progress of a Clifford-augmented MPS
``|\\Psi\\rangle = C^\\dagger |\\phi\\rangle`` (experimental), as `TDVPEngine` is for an MPS.
Here ``|\\phi\\rangle`` is an MPS, the MPS part, and ``C`` a `CliffordCircuit`. It is made
by `CliffordTDVPEngine(psi, os)` from an MPS, or by `CliffordTDVPEngine(phi, circuit, os)`
from a CAMPS.

It has the functions of `TDVPEngine`: `tdvpsweep!`, `krylov_extend!`, `updateH!`, `getpsi`,
`sweepcount`, `getenergy`, `getentropy`, `maxchi`, `totalerror`, `sweeperror`, `sweepdata`
and `abstime`. Its own functions are:
 - `clifford_disentangle!(engine)`: Disentangles ``|\\phi\\rangle`` with new Clifford gates,
   and rotates the Hamiltonian accordingly.
 - `getcircuit(engine)`: Returns the circuit ``C``.
 - `measure(engine, ...)`: Expectation values in the state ``|\\Psi\\rangle``.

Started from an MPS (empty circuit) and without `clifford_disentangle!`, it gives the same
results as a `TDVPEngine` of the MPO of the Hamiltonian.

The functions that return properties of the state (`getpsi`, `getentropy`, `maxchi`) refer
to the MPS part ``|\\phi\\rangle``, not to ``|\\Psi\\rangle``. The entanglement of
``|\\Psi\\rangle`` is not available.

The Hamiltonian is given as `OpStrings`: only one Hamiltonian, no penalty states. Works with
`"S=1/2"` and `"Qubit"` sites, without QNs or conserving Sz or its parity. With QNs,
`clifford_disentangle!` can use only the gates that conserve them, and gains less (see the
warning of `clifford_disentangle`).

Its fields are:
 - `engine::TDVPEngine{T, S}`: The engine of the MPS part.
 - `os::OpStrings{ComplexF64}`: The Hamiltonian, in the original frame.
 - `paulis::OpStrings{ComplexF64}`: The Hamiltonian ``C H C^\\dagger`` as Pauli strings
   (empty while ``C`` is).
 - `circuit::CliffordCircuit`: The circuit ``C``.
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
    function CliffordTDVPEngine(phi::MPS, circuit::CliffordCircuit, os::OpStrings;
                                kwargs...)

Returns a `CliffordTDVPEngine` that evolves a Clifford-augmented MPS in time with the
Hamiltonian `os`. Each call of
[`tdvpsweep!`](@ref tdvpsweep!(::CliffordTDVPEngine, ::Union{Float64, ComplexF64})) makes
one time step, and [`clifford_disentangle!`](@ref) adds gates to the circuit that lower the
entanglement of the MPS part.
 - The first form starts from the MPS `psi`, with an empty circuit.
 - The second form starts from the state ``|\\Psi\\rangle = C^\\dagger |\\phi\\rangle``, with
   the MPS part `phi` and the circuit ``C`` (e.g., from [`clifford_dmrg`](@ref)). The
   Hamiltonian is rotated through ``C``, and `clifford_disentangle!` appends its new gates
   to a copy of ``C``. `os` need not be the Hamiltonian that gave ``C`` (e.g., after a
   quench).

#### Named arguments and their default values:
 - `mpo_cutoff::Float64 = Float64_threshold()`: Cutoff of the MPO of the Hamiltonian, as in
   `MPO(::OpStrings, sites)`.
 - `mpo_maxdim::Int = typemax(Int)`: Maximum number of singular values kept on each bond of
   the MPO of the Hamiltonian, as in `MPO(::OpStrings, sites)`.

#### Example:
    # from the MPS psi0, with an empty circuit
    engine = CliffordTDVPEngine(psi0, os)

    sz = Float64[]
    for step = 1 : 100
        tdvpsweep!(engine, -im * dt; nsite = 2, maxdim = 128, cutoff = 1e-12)
        step % 10 == 0 && clifford_disentangle!(engine; outputlevel = 0)

        sz_mid = measure(Float64, engine, "Sz", N ÷ 2)
        push!(sz, sz_mid)
    end

    # from S^x_j |Ψ_0>, where |Ψ_0> is the ground state found by `clifford_dmrg`
    energy, phi, circuit = clifford_dmrg(psi0, os, params)

    j = N ÷ 2
    osx = OpStrings()
    osx += 1.0, "Sx" => j
    phix = apply(osx, circuit, phi)

    engine = CliffordTDVPEngine(phix, circuit, os)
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

Returns a shallow copy of the `CliffordTDVPEngine`.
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

These functions work as for a `TDVPEngine`. `getpsi` returns a shallow copy of the MPS part
``|\\phi\\rangle``. `getentropy` and `maxchi` also refer to ``|\\phi\\rangle``, not to the
state ``|\\Psi\\rangle = C^\\dagger |\\phi\\rangle``. `totalerror` and `sweeperror` are the
errors of the TDVP sweeps. `clifford_disentangle!` returns its own errors.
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

Returns a copy of the Clifford circuit ``C`` of the state
``|\\Psi\\rangle = C^\\dagger |\\phi\\rangle``.
"""
getcircuit(ce::CliffordTDVPEngine)::CliffordCircuit = copy(ce.circuit)

#################################################################################

"""
    function tdvpsweep!(engine::CliffordTDVPEngine,
                        time_step::Union{Float64, ComplexF64}; kwargs...)

Evolves the state ``|\\Psi\\rangle = C^\\dagger |\\phi\\rangle`` of `engine` by one time
step, in place. It applies ``e^{\\tau H}`` to ``|\\Psi\\rangle``, where ``\\tau`` is
`time_step`, by one TDVP sweep of the MPS part ``|\\phi\\rangle`` with the rotated
Hamiltonian. For real time with step `dt`, `time_step` is `-im * dt`. The sweep is that of
[`tdvpsweep!`](@ref tdvpsweep!(::TDVPEngine{<:ProjEnv}, ::Union{Float64, ComplexF64})) of
a `TDVPEngine`, with the same named arguments.
"""
tdvpsweep!(ce::CliffordTDVPEngine, time_step::Union{Float64, ComplexF64}; kwargs...) =
    tdvpsweep!(ce.engine, time_step; kwargs...)

#################################################################################

"""
    function krylov_extend!(engine::CliffordTDVPEngine; kwargs...)

Enlarges the bonds of the MPS part ``|\\phi\\rangle`` by Global Subspace Expansion (GSE)
with the rotated Hamiltonian, without changing the state, as
[`krylov_extend!`](@ref krylov_extend!(engine::TDVPEngine; kwargs...)) of a `TDVPEngine`
does, with the same named arguments.
"""
krylov_extend!(ce::CliffordTDVPEngine; kwargs...) = krylov_extend!(ce.engine; kwargs...)

#################################################################################

"""
    function updateH!(engine::CliffordTDVPEngine, os::OpStrings)

Replaces the Hamiltonian of the engine by `os`. `os` is given in the original frame and is
rotated through the circuit of the engine. All the environments are recalculated.

#### Example:
    # hamiltonian(t): a function that returns the `OpStrings` of H(t)
    for step = 1 : 100
        t = (step - 0.5) * dt
        os_t = hamiltonian(t)
        updateH!(engine, os_t)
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

Disentangles the MPS part ``|\\phi\\rangle`` of the engine with two-site Clifford gates, as
[`clifford_disentangle`](@ref clifford_disentangle(psi::MPS; kwargs...)) does, and returns a
summary. The new gates ``U`` are kept only if they lower the entropy of `criterion` summed
over all the bonds:
 - If they are kept, the circuit becomes ``U C``, the Hamiltonian is rotated by ``U``, and
   all the environments are recalculated (`updateH!` is called internally).
 - Otherwise the engine is not changed.

After the gates are kept, the bond dimension of ``|\\phi\\rangle`` may be lower. A
single-site TDVP sweep cannot raise it again: use `nsite = 2` or `"dynamic"`, or
`krylov_extend!`.

#### Named arguments and their default values:
Those of `clifford_disentangle` (`criterion`, `nscreen`, `nsweeps`, `entanglement_tol`,
`entanglement_rtol`, `maxdim`, `mindim`, `cutoff`, `svd_alg`, `outputlevel`), with the same
defaults.

#### Return values:
 - `::NamedTuple`: The summary, with the fields:
   - `accepted::Bool`: Whether the gates were kept.
   - `ngates::Int`: The number of gates added to the circuit.
   - `entropy_before::Float64`, `entropy_after::Float64`: The sums over the bonds of the
     entropy of `criterion`, before and after the disentangling.
   - `truncerr::Float64`: The largest truncation error.
   - `mpo_maxlinkdim::Int`: The largest bond dimension of the MPO of the Hamiltonian.

#### Example:
    for step = 1 : 100
        tdvpsweep!(engine, -im * dt; nsite = 2, maxdim = 128, cutoff = 1e-12)

        # new gates every 10 steps
        if step % 10 == 0
            res = clifford_disentangle!(engine; outputlevel = 0)
            mpo_dim = res.mpo_maxlinkdim  # grows with the gates
        end
    end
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

Returns expectation values in the state ``|\\Psi\\rangle = C^\\dagger |\\phi\\rangle`` of the
engine, as `measure(T, getcircuit(engine), getpsi(engine), ...)` does. The engine is not
changed.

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
