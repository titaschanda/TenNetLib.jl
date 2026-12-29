#################################################################################
#
# Clifford-augmented MPS (CAMPS): stabilizer disentangling of an MPS.
#
# Convention (as in M. Frau's thesis, Sec. 6.2): the physical state |Ψ> is written as
# |Ψ> = C^† |ψ>, with |ψ> an MPS (the "MPS part") and C = u_K ⋯ u_2 u_1 a circuit of
# two-site Clifford gates. Expectation values are <Ψ|O|Ψ> = <ψ| C O C^† |ψ>.
#
#################################################################################

const _clifford_disentangle_options = (:criterion, :nscreen, :nsweeps, :entanglement_tol,
                                       :entanglement_rtol, :maxdim, :mindim, :cutoff,
                                       :svd_alg, :outputlevel)

#################################################################################

# The `4 × 16` matrix `W` of the gate `G` that gives the reduced density matrix of the site
# `keep` (1 or 2) of the two sites from their Gram matrix `K`:
# `ρ[(x, k), (x', k')] = Σ_{a, b} W[(x, x'), (a, b)] K[(a, k), (b, k')]`, i.e.,
# `ρ = Tr_t (G K G^†)`, with `t` the other site and `k` the outer link on the side of
# `keep`. The indices `(x, x')` and `(a, b)` have their first entry running fastest.
function _clifford_reduction(G::_CliffordMatrix, keep::Int)::_CliffordMatrix
    W = zeros(eltype(G), 4, 16)
    for xx = 1 : 2, xp = 1 : 2, aa = 1 : 4, bb = 1 : 4, tt = 1 : 2
        ii = keep == 1 ? xx + 2 * (tt - 1) : tt + 2 * (xx - 1)
        jj = keep == 1 ? xp + 2 * (tt - 1) : tt + 2 * (xp - 1)
        W[xx + 2 * (xp - 1), aa + 4 * (bb - 1)] += G[ii, aa] * conj(G[jj, bb])
    end
    return W
end

#################################################################################

# The von Neumann entropy from `R = W * K` (see `_clifford_reduction`) of a reduced density
# matrix of size `2 dk`, with trace `nrm`.
function _clifford_vn_entropy(R::Matrix, dk::Int, nrm::Float64)::Float64
    rho = reshape(permutedims(reshape(R, 2, 2, dk, dk), (1, 3, 2, 4)), 2 * dk, 2 * dk)
    p = eigvals(Hermitian(rho)) ./ nrm
    return -sum(x -> x > 0.0 ? x * log(x) : 0.0, p)
end

#################################################################################

# Returns the position, in the list of gates of `_clifford_classes`, of the gate on
# `(s1, s2)` that gives the lowest entanglement of the two-site tensor `theta`, whose other
# indices are `linds` (on the side of `s1`) and `rinds`. `wleft` and `wright` are the
# matrices of `_clifford_reduction` of the gates, for the site kept on each side.
#
# The Gram matrix `K = θ θ^†` is formed once, summed over the larger of the outer links.
# Every gate only maps it to a reduced density matrix, by one product of a `4 × 16` matrix
# with a `16 × dk^2` one. `"renyi2"` needs only `Tr ρ^2 = Σ |ρ_ij|^2`. `"entropy"`
# diagonalizes `ρ` for every gate. `"screened_entropy"` diagonalizes it for the `nscreen`
# gates of lowest Rényi-2 entropy and for the identity. The identity, the first gate, is
# kept unless another gate is lower by more than a relative `100 * Float64_threshold()`. Also
# returns the entropy of `theta` itself (with the identity) and that with the chosen gate.
function _best_clifford(theta::ITensor, s1::Index, s2::Index, linds, rinds,
                        wleft::Vector{_CliffordMatrix}, wright::Vector{_CliffordMatrix},
                        criterion::String, nscreen::Int)::Tuple{Int, Float64, Float64}
    dl = prod(dim.(linds); init = 1)
    dr = prod(dim.(rinds); init = 1)
    if dl <= dr
        A = reshape(Array(theta, s1, s2, linds..., rinds...), 4 * dl, dr)
        dk = dl
        wmats = wleft
    else
        A = reshape(Array(theta, s1, s2, rinds..., linds...), 4 * dr, dl)
        dk = dr
        wmats = wright
    end
    K = A * A'
    nrm = real(tr(K))
    Kb = reshape(permutedims(reshape(K, 4, dk, 4, dk), (1, 3, 2, 4)), 16, dk * dk)

    ng = length(wmats)
    costs = zeros(Float64, ng)
    if criterion == "entropy"
        @threaded_loop for kk = 1 : ng
            costs[kk] = _clifford_vn_entropy(wmats[kk] * Kb, dk, nrm)
        end
    else
        @threaded_loop for kk = 1 : ng
            costs[kk] = -log(sum(abs2, wmats[kk] * Kb) / nrm^2)
        end
        if criterion == "screened_entropy"
            cands = union([1], sortperm(costs)[1 : min(nscreen, ng)])
            fill!(costs, Inf)
            @threaded_loop for jj = 1 : length(cands)
                kk = cands[jj]
                costs[kk] = _clifford_vn_entropy(wmats[kk] * Kb, dk, nrm)
            end
        end
    end
    best = argmin(costs)
    costs[best] < costs[1] - 100 * Float64_threshold() * max(1.0, abs(costs[1])) ||
        (best = 1)
    return best, costs[1], costs[best]
end

#################################################################################

# The entropy of the normalized weights `p` for the criterion of `clifford_disentangle`
_clifford_entropy(p::Vector{Float64}, criterion::String) =
    max(0.0, criterion == "renyi2" ? -log(sum(abs2, p)) :
                                     -sum(x -> x > 0.0 ? x * log(x) : 0.0, p))

#################################################################################

"""
    function clifford_disentangle(psi::MPS; kwargs...)::Tuple{MPS, CliffordCircuit}

Lowers the entanglement of the MPS `psi` with two-site Clifford gates (stabilizer
disentangling), and returns the disentangled MPS `phi` and the `CliffordCircuit` ``C`` of
the gates. Then ``|\\phi\\rangle = C |\\psi\\rangle`` up to the truncation, so
``|\\psi\\rangle = C^\\dagger |\\phi\\rangle`` is a Clifford-augmented MPS with the MPS part
`phi`. The method is that of X. Qian et al.,
[Phys. Rev. Lett. 133, 190402 (2024)](https://doi.org/10.1103/PhysRevLett.133.190402),
and M. Frau et al.,
[SciPost Phys. 18, 165 (2025)](https://scipost.org/10.21468/SciPostPhys.18.5.165).

To measure `psi`, use `measure(circuit, phi, ...)`, or measure `phi` with the operators
rotated by `clifford_rotate`.

Works with `"S=1/2"` and `"Qubit"` sites, without QNs, conserving Sz (`conserve_sz`, or
`conserve_number` for `"Qubit"`) or conserving only its parity (`conserve_szparity`, or
`conserve_parity`). The gates are Clifford gates in the basis of the site indices.

!!! warning "With QNs, the gain is smaller"
    Only the gates that conserve the QNs are tried: 4 of the 20 classes when Sz is
    conserved, 12 when its parity is. The disentangling is then weaker, and may be none at
    all: in tests on Heisenberg chains, no Sz-conserving gate lowered the entanglement, and
    the parity-conserving gates helped in some models but not in others. Compare with a run
    without QNs before relying on it.

The sweeps go from left to right and back. At each bond:
 1. The two-site tensor is formed at the orthogonality center.
 2. One gate of each class of two-site Clifford gates is tried on it: 20 gates, or fewer
    with QNs. Gates that differ only by single-site Cliffords applied after them give the
    same Schmidt values, so one gate per class is enough.
 3. The gate with the lowest entanglement across the bond (see `criterion`) is applied, if
    it lowers the entanglement by more than `entanglement_tol` and `entanglement_rtol`
    allow.
 4. The tensor is split again by SVD.

No gate is tried at a bond of dimension one. The sweeps stop after a full sweep that applies
no gate, or after `nsweeps` full sweeps.

The gates are compared through the Gram matrix of the two-site tensor, summed over the
larger of its two outer links. It is formed once per bond, at a cost of ``16 \\chi^3`` for
the bond dimension ``\\chi``. Each gate then costs ``O(\\chi^2)`` for the Rényi-2 entropy,
and a diagonalization of a ``2\\chi \\times 2\\chi`` matrix for the von Neumann entropy.

#### Arguments:
 - `psi::MPS`: The MPS to disentangle. It is not changed.

#### Named arguments and their default values:
 - `criterion::String = "screened_entropy"`: The entropy that each gate lowers at its bond:
   - `"screened_entropy"`: The von Neumann entropy, found in two steps. First, the Rényi-2
     entropy of every gate is computed, which needs no diagonalization (``O(\\chi^2)`` per
     gate). Then the von Neumann entropy is computed for the `nscreen` gates with the lowest
     Rényi-2 entropy, and for the identity. The result is that of `"entropy"` whenever the
     best gate is among those screened. The cost per bond is about that of the SVD that
     splits the two-site tensor.
   - `"entropy"`: The von Neumann entropy, with every gate diagonalized: 20
     diagonalizations per bond without QNs, in place of at most `nscreen + 1`.
   - `"renyi2"`: The Rényi-2 entropy, the cheapest. It may apply more gates, which lower the
     Rényi-2 entropy but hardly the von Neumann one, and make the rotated operators larger.
 - `nscreen::Int = 4`: Number of gates diagonalized for `criterion = "screened_entropy"`.
 - `nsweeps::Int = -1`: Maximum number of full sweeps. `-1` sets no limit.
 - `entanglement_tol::Float64 = 1e-10`, `entanglement_rtol::Float64 = 0.005`: A gate is
   applied only if it lowers the entropy `S` of `criterion` at its bond by more than
   `max(entanglement_tol, entanglement_rtol * S)`, as in `clifford_dmrg`. Gates with a
   marginal gain, or with a gain of round-off only, lengthen the circuit and the rotated
   operators for nothing.
 - `maxdim::Int = maxlinkdim(psi)`: Maximum bond dimension after the SVD. By default the
   bond dimension never grows beyond that of `psi`.
 - `mindim::Int = 1`: Minimum bond dimension after the SVD.
 - `cutoff::Float64 = Float64_threshold()`: Cutoff of the SVD.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.
 - `outputlevel::Int = 1`: `0` prints nothing, `1` prints after every sweep.

#### Return values:
 - `::MPS`: The disentangled MPS (MPS part), with the orthogonality center on the first site.
 - `::CliffordCircuit`: The Clifford gates, in the order in which they were applied.

#### Example:
    # `psi`: an MPS of "S=1/2" sites, e.g., from DMRG
    phi, circuit = clifford_disentangle(psi; cutoff = 1e-12)

    # the expectation values of `psi`, up to the truncation
    sz = measure(Float64, circuit, phi, "Sz")
"""
function clifford_disentangle(psi::MPS; kwargs...)::Tuple{MPS, CliffordCircuit}
    phi = copy(psi)
    circuit, _, _, _ = _clifford_disentangle!(phi, "clifford_disentangle"; kwargs...)
    return phi, circuit
end

#################################################################################

"""
    function clifford_disentangle(phi::MPS, circuit::CliffordCircuit;
                                  kwargs...)::Tuple{MPS, CliffordCircuit}

Disentangles the state ``|\\Psi\\rangle = C^\\dagger |\\phi\\rangle`` further, and returns its
new MPS part and circuit. `phi` is the MPS part and `circuit` the circuit ``C`` (e.g., from
`clifford_dmrg` or `clifford_disentangle`). `phi` is disentangled as by
`clifford_disentangle(phi)`, with new gates ``U``, and the returned circuit is ``U C``: a
copy of `circuit` with the new gates appended. Neither `phi` nor `circuit` is changed. The
named arguments are those of `clifford_disentangle(psi)`.

#### Example:
    energy, phi, circuit = clifford_dmrg(psi0, os, params)

    phi2, circuit2 = clifford_disentangle(phi, circuit; cutoff = 1e-12)
    sz3 = measure(circuit2, phi2, "Sz", 3)  # the same as with circuit and phi
"""
function clifford_disentangle(phi::MPS, circuit::CliffordCircuit;
                              kwargs...)::Tuple{MPS, CliffordCircuit}
    any(bond -> bond >= length(phi), circuit.bonds) &&
        error("`clifford_disentangle()`: A gate of the circuit does not fit in " *
              "$(length(phi)) sites !!")
    _clifford_check_circuit(circuit,
                            _clifford_check_sites(siteinds(phi), "clifford_disentangle"),
                            "clifford_disentangle")
    phi, newgates = clifford_disentangle(phi; kwargs...)
    return phi, append!(copy(circuit), newgates)
end

#################################################################################

# Disentangles `phi` in place (see `clifford_disentangle`), with the orthogonality center on
# the first site at the end. Returns the circuit of the applied gates, the sums over all
# bonds of the entropy of the criterion before and after, and the largest truncation
# error. `fname` is the name of the calling function, for the errors.
function _clifford_disentangle!(phi::MPS, fname::String;
                                kwargs...)::Tuple{CliffordCircuit, Float64, Float64, Float64}
    _camps_check_options(fname, kwargs, _clifford_disentangle_options)
    criterion::String = get(kwargs, :criterion, "screened_entropy")
    nscreen::Int = get(kwargs, :nscreen, 4)
    nsweeps::Int = get(kwargs, :nsweeps, -1)
    entanglement_tol::Float64 = get(kwargs, :entanglement_tol, 1e-10)
    entanglement_rtol::Float64 = get(kwargs, :entanglement_rtol, 0.005)
    maxdim::Int = get(kwargs, :maxdim, maxlinkdim(phi))
    mindim::Int = get(kwargs, :mindim, 1)
    cutoff::Float64 = get(kwargs, :cutoff, Float64_threshold())
    svd_alg::String = get(kwargs, :svd_alg, "divide_and_conquer")
    outputlevel::Int = get(kwargs, :outputlevel, 1)

    !(criterion in ("renyi2", "entropy", "screened_entropy")) &&
        error("`$fname()`: `criterion` must be \"renyi2\", \"entropy\" or " *
              "\"screened_entropy\" !!")
    nscreen < 1 && error("`$fname()`: `nscreen` must be at least 1 !!")
    (entanglement_tol < 0.0 || entanglement_rtol < 0.0) &&
        error("`$fname()`: `entanglement_tol` and `entanglement_rtol` must not be negative !!")
    (nsweeps < 1 && nsweeps != -1) &&
        error("`$fname()`: `nsweeps` must be positive, or -1 for no limit !!")
    N = length(phi)
    N < 2 && error("`$fname()`: The MPS must have at least two sites !!")

    sites = siteinds(phi)
    mode = _clifford_check_sites(sites, fname)
    names = _clifford_class_table(mode)
    gates = _clifford_classes(mode)
    wleft = _CliffordMatrix[_clifford_reduction(G, 1) for G in gates]
    wright = _CliffordMatrix[_clifford_reduction(G, 2) for G in gates]

    orthogonalize!(phi, 1)
    circuit = CliffordCircuit()
    entropies = zeros(Float64, N - 1)
    sum_initial = 0.0
    roundtruncerr = 0.0
    sw = 0
    while nsweeps == -1 || sw < nsweeps
        sw += 1
        # The sum of the entropies before the sweep: a gate on the bonds to the left of `b`
        # does not change the entropy at `b`, so it is the one of `theta` in the
        # left-to-right half sweep.
        sum_before = 0.0
        sw_time = @elapsed begin
            napplied = 0
            maxtruncerr = 0.0
            for (ortho, bonds) in (("left", 1 : N - 1), ("right", N - 1 : -1 : 1))
                for b in bonds
                    s1, s2 = sites[b], sites[b+1]
                    linds = [ii for ii in uniqueinds(phi[b], phi[b+1]) if ii != s1]
                    rinds = [ii for ii in uniqueinds(phi[b+1], phi[b]) if ii != s2]
                    theta = phi[b] * phi[b+1]
                    # A bond of dimension one has no entanglement to lower
                    best, ent, ent_best = 1, 0.0, 0.0
                    dim(commonind(phi[b], phi[b+1])) > 1 &&
                        ((best, ent, ent_best) = _best_clifford(theta, s1, s2, linds, rinds,
                                                                wleft, wright, criterion,
                                                                nscreen))
                    ortho == "left" && (sum_before += ent)
                    # A marginal gain, or one of round-off, is not worth a gate
                    ent - ent_best <= max(entanglement_tol, entanglement_rtol * ent) &&
                        (best = 1)
                    if best != 1
                        theta = noprime(_clifford_itensor(gates[best], s1, s2) * theta)
                        push!(circuit, b => names[best])
                        napplied += 1
                    end
                    spec = replacebond!(phi, b, theta;
                                        maxdim = maxdim,
                                        mindim = mindim,
                                        cutoff = cutoff,
                                        ortho = ortho,
                                        svd_alg = svd_alg)
                    maxtruncerr = max(maxtruncerr, spec.truncerr)
                    ortho == "right" &&
                        (entropies[b] = _clifford_entropy(spec.eigs ./ sum(spec.eigs),
                                                          criterion))
                end
            end
        end

        if outputlevel > 0
            println(_rule)
            println("At sweep $sw => ",
                    "SumS=$(sum(entropies)), ",
                    "ΔS=$(sum(entropies) - sum_before), ",
                    "MaxS=$(maximum(entropies)), ",
                    "MaxLinkDim=$(maxlinkdim(phi)), ",
                    "Gates=$napplied, ",
                    "MaxErr=$(_sci(maxtruncerr)), ",
                    "Time=$(round(sw_time, digits = 3))")
            println(_rule)
            flush(stdout)
        end
        sw == 1 && (sum_initial = sum_before)
        roundtruncerr = max(roundtruncerr, maxtruncerr)
        napplied == 0 && break
    end
    return circuit, sum_initial, sum(entropies), roundtruncerr
end

#################################################################################
