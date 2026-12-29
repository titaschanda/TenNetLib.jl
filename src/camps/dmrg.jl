#################################################################################
#
# Clifford-augmented MPS (CAMPS): Clifford-augmented DMRG (CA-DMRG) of the ground state.
#
# The state is |Ψ> = C^† |φ> and the sweeps optimize φ with the Hamiltonian
# H_C = C H C^†. At each two-site update, after the eigensolver gives θ, the two-site
# Clifford gate U that lowers the entanglement of θ the most is applied:
# θ → U θ, H_C → U H_C U^† and C → U C. Only the two MPO tensors of the bond change,
# `W_j W_{j+1} → U W_j W_{j+1} U^†`, split again by SVD with the singular values shared
# equally; the bond of the MPO between them may change, the outer ones do not, so all the
# stored environments stay valid. When the largest bond dimension of the MPO grows beyond
# that of `MPO(os)` by more than `max(mpo_growth_abs, ⌈mpo_growth_rel D⌉)`, the MPO is
# rebuilt from the Pauli strings of `os` rotated through the circuit, which recalculates
# all the environments. It is rebuilt only if gates were added since it was last built:
# otherwise the rebuilt MPO would be the same.
#
# A gate is applied only if it lowers the entropy S at its bond by more than
# max(entanglement_tol, entanglement_rtol * S): gates with a marginal gain would lengthen
# the Pauli strings, and so the MPO, for nothing. The search pauses after a full sweep
# without gates, and resumes at the next level of `DMRGParams`.
#
#################################################################################

const _clifford_dmrg_options = (:criterion, :nscreen, :entanglement_tol, :entanglement_rtol,
                                :clifford_startdim,
                                :mpo_cutoff, :mpo_maxdim, :mpo_growth_abs, :mpo_growth_rel)

#################################################################################

# Solver of `clifford_dmrg` for `fullsweep!` (two-site updates of a `ProjMPO` only): the
# ground state of the two-site tensor by `eig_solver`, then, if `active`, the best Clifford
# gate on it, which is also applied to the MPO and added to `circuit`.
mutable struct _CliffordDMRGSolver{I <: Index}
    circuit::CliffordCircuit
    sites::Vector{I}
    names::Vector{String}
    gates::Vector{_CliffordMatrix}
    wleft::Vector{_CliffordMatrix}
    wright::Vector{_CliffordMatrix}
    criterion::String
    nscreen::Int
    entanglement_tol::Float64
    entanglement_rtol::Float64
    mpo_cutoff::Float64
    mpo_maxdim::Int
    active::Bool
    ngates::Int
end

#################################################################################

function (cs::_CliffordDMRGSolver)(sysenv::StateEnvs{ProjMPO}, phi::ITensor,
                                   time_step::Nothing;
                                   kwargs...)::Tuple{Union{Float64, ComplexF64}, ITensor}
    energy, phi = eig_solver(sysenv, phi, time_step; kwargs...)
    cs.active || return energy, phi

    psi = sysenv.psi
    P = sysenv.PH
    pos = P.lpos + 1
    s1, s2 = cs.sites[pos], cs.sites[pos+1]
    linds = [ii for ii in uniqueinds(psi[pos], psi[pos+1]) if ii != s1]
    rinds = [ii for ii in uniqueinds(psi[pos+1], psi[pos]) if ii != s2]
    best, ent_id, ent_best = _best_clifford(phi, s1, s2, linds, rinds, cs.wleft, cs.wright,
                                            cs.criterion, cs.nscreen)
    (best == 1 || ent_id - ent_best <= max(cs.entanglement_tol, cs.entanglement_rtol * ent_id)) &&
        return energy, phi

    G = _clifford_itensor(cs.gates[best], s1, s2)
    phi = noprime(G * phi)
    _clifford_rotate_mpo!(P.H, pos, G, cs.mpo_cutoff, cs.mpo_maxdim)
    push!(cs.circuit, pos => cs.names[best])
    cs.ngates += 1
    return energy, phi
end

#################################################################################

# Replaces the tensors `pos` and `pos + 1` of the MPO `H` by those of `G H G^†`, with `G` a
# gate on these two sites (indices `(s1', s2', s1, s2)`). The product of the two tensors is
# split by SVD, with the square root of the singular values on each side.
function _clifford_rotate_mpo!(H::MPO, pos::Int, G::ITensor, cutoff::Float64,
                               maxdim::Int)::Nothing
    link = commonind(H[pos], H[pos+1])
    linds = uniqueinds(H[pos], H[pos+1])
    W = H[pos] * H[pos+1]
    W = mapprime(prime(G) * W, 2 => 1)
    W = mapprime(W * replaceprime(dag(G), 1 => 2), 2 => 0)
    L, R, _ = factorize(W, linds;
                        which_decomp = "svd",
                        ortho = "none",
                        cutoff = cutoff,
                        maxdim = maxdim,
                        tags = tags(link))
    H[pos] = L
    H[pos+1] = R
    return nothing
end

#################################################################################

"""
    function clifford_dmrg(psi0::MPS, os::OpStrings, params::DMRGParams;
                           kwargs...)::Tuple{Union{Float64, ComplexF64}, MPS, CliffordCircuit}
    function clifford_dmrg(phi0::MPS, circuit::CliffordCircuit, os::OpStrings,
                           params::DMRGParams;
                           kwargs...)::Tuple{Union{Float64, ComplexF64}, MPS, CliffordCircuit}

Clifford-augmented DMRG (CA-DMRG, X. Qian et al.,
[Phys. Rev. Lett. 133, 190402 (2024)](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.133.190402)) of
the ground state of the Hamiltonian `os` (experimental). The ground state is written as
`|Ψ> = C^† |φ>`, with `φ` an MPS (the MPS part) and `C` a `CliffordCircuit`, and found by
two-site DMRG of `φ` with the Hamiltonian `H_C = C H C^†`. At each two-site update, after
the eigensolver, the two-site Clifford gate `U` that lowers the entanglement of the
two-site tensor the most is applied to it before the SVD, and `H_C` becomes `U H_C U^†` and
`C` becomes `U C`. The gates are chosen as in `clifford_disentangle` (20 classes of gates,
compared through the Gram matrix of the two-site tensor).

Only the two MPO tensors of the bond are rotated, so the environments are kept. The bond
dimension of the MPO grows with the gates; when its largest value exceeds that of
`MPO(os)`, `D`, by more than `max(mpo_growth_abs, ⌈mpo_growth_rel * D⌉)` after a sweep, the
MPO is rebuilt from the Pauli strings of `os` rotated through the circuit (see
`clifford_rotate`), and all the environments are recalculated. It is rebuilt only if gates
were added since it was last built; once the exact rotated MPO itself exceeds the limit,
every sweep that adds gates rebuilds it.

The second form continues from the state `|Ψ> = C^† |φ_0>`: the Hamiltonian is rotated
through the given `circuit` first, and the new gates are appended to a copy of it.

Only the ground state: no penalty states. Excited states are found by the usual DMRG with
the rotated Hamiltonian and the ground state as penalty state, in the same frame (see the
example). Once the gates no longer change (the search pauses), `φ` can also be converged
further with one-site DMRG (`dmrg1`) of the rotated Hamiltonian at a fixed circuit, which
is cheaper than the two-site sweeps (see the example). Expectation values of `|Ψ>` are
given by `measure(circuit, phi, ...)`, and operators are applied to it by
`apply(op, circuit, phi)`.

Works with `"S=1/2"` and `"Qubit"` sites, without QNs or conserving Sz (`conserve_sz`, or
`conserve_number` for `"Qubit"`) or only its parity (`conserve_szparity`, or
`conserve_parity`).

**Warning: with QNs, the gain is smaller.** Only the gates that conserve the QNs are tried:
4 of the 20 classes when Sz is conserved, 12 when its parity is (see `clifford_disentangle`).
In tests, no Sz-conserving gate was applied in Heisenberg chains, so CA-DMRG with Sz
conserved was plain DMRG; the parity-conserving gates helped in some models and not in
others. Compare with a run without QNs, and with plain DMRG with QNs, before relying on it.

#### Arguments:
 - `psi0::MPS`: The initial state (with an empty circuit).
 - `phi0::MPS`, `circuit::CliffordCircuit`: The initial state `C^† |φ_0>`. Not changed.
 - `os::OpStrings`: The Hamiltonian, in the original frame.
 - `params::DMRGParams`: The sweeps, as in `dmrg2`.

#### Named arguments and their default values:
 - `criterion::String = "screened_entropy"`, `nscreen::Int = 4`: The entanglement that the
   gates lower, as in `clifford_disentangle`.
 - `entanglement_tol::Float64 = 1e5 * Float64_threshold()`,
   `entanglement_rtol::Float64 = 0.005`: A gate is applied only if it lowers the
   entropy `S` of `criterion` at its bond by more than `max(entanglement_tol,
   entanglement_rtol * S)`. Gates with a marginal gain lengthen the Pauli strings of `H_C`,
   and so enlarge its MPO and slow down the eigensolver, for little gain in the
   truncation.
 - `clifford_startdim::Int = 0`: The gates are searched from the first sweep that starts
   with a largest bond dimension of `φ` of at least `clifford_startdim`. With the default
   `0`, from the first sweep. After a full sweep that applies no gate, the search pauses
   until the next level of `params` (whose `maxdim` usually allows new gates). Gates found in the first sweeps disentangle a
   poor approximation of the ground state (e.g. a random MPS, or a strongly truncated one):
   they fit that state, lengthen the Pauli strings of `H_C` and enlarge its MPO, and the
   later sweeps only add gates to them. Starting at a moderate bond dimension costs a few
   cheap sweeps without gates and gives better gates.
 - `mpo_cutoff::Float64 = Float64_threshold()`, `mpo_maxdim::Int = typemax(Int)`: Cutoff
   and maximum bond dimension of the SVDs of the MPO (in the rotation of its tensors and
   when it is built). A finite `mpo_maxdim` makes `H_C`, and the energy, approximate.
 - `mpo_growth_abs::Int = 8`, `mpo_growth_rel::Float64 = 0.2`: The MPO is rebuilt after a
   sweep when its largest bond dimension exceeds `D + max(mpo_growth_abs,
   ⌈mpo_growth_rel * D⌉)`, with `D` that of `MPO(os)` (also with a given `circuit`), and
   gates were added since it was last built.
 - `outputlevel::Int = 1`: `0` prints nothing, `1` prints after every sweep (as `dmrg2`,
   followed by the state of the search, `on`, `off` before `clifford_startdim` or `paused`,
   the number of gates and the bond dimension of the MPO), `2` after every update.
 - `energy_err_goal`, `normalize`, `mindim`, `svd_alg` and the options of the solver, as in
   `dmrg2`. `maxdim`, `cutoff` and `noise` are given in `params`. `entropy_err_goal` is not
   accepted: the gates lower the entropy from sweep to sweep.

#### Return values:
 - `::Union{Float64, ComplexF64}`: The energy.
 - `::MPS`: The MPS part `φ`.
 - `::CliffordCircuit`: The circuit `C`.

All the gates are used, including those with complex entries: if one is applied, `H_C` and
`φ` become complex.

#### Example:
    sites = siteinds("S=1/2", N)
    params = DMRGParams(; maxdim = [16, 32, 64], nsweeps = [5, 5, 10],
                        cutoff = 1e-12, noise = 1e-3, noisedecay = 2,
                        disable_noise_after = 3)
    E0, phi0, C = clifford_dmrg(random_mps(sites), os, params; clifford_startdim = 32)
    sz = measure(Float64, C, phi0, "Sz")

    # converge further at the fixed circuit with one-site sweeps (cheaper)
    HC = clifford_rotate(C, os, sites)
    E0, phi0 = dmrg1(phi0, HC, DMRGParams(; maxdim = [64], nsweeps = [4], cutoff = 1e-12))

    # the first excited state, in the same frame
    E1, phi1 = dmrg2(random_mps(sites), HC, [phi0], params; weight = 10.0)
"""
clifford_dmrg(psi0::MPS, os::OpStrings, params::DMRGParams; kwargs...) =
    clifford_dmrg(psi0, CliffordCircuit(), os, params; kwargs...)

function clifford_dmrg(phi0::MPS, circuit::CliffordCircuit, os::OpStrings,
                       params::DMRGParams;
                       kwargs...)::Tuple{Union{Float64, ComplexF64}, MPS, CliffordCircuit}
    fname = "clifford_dmrg"
    _check_dmrg_params(params, fname)
    criterion::String = get(kwargs, :criterion, "screened_entropy")
    nscreen::Int = get(kwargs, :nscreen, 4)
    entanglement_tol::Float64 = get(kwargs, :entanglement_tol, 1e5 * Float64_threshold())
    entanglement_rtol::Float64 = get(kwargs, :entanglement_rtol, 0.005)
    clifford_startdim::Int = get(kwargs, :clifford_startdim, 0)
    mpo_cutoff::Float64 = get(kwargs, :mpo_cutoff, Float64_threshold())
    mpo_maxdim::Int = get(kwargs, :mpo_maxdim, typemax(Int))
    mpo_growth_abs::Int = get(kwargs, :mpo_growth_abs, 8)
    mpo_growth_rel::Float64 = get(kwargs, :mpo_growth_rel, 0.2)
    outputlevel::Int = get(kwargs, :outputlevel, 1)
    enerrgoal = get(kwargs, :energy_err_goal, nothing)

    # The options of the sweeps: all but those of CA-DMRG
    swkwargs = (; _without_options(kwargs, _clifford_dmrg_options)...)
    # Before `_check_options`, whose message on `weight` refers to `StateEnvs`
    _reject_options(fname, swkwargs, (:weight,),
                    "needs penalty states (CA-DMRG is for the ground state only)")
    _check_options(fname, eig_solver, swkwargs)
    for key in (:maxdim, :cutoff, :noise)
        haskey(swkwargs, key) &&
            error("`$fname()`: `$key` must be given in `DMRGParams`, not as an option !!")
    end
    _reject_options(fname, swkwargs, (:entropy_err_goal,),
                    "is not accepted: the gates lower the entropy from sweep to sweep")
    _reject_options(fname, swkwargs, _dynamic_options, "is an option of the dynamic sweeps only")
    _reject_options(fname, swkwargs, _gse_options,
                    "is an option of `krylov_extend!`, which `clifford_dmrg` does not call")

    !(criterion in ("renyi2", "entropy", "screened_entropy")) &&
        error("`$fname()`: `criterion` must be \"renyi2\", \"entropy\" or \"screened_entropy\" !!")
    nscreen < 1 && error("`$fname()`: `nscreen` must be at least 1 !!")
    (entanglement_tol < 0.0 || entanglement_rtol < 0.0) &&
        error("`$fname()`: `entanglement_tol` and `entanglement_rtol` must not be negative !!")
    (mpo_growth_abs < 0 || mpo_growth_rel < 0.0) &&
        error("`$fname()`: `mpo_growth_abs` and `mpo_growth_rel` must not be negative !!")
    N = length(phi0)
    N < 2 && error("`$fname()`: The MPS must have at least two sites !!")
    sites = siteinds(phi0)
    mode = _clifford_check_sites(sites, fname)
    any(bond -> bond >= N, circuit.bonds) &&
        error("`$fname()`: A gate of the circuit does not fit in $N sites !!")

    # The MPO of `os` sets the reference bond dimension, also with a given circuit
    H = MPO(os, sites; cutoff = mpo_cutoff, maxdim = mpo_maxdim)
    mpo_limit = maxlinkdim(H) + max(mpo_growth_abs, ceil(Int, mpo_growth_rel * maxlinkdim(H)))
    !isempty(circuit) &&
        (H = MPO(_clifford_rotate_opstrings(circuit, os, sites, fname), sites;
                 cutoff = mpo_cutoff, maxdim = mpo_maxdim))
    sysenv = StateEnvs(phi0, H)
    # Number of gates of the circuit when the MPO was last built
    nbuilt = length(circuit)

    gates = _clifford_classes(mode)
    cs = _CliffordDMRGSolver(copy(circuit), sites, collect(String, _clifford_class_table(mode)),
                             gates,
                             _CliffordMatrix[_clifford_reduction(G, 1) for G in gates],
                             _CliffordMatrix[_clifford_reduction(G, 2) for G in gates],
                             criterion, nscreen, entanglement_tol, entanglement_rtol,
                             mpo_cutoff, mpo_maxdim, false, 0)
    started = false
    swdata = SweepData()

    for ii = 1 : length(params.nsweeps)
        maxdim = params.maxdim[ii]
        cutoff = params.cutoff[ii]
        noise = params.noise[ii]
        noisedecay = params.noisedecay[ii]
        disable_noise_after = params.disable_noise_after[ii]
        # The search resumes at each level
        paused = false

        if outputlevel > 0
            @printf("-----------------------------------------------------------------------------------\n")
            @printf("CA-DMRG level=%d => maxdim=%d, nsweeps=%d, cutoff=%0.2E\n",
                     ii, maxdim, params.nsweeps[ii], cutoff)
            @printf("CA-DMRG level=%d => noise=%0.2E, noisedecay=%0.3f, disable_noise_after=%d\n",
                    ii, noise, noisedecay, disable_noise_after)
            @printf("-----------------------------------------------------------------------------------\n")
            flush(stdout)
        end

        quiet_sweeps = 0
        for jj = 1 : params.nsweeps[ii]
            quiet_sweeps = noise < 100 * Float64_threshold() ? quiet_sweeps + 1 : 0
            started = started || maxlinkdim(sysenv.psi) >= clifford_startdim
            cs.active = started && !paused
            cs.ngates = 0
            enerr, _ = fullsweep!(sysenv, cs, 2, swdata;
                                  maxdim = maxdim,
                                  cutoff = cutoff,
                                  noise = noise,
                                  swkwargs...)

            cs.active && cs.ngates == 0 && (paused = true)
            mpo_dim = maxlinkdim(sysenv.PH.H)
            # Without new gates, the rebuilt MPO would be the same
            rebuilt = mpo_dim > mpo_limit && length(cs.circuit) > nbuilt
            if rebuilt
                H = MPO(_clifford_rotate_opstrings(cs.circuit, os, sites, fname), sites;
                        cutoff = mpo_cutoff, maxdim = mpo_maxdim)
                updateH!(sysenv, H)
                nbuilt = length(cs.circuit)
            end

            if outputlevel > 0
                println("At sweep $(swdata.sweepcount) => ",
                        "Clifford=$(!started ? "off" : cs.active ? "on" : "paused"), ",
                        "Gates=$(cs.ngates), ",
                        "TotalGates=$(length(cs.circuit)), ",
                        "MPOMaxLinkDim=$mpo_dim (limit $mpo_limit)",
                        rebuilt ? ", MPO rebuilt: MPOMaxLinkDim=$(maxlinkdim(H))" : "")
                println("-----------------------------------------------------------------------------------")
                flush(stdout)
            end

            if quiet_sweeps >= 2 && !isnothing(enerrgoal) && abs(enerr) < abs(enerrgoal)
                if outputlevel > 0
                    @printf("-----------------------------------------------------------------------------------\n")
                    @printf("Error goal for maxdim=%d met at sweep %d \n",
                            params.maxdim[ii], swdata.sweepcount)
                    if ii != length(params.nsweeps)
                        @printf("Continuing with maxdim=%d \n", params.maxdim[ii+1])
                    else
                        @printf("CA-DMRG Finished !! \n")
                    end
                    @printf("-----------------------------------------------------------------------------------\n")
                    flush(stdout)
                end
                break
            end

            if jj == disable_noise_after
                if outputlevel > 0
                    @printf("-----------------------------------------------------------------------------------\n")
                    @printf("Disabling noise after %d sweeps. Last noise level = %0.2E\n",
                            swdata.sweepcount, noise)
                    @printf("-----------------------------------------------------------------------------------\n")
                    flush(stdout)
                end
                noise = 0.0
            end
            noise /= noisedecay
            noise < 100 * Float64_threshold() && (noise = 0.0)
        end
    end
    return swdata.energy[end], sysenv.psi, cs.circuit
end

#################################################################################
