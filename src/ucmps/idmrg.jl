#################################################################################
#
# iDMRG on a unit-cell MPS (McCulloch, arXiv:0804.2509): DMRG sweeps over the cell of an
# infinite MPS whose environments
# start from the fixed points of `UnitCellEnvs` and are moved across the cell by transfers, so
# that every sweep adds one cell to each side of the system. The layers and the options are
# those of the finite DMRG: `update_position!`, `fullsweep!`, `idmrg!`, `idmrg1`, `idmrg2`.
#
# During the sweeps the state of `sysenv` has a moving centre: the bond tensor `C` of one bond,
# `AL` left of it and `AR` right of it (in every cell). The two-site update of the bond between
# two cells starts from a state guessed with the inverse of `C` (McCulloch);
# after the bond between two cells changes, the tensor on the other side of the cell is made
# consistent with it, also with the inverse of `C`.
# At the end, `idmrg!` brings the state to the mixed canonical form and computes the
# environments again as fixed points.
#
#################################################################################

# The final step of `idmrg!` (`regauge_alg`): the last right-canonical tensor of the cell as
# made in the sweeps (with the inverse of `C`), or from the regauge of VUMPS
const _idmrg_regauge_algs = ("inverse", "qr", "polar")

# The defaults of `eig_solver` in iDMRG (the finite DMRG has 5 and 2): the guesses are
# predictions, poor far from the fixed point (from a random state, nearly orthogonal to the
# result); a local solve that keeps much of a poor guess makes the next guess worse, and the
# sweeps diverge (finite DMRG is safe: its guess is the current state, so any Krylov step
# lowers the energy). With 5 vectors, the cell left by the sweeps is also less consistent at
# large bond dimensions (the final state can be wrong).
const _idmrg_solver_krylovdim = 10
const _idmrg_solver_maxiter = 2

#################################################################################

# The tags of the link of bond `b` (`0`: the bond between cells 0 and 1)
_bond_tags(b::Int, L::Int)::String = b == 0 ? "Link,c=0,l=$L" : "Link,c=1,l=$b"

# The site index of site `n` of the chain
_site_index(psi::UnitCellMPS, n::Int)::Index =
    _translate_cell(psi.sites[mod1(n, length(psi))], fld1(n, length(psi)) - 1)

#################################################################################

# The pseudo-inverse of the bond tensor `C` with the left link `a` (as `C` holds it): it holds
# the links of `C` with the reversed arrows, so that `AC * Cinv` (`AC` holding the right link
# of `C`) and `Cinv * AC` (`AC` holding the left link) remove `C` (`AC C^-1` and `C^-1 AC`).
# Singular values below `1e-10` times the largest are left out.
function _bond_inverse(C::ITensor, a::Index)::ITensor
    U, S, V = svd(C, a)
    i, j = inds(S)
    s = [S[i => k, j => k] for k = 1 : dim(i)]
    smin = 1e-10 * maximum(abs, s)
    Sinv = denseblocks(dag(S))
    ii, jj = inds(Sinv)
    for k = 1 : dim(i)
        Sinv[ii => k, jj => k] = abs(s[k]) > smin ? inv(s[k]) : 0
    end
    return dag(V) * Sinv * dag(U)
end

#################################################################################

# `AL[n]` from `AR[n]` (`AL[n] = C[n-1] AR[n] C[n]^-1`) and `AR[n]` from `AL[n]` (`AR[n] =
# C[n-1]^-1 AL[n] C[n]`), with the inverse of the bond tensors: the
# guesses at the bond between two cells, and the tensors on the other side of the cell made
# consistent with that bond after it changed
function _left_from_right!(psi::UnitCellMPS, n::Int)::Nothing
    psi.AL[n] = (psi.C[n - 1] * psi.AR[n]) *
                _bond_inverse(psi.C[n], commonind(psi.C[n], psi.AL[n]))
    return nothing
end

function _right_from_left!(psi::UnitCellMPS, n::Int)::Nothing
    psi.AR[n] = _bond_inverse(psi.C[n - 1], commonind(psi.C[n - 1], psi.AL[n - 1])) *
                (psi.AL[n] * psi.C[n])
    return nothing
end

#################################################################################

# The solver of an environment sweep (`fullsweep!` with `optimize = false`): the guess is kept
_keep_guess(heff, phi0::ITensor, time_step::Nothing; kwargs...) = (NaN, phi0)

#################################################################################

# The noise term of the tensor `phi` of the sites `first : last`, as ITensors' `noiseterm` of a
# finite MPS: the left (`ortho = "left"`) or right environment with the MPO tensor of its site
# applied to `phi`, a perturbation of the reduced density matrix of the bond to be cut
function _idmrg_noiseterm(sysenv::UnitCellEnvs, first::Int, last::Int, phi::ITensor,
                          ortho::String)::ITensor
    nt = ortho == "left" ? (sysenv.GL[first - 1] * sysenv.H.W[first]) * phi :
                           phi * (sysenv.H.W[last] * sysenv.GR[last])
    return nt * dag(noprime(nt))
end

#################################################################################

# `phi` split after the indices `linds` and truncated (as the finite code: an SVD, or with a
# noise term `drho` the eigendecomposition of the perturbed reduced density matrix): `L`, `R`,
# with `L` left-canonical (`ortho = "left"`) or `R` right-canonical (`"right"`), and the new
# link held `In` by `L`
function _idmrg_decompose(phi::ITensor, linds, ortho::String, ltags::String,
                          drho::Union{Nothing, ITensor}; maxdim::Int, mindim::Int,
                          cutoff::Float64, svd_alg::String)
    L, R, spec = isnothing(drho) ?
        factorize(phi, linds...; ortho, which_decomp = "svd", maxdim, mindim, cutoff,
                  tags = ltags, svd_alg) :
        factorize(phi, linds...; ortho, which_decomp = "eigen", eigen_perturbation = drho,
                  maxdim, mindim, cutoff, tags = ltags)
    L, R = _arrow_left_in(L, R)
    return L, R, spec
end

#################################################################################

"""
    function update_position!(sysenv::UnitCellEnvs, solver, pos::Int, nsite::Int,
                              ortho::String; kwargs...)

The iDMRG update of `sysenv` at site `pos` (`nsite = 1`) or at the bond right of site `pos`
(`nsite = 2`; `pos = L`: the bond between two cells), sweeping to the right (`ortho =
"left"`) or to the left (`"right"`), as `update_position!` of a finite MPS: the effective
problem is solved with `solver`, the result split with the truncation (and the noise), and
the environment moved across the site(s). The centre must be where `fullsweep!` puts it: at
the bond left of the site or bond with `"left"`, right of it with `"right"` (the bond tensor
of bond 1 for the bond between two cells). The cell must have at least 2 sites.

#### Arguments:
 - `sysenv::UnitCellEnvs`: The state and its environments. Modified.
 - `solver`: Solver for the update: `eig_solver`, or a user-defined solver called as
   `solver(heff, phi0, nothing; kwargs...)`, where `heff` applies the effective Hamiltonian.
 - `pos::Int`: The site (`nsite = 1`) or the bond (`nsite = 2`), in `1 : L`.
 - `nsite::Int`: `1` or `2`.
 - `ortho::String`: `"left"` or `"right"`.

#### Named arguments and their default values:
 - `normalize::Bool = true`: Whether to normalize after the update.
 - `maxdim::Int = typemax(Int)`, `mindim::Int = 1`, `cutoff::Float64 = Float64_threshold()`:
   Truncation of the SVD.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.
 - `noise::Float64 = 0.0`: Strength of the noise, a perturbation of the reduced density
   matrix of each truncation (as the finite DMRG).
 - The options of the solver, as for a finite MPS (`ishermitian`, `solver_tol`, ...), except
   two defaults of `eig_solver`: `solver_krylovdim::Int = 10` and `solver_maxiter::Int = 2`
   (5 and 2 in the finite DMRG). The guesses of iDMRG are poor far from convergence (from a
   random state, nearly orthogonal to the result), and with too few Krylov vectors the sweeps
   can diverge.

#### Return values:
 - `::Union{Float64, ComplexF64}`: The eigenvalue of the effective problem (it grows with
   the system).
 - `::Float64`: Truncation error.
 - `::Vector{Float64}`: Eigenvalues of the reduced density matrix at the bond.

#### Example:
    # a two-site sweep over a cell of L sites, as fullsweep! does
    for p = 1 : L
        update_position!(sysenv, eig_solver, p, 2, "left"; maxdim = 64, cutoff = 1e-12)
    end
    for p in [L - 1 : -1 : 1; L]
        update_position!(sysenv, eig_solver, p, 2, "right"; maxdim = 64, cutoff = 1e-12)
    end
"""
function update_position!(sysenv::UnitCellEnvs, solver, pos::Int, nsite::Int, ortho::String;
                          kwargs...)::Tuple{Union{Float64, ComplexF64}, Float64,
                                            Vector{Float64}}
    fname = "update_position!"
    _check_options(fname, solver, kwargs, _idmrg_update_options; pairing = false)
    _check_cell_size(fname, sysenv.psi)
    L = length(sysenv.psi)
    1 <= pos <= L || error("`$fname()`: `pos` must be in 1 : $L !!")
    nsite in (1, 2) || error("`$fname()`: `nsite` must be 1 or 2 !!")
    ortho in ("left", "right") || error("`$fname()`: `ortho` must be \"left\" or \"right\" !!")
    normalize::Bool = get(kwargs, :normalize, true)
    maxdim::Int = get(kwargs, :maxdim, typemax(Int))
    mindim::Int = get(kwargs, :mindim, 1)
    cutoff::Float64 = get(kwargs, :cutoff, Float64_threshold())
    svd_alg::String = get(kwargs, :svd_alg, "divide_and_conquer")
    noise::Float64 = get(kwargs, :noise, 0.0)
    _noiseless(noise) && (noise = 0.0)
    trunc = (; maxdim, mindim, cutoff, svd_alg)
    solverkwargs = solver == eig_solver ?
        (; solver_krylovdim = _idmrg_solver_krylovdim, solver_maxiter = _idmrg_solver_maxiter,
         kwargs...) : kwargs
    update! = nsite == 1 ? _idmrg_one_site! : _idmrg_two_site!
    ret = update!(sysenv, solver, pos, ortho, normalize, noise, trunc; solverkwargs...)
    # A sweep ends with the last update of its half sweep to the left (`fullsweep!`)
    sysenv.midsweep = !(ortho == "right" && pos == (nsite == 1 ? 1 : L))
    return ret
end

#################################################################################

# The one-site update at site `pos`; the centre moves to the next bond. With noise, the
# reduced density matrix and its noise term are those of `AC` alone (as the two-site ones of
# the finite code when the next tensor is an isometry).
function _idmrg_one_site!(sysenv::UnitCellEnvs, solver, pos::Int, ortho::String,
                          normalize::Bool, noise::Float64, trunc::NamedTuple; kwargs...)
    psi, H = sysenv.psi, sysenv.H
    L = length(psi)
    left = ortho == "left"
    AC0 = left ? psi.C[pos - 1] * psi.AR[pos] : psi.AL[pos] * psi.C[pos]
    energy, AC = solver(_heff_ac(sysenv, pos), AC0, nothing; kwargs...)
    normalize && (AC /= norm(AC))
    drho = noise == 0 ? nothing : noise * _idmrg_noiseterm(sysenv, pos, pos, AC, ortho)
    l = commonind(AC, psi.AL[pos - 1])
    if left
        AL, C, spec = _idmrg_decompose(AC, (l, psi.sites[pos]), ortho, _bond_tags(pos, L),
                                       drho; trunc...)
        normalize && (C /= norm(C))
        psi.AL[pos] = AL
        psi.C[pos] = C
        pos == L && _left_from_right!(psi, 1)
        sysenv.GL[pos] = _env_site(sysenv.GL[pos - 1], AL, H.W[pos])
        sysenv.ageL[mod1(pos, L)] = sysenv.ageL[mod1(pos - 1, L)] + 1
    else
        C, AR, spec = _idmrg_decompose(AC, (l,), ortho, _bond_tags(pos - 1, L), drho; trunc...)
        normalize && (C /= norm(C))
        psi.AR[pos] = AR
        psi.C[pos - 1] = C
        pos == 1 && _right_from_left!(psi, L)
        sysenv.GR[pos - 1] = _env_site(sysenv.GR[pos], AR, H.W[pos])
        sysenv.ageR[mod1(pos - 1, L)] = sysenv.ageR[mod1(pos, L)] + 1
    end
    return energy, spec.truncerr, spec.eigs
end

#################################################################################

# The two-site update at the bond right of site `pos` (`pos = L`: the bond between cells 0 and
# 1, sites `L` of cell 0 and 1 of cell 1); the centre stays at the bond
function _idmrg_two_site!(sysenv::UnitCellEnvs, solver, pos::Int, ortho::String,
                          normalize::Bool, noise::Float64, trunc::NamedTuple; kwargs...)
    psi, H = sysenv.psi, sysenv.H
    L = length(psi)
    edge = pos == L
    b = edge ? 0 : pos
    # The guess; at the bond between two cells, from the other side of the cell with the
    # inverse of `C` (McCulloch)
    if ortho == "left"
        if edge
            _left_from_right!(psi, L)
            phi0 = psi.AL[0] * (psi.AL[1] * psi.C[1])
        else
            phi0 = (psi.C[pos - 1] * psi.AR[pos]) * psi.AR[pos + 1]
        end
    else
        if edge
            _right_from_left!(psi, 1)
            phi0 = (psi.C[-1] * psi.AR[0]) * psi.AR[1]
        else
            phi0 = psi.AL[pos] * (psi.AL[pos + 1] * psi.C[pos + 1])
        end
    end
    energy, phi = solver(_heff_twosite(sysenv, b), phi0, nothing; kwargs...)
    normalize && (phi /= norm(phi))

    # `AL`, `C`, `AR` from one truncated SVD; with noise, the truncation (`_idmrg_decompose`),
    # then the centre split off without truncation
    lft = (commonind(phi, psi.AL[b - 1]), _site_index(psi, b))
    tg = _bond_tags(b, L)
    if noise == 0
        U, S, V, spec = svd(phi, lft; maxdim = trunc.maxdim, mindim = trunc.mindim,
                            cutoff = trunc.cutoff, alg = trunc.svd_alg, lefttags = tg,
                            righttags = tg)
        AL, S = _arrow_left_in(U, denseblocks(S))
        C, AR = _arrow_left_in(S, V)
    else
        drho = noise * _idmrg_noiseterm(sysenv, b, b + 1, phi, ortho)
        Lt, Rt, spec = _idmrg_decompose(phi, lft, ortho, tg, drho; trunc...)
        if ortho == "left"
            AL = Lt
            U, S, AR = svd(Rt, commonind(Lt, Rt); alg = trunc.svd_alg, lefttags = tg,
                           righttags = tg)
            C, AR = _arrow_left_in(U * denseblocks(S), AR)
        else
            AR = Rt
            AL, S, V = svd(Lt, lft; alg = trunc.svd_alg, lefttags = tg, righttags = tg)
            AL, C = _arrow_left_in(AL, denseblocks(S) * V)
        end
    end
    normalize && (C /= norm(C))
    psi.AL[b] = AL
    psi.C[b] = C
    psi.AR[b + 1] = AR
    edge && (ortho == "left" ? _left_from_right!(psi, 1) : _right_from_left!(psi, L))
    sysenv.GL[b] = _env_site(sysenv.GL[b - 1], AL, H.W[b])
    sysenv.GR[b] = _env_site(sysenv.GR[b + 1], AR, H.W[b + 1])
    sysenv.ageL[mod1(b, L)] = sysenv.ageL[mod1(b - 1, L)] + 1
    sysenv.ageR[mod1(b, L)] = sysenv.ageR[mod1(b + 1, L)] + 1
    return energy, spec.truncerr, spec.eigs
end

#################################################################################

"""
    function fullsweep!(sysenv::UnitCellEnvs, solver, nsite::Int, swdata::SweepData;
                        kwargs...)

One iDMRG sweep over the cell of `sysenv`, as `fullsweep!` of a finite MPS: from left to
right and back, with single-site (`nsite = 1`) or two-site (`nsite = 2`) updates
(`update_position!`); a two-site half sweep ends with the bond between two cells. Each sweep
adds one cell to each side of the system. The energy per site is the growth of the
eigenvalue at the same position, divided by the number of sites added (`NaN` for a one-site
sweep that starts from environments computed as fixed points);
it holds for whole sweeps (`update_position!` by hand in another order may change it). The
entropy is that of the bond between two cells. The data of the sweep are added to `swdata`.
The state is left in the form of the sweeps (`idmrg!` brings it back to the mixed canonical
form at the end): until then, `sysenv` serves only further sweeps.

With `optimize = false` it is an environment sweep: the same updates
without the solver, each keeping its guess (the current state, and at the bond between two
cells the guess from the other side of the cell), split again with the truncation; the
environments grow as in any sweep, and nothing is added to `swdata`.

#### Arguments:
 - `sysenv::UnitCellEnvs`: The state and its environments. Modified.
 - `solver`: Solver for the updates, as for `update_position!` (not used with
   `optimize = false`).
 - `nsite::Int`: `1` or `2`.
 - `swdata::SweepData`: The data of the sweeps. Modified (not with `optimize = false`).

#### Named arguments and their default values:
 - `optimize::Bool = true`: `false` for an environment sweep.
 - `outputlevel::Int = 1`: `0` prints nothing, `1` prints after every sweep, and `2` after
   every update.
 - The options of `update_position!`.

#### Return values:
 - `::NamedTuple`: `energy_change` and `entropy_change` since the previous sweep (`NaN` for
   the first one; for the energy, also for the second one-site sweep from fixed-point
   environments; both `NaN` for an environment sweep).
"""
function fullsweep!(sysenv::UnitCellEnvs, solver, nsite::Int, swdata::SweepData;
                    kwargs...)::NamedTuple{(:energy_change, :entropy_change)}
    fname = "fullsweep!"
    _check_options(fname, solver, kwargs, _idmrg_sweep_options; pairing = false)
    _check_cell_size(fname, sysenv.psi)
    nsite in (1, 2) || error("`$fname()`: `nsite` must be 1 or 2 !!")
    _check_between_sweeps(fname, sysenv)
    optimize::Bool = get(kwargs, :optimize, true)
    outputlevel::Int = get(kwargs, :outputlevel, 1)
    noise::Float64 = get(kwargs, :noise, 0.0)
    updkwargs = _without_options(kwargs, (:outputlevel, :optimize))
    ishermitian::Bool = get(kwargs, :ishermitian, true)
    optimize || (solver = _keep_guess)
    psi = sysenv.psi
    L = length(psi)
    sweep = swdata.sweepcount + 1
    # The first one-site update uses the right environment of bond 1, the last one that grown
    # from bond `L`: they are on the same chain unless the first is a fixed point (the fixed
    # points subtract the energy at every bond)
    fresh = nsite == 1 && sysenv.ageR[1] == 0

    # The updates of the half sweeps; the energies of two of them, at the same position, give
    # the energy per site: the first and the last (one-site), the two at the bond between
    # cells (two-site)
    if nsite == 1
        updates = [[(p, "left") for p = 1 : L]; [(p, "right") for p = L : -1 : 1]]
        refs = (1, 2L)
    else
        updates = [[(p, "left") for p = 1 : L]; [(p, "right") for p = L - 1 : -1 : 1];
                   [(L, "right")]]
        refs = (L, 2L)
    end
    # The number of sites of the system of an update
    function nsites(p::Int)::Int
        nsite == 1 && return sysenv.ageL[mod1(p - 1, L)] + 1 + sysenv.ageR[mod1(p, L)]
        b = p == L ? 0 : p
        return sysenv.ageL[mod1(b - 1, L)] + 2 + sysenv.ageR[mod1(b + 1, L)]
    end

    maxtruncerr = 0.0
    lasteigs = Vector{Vector{Float64}}(undef, L)
    Es = Union{Float64, ComplexF64}[]
    Ns = Int[]
    outputlevel > 1 && println(_heavy_rule)
    sw_time = @elapsed for (kk, (p, o)) in enumerate(updates)
        N = nsites(p)
        energy, err, eigs = update_position!(sysenv, solver, p, nsite, o; updkwargs...)
        if kk in refs
            push!(Es, ishermitian ? real(energy) : energy)
            push!(Ns, N)
        end
        maxtruncerr = max(maxtruncerr, err)
        # the bonds of the half sweep to the left: L, the bond between cells
        o == "right" && (lasteigs[nsite == 1 ? mod1(p - 1, L) : p] = eigs)
        if outputlevel > 1
            println("At $o sweep $sweep $(nsite == 1 ? "site" : "bond") $p => ",
                    "E=$energy, Err=$(_sci(err))")
            flush(stdout)
        end
    end

    if !optimize
        if outputlevel > 0
            println("Environment sweep => MaxErr=$(_sci(maxtruncerr)), ",
                    "Time=$(round(sw_time, digits = 3))")
            flush(stdout)
        end
        return (energy_change = NaN, entropy_change = NaN)
    end

    swdata.sweepcount = sweep
    push!(swdata.maxchi, maximum(ii -> max(dim(commonind(psi.AL[ii], psi.C[ii])),
                                           dim(commonind(psi.C[ii], psi.AR[ii + 1]))), 1 : L))
    push!(swdata.energy, fresh ? NaN : (Es[2] - Es[1]) / (Ns[2] - Ns[1]))
    p = lasteigs[L]
    push!(swdata.entropy, _entropy(p / sum(p)))
    push!(swdata.maxtruncerr, maxtruncerr)
    swdata.lasteigs = lasteigs
    enerr = sweep > 1 ? swdata.energy[end] - swdata.energy[end - 1] : NaN
    enterr = sweep > 1 ? swdata.entropy[end] - swdata.entropy[end - 1] : NaN

    if outputlevel > 0
        println(_rule)
        println("At sweep $sweep => E=$(swdata.energy[end]), S=$(swdata.entropy[end]), ",
                "MaxLinkDim=$(swdata.maxchi[end]), Noise=$(_sci(noise))")
        println("At sweep $sweep => ΔE=$(enerr), ΔS=$(enterr), ",
                "MaxErr=$(_sci(maxtruncerr)), Time=$(round(sw_time, digits = 3))")
        println(_rule)
        flush(stdout)
    end
    outputlevel > 1 && (println(_heavy_rule); flush(stdout))
    return (energy_change = enerr, entropy_change = enterr)
end

#################################################################################

# The distance of the cell of the sweeps from the canonical form: with
# `theta = C[n-1] AR[n]`, `theta theta'` against `C[n-1] C[n-1]'` on the left link and
# `theta' theta` against `C[n]' C[n]` on the right link of every site `n`
function _norm_error(psi::UnitCellMPS)::Float64
    err = 0.0
    for ii = 1 : length(psi)
        theta = psi.C[ii - 1] * psi.AR[ii]
        l = commonind(psi.C[ii - 1], psi.AL[ii - 1])
        r = commonind(psi.AR[ii], psi.C[ii])
        err += norm(_bond_rho(theta, l) - _bond_rho(psi.C[ii - 1], l))^2 +
               norm(_bond_rho(theta, r) - _bond_rho(psi.C[ii], r))^2
    end
    return sqrt(err)
end

#################################################################################

# The options of `idmrg!`, `idmrg1`, `idmrg2`, without those of `DMRGParams`
function _check_idmrg_options(fname::String, kwargs)::Nothing
    _check_schedule_options(fname, kwargs)
    _check_known_options(fname, kwargs, _idmrg_driver_options)
    return nothing
end

#################################################################################

# The end of the sweeps: the mixed canonical form from the right-canonical tensors of the last
# sweep, the environments as fixed points (the ages back to zero)
_idmrg_finish!(fname::String, sysenv::UnitCellEnvs; envs_tol::Float64,
               regauge_alg::String)::Nothing =
    _set_state!(sysenv, _swept_state(fname, sysenv; regauge_alg = regauge_alg);
                envs_tol = envs_tol)

#################################################################################

"""
    function idmrg!(sysenv::UnitCellEnvs, params::DMRGParams, nsite::Int; kwargs...)

Runs the iDMRG stages of `params` on `sysenv`, in place, with single-site (`nsite = 1`) or
two-site (`nsite = 2`) updates (`fullsweep!`), as `dmrg!` of a finite MPS. The environments
start from the fixed points of `sysenv` and grow by one cell on each side with every sweep.
At the end, the state is brought to the mixed canonical form and its environments are
computed again (`sysenv.energy` is then the exact energy per cell), so that the run can be
continued with `idmrg!`, `vumps!` or `truncate!`. Single-site updates grow the bonds only
while the noise is on. The cell must have at least 2 sites.

The convergence is checked after every `nsweeps_check` sweeps of a stage, on the changes per
sweep averaged since the previous check (or the start of the stage); after every check and
at the end of every stage, `num_env_sweeps` environment sweeps (`fullsweep!` with
`optimize = false`, the truncation of the stage) move the environments and split the state
again without optimizing it. At the end of the run, the cell of the last sweep is tested for
the canonical form (`norm_tol`, a warning only: no environment sweeps follow, since with no
optimizing sweep after them they can turn the cell into another, canonical state), and the
final state is built from its right-canonical tensors (the last of them made in the sweeps
with the inverse of the bond tensor on its left, or from the regauge of VUMPS:
`regauge_alg`) and brought to the mixed canonical form from the transfer matrix of the cell
(the gauge fixing of `mixed_gauge!` with its default tolerance `10 * Float64_threshold()`,
not an option here).

#### Arguments:
 - `sysenv::UnitCellEnvs`: The state and its environments. Modified.
 - `params::DMRGParams`: The stages of the sweeps.
 - `nsite::Int`: `1` for single-site updates, `2` for two-site updates.

#### Named arguments and their default values:
 - `normalize::Bool = true`: Whether to normalize after each update.
 - `mindim::Int = 1`: Minimum bond dimension of the truncations.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.
 - `outputlevel::Int = 1`: `0` prints nothing, `1` prints after every sweep, and `2` after
   every update.
 - `num_env_sweeps::Int = nsweeps_check ÷ 2`: Environment sweeps after every check and at
   the end of every stage; `0` for none. With a weaker solver than
   the default (`solver_krylovdim = 5`), those after the last stage may spoil the final state.
 - `norm_tol::Union{Nothing, Float64} = 1e-6`: Largest distance of the cell of the last sweep
   from the canonical form: with
   ``\\theta_n = C_{n-1} A_R^n``, the norm of ``\\theta_n \\theta_n^\\dagger - C_{n-1}
   C_{n-1}^\\dagger`` and of ``\\theta_n^\\dagger \\theta_n - C_n^\\dagger C_n`` over the
   sites; above it, a warning. The returned state is always in the mixed canonical form
   (built from that cell); a large norm error says only that it may differ from the state of
   the sweeps. `nothing`: no test.
 - `regauge_alg::String = "inverse"`: The last right-canonical tensor of the final state:
   `"inverse"`, as made in the sweeps, or `"qr"` or `"polar"`, the right
   isometry from the regauge of VUMPS (see `vumps_update_site`). `"inverse"` is the most
   accurate when the sweeps have converged; with it, unconverged sweeps can give a wrong
   final state, which the regauge can avoid.
 - `envs_tol::Float64 = 1e-12`: Tolerance of the environments computed at the end.
`maxdim`, `cutoff` and `noise` are set by `params`; giving them as named arguments is an
error.

#### Convergence criteria:
 - `nsweeps_check::Int = 10`: The convergence is checked after every `nsweeps_check` sweeps
   of a stage; a stage that ends between two checks has no check
   at its end.
 - `energy_err_goal::Union{Nothing, Float64} = nothing`: Ends the current stage when the
   energy per site changes by less than this per sweep, averaged over the sweeps since the
   previous check (or the start of the stage), all of the stage and without noise.
 - `entropy_err_goal::Union{Nothing, Float64} = nothing`: The same for the entropy of the
   bond between two cells.
When both are given, both conditions must hold.

#### Named arguments of the solver and their default values:
As for `dmrg!` of a finite MPS (`ishermitian`, `solver_tol`, ...), except two defaults of
`eig_solver`: `solver_krylovdim::Int = 10` and `solver_maxiter::Int = 2` (5 and 2 in the
finite DMRG), without which the sweeps from a random state can diverge (see
`update_position!`), and the final state at large bond dimensions can be wrong.

#### Return values:
 - `::SweepData`: The data of all sweeps (energies per site estimated from the sweeps).

#### Example:
    sysenv = UnitCellEnvs(psi0, H)
    params = DMRGParams(; maxdim = [16, 32, 64], nsweeps = [5, 5, 10], cutoff = 1e-12)
    swdata = idmrg!(sysenv, params, 2)
"""
function idmrg!(sysenv::UnitCellEnvs, params::DMRGParams, nsite::Int; kwargs...)::SweepData
    fname = "idmrg!"
    _check_dmrg_params(params, fname)
    _check_idmrg_options(fname, kwargs)
    _check_cell_size(fname, sysenv.psi)
    nsite in (1, 2) || error("`$fname()`: `nsite` must be 1 or 2 !!")
    outputlevel::Int = get(kwargs, :outputlevel, 1)
    envs_tol::Float64 = get(kwargs, :envs_tol, _default_envs_tol)
    regauge_alg::String = get(kwargs, :regauge_alg, "inverse")
    _check_regauge_alg(fname, regauge_alg, _idmrg_regauge_algs)
    enerrgoal = get(kwargs, :energy_err_goal, nothing)
    enterrgoal = get(kwargs, :entropy_err_goal, nothing)
    nsweeps_check::Int = get(kwargs, :nsweeps_check, 10)
    nsweeps_check >= 1 || error("`$fname()`: `nsweeps_check` must be at least 1 !!")
    num_env_sweeps::Int = get(kwargs, :num_env_sweeps, nsweeps_check ÷ 2)
    num_env_sweeps >= 0 || error("`$fname()`: `num_env_sweeps` must not be negative !!")
    norm_tol::Union{Nothing, Float64} = get(kwargs, :norm_tol, 1e-6)
    sweepkwargs = _without_options(kwargs, (:energy_err_goal, :entropy_err_goal,
                                            :nsweeps_check, :num_env_sweeps, :norm_tol,
                                            :envs_tol, :regauge_alg))
    L = length(sysenv.psi)

    swdata = SweepData()
    # Environment sweeps with the truncation of a stage (no noise)
    function envsweeps!(maxdim::Int, cutoff::Float64)::Nothing
        for _ = 1 : num_env_sweeps
            fullsweep!(sysenv, eig_solver, nsite, swdata; optimize = false, maxdim = maxdim,
                       cutoff = cutoff, sweepkwargs...)
        end
        return nothing
    end
    for ii = 1 : length(params.nsweeps)
        errGoalMet = false
        maxdim = params.maxdim[ii]
        cutoff = params.cutoff[ii]
        noise = params.noise[ii]

        # Single-site updates cannot grow the bonds without noise
        prevmaxdim = ii == 1 ? maxlinkdim(sysenv.psi) : params.maxdim[ii - 1]
        nsite == 1 && _warn_stage_growth(fname, params, ii, prevmaxdim)
        outputlevel > 0 && _print_stage("iDMRG", params, ii)

        # A check after every `nsweeps_check` sweeps of the stage, on the changes per sweep
        # averaged since the previous check (or the start of the stage); environment sweeps
        # after every check and at the end of the stage
        nsweeps = params.nsweeps[ii]
        Eref = isempty(swdata.energy) ? NaN : swdata.energy[end]
        Sref = isempty(swdata.entropy) ? NaN : swdata.entropy[end]
        quiet_sweeps = 0
        for jj = 1 : nsweeps
            quiet_sweeps = _noiseless(noise) ? quiet_sweeps + 1 : 0
            fullsweep!(sysenv, eig_solver, nsite, swdata; maxdim = maxdim, cutoff = cutoff,
                       noise = noise, sweepkwargs...)
            check = jj % nsweeps_check == 0
            (check || jj == nsweeps) && envsweeps!(maxdim, cutoff)
            if check
                enerr = (swdata.energy[end] - Eref) / nsweeps_check
                enterr = (swdata.entropy[end] - Sref) / nsweeps_check
                Eref, Sref = swdata.energy[end], swdata.entropy[end]
                errGoalMet = quiet_sweeps >= nsweeps_check &&
                             _goals_met(enerr, enterr, enerrgoal, enterrgoal)
            end

            if errGoalMet
                outputlevel > 0 && _print_goal_met("iDMRG", params, ii, swdata.sweepcount)
                break
            end
            noise = _next_noise(noise, params, ii, jj, swdata.sweepcount, outputlevel)
        end
    end

    # The cell of the last sweep in canonical form (`norm_tol`), only tested: no
    # environment sweeps here, which (no optimizing sweep after them) can turn the cell into
    # another, canonical state
    if !isnothing(norm_tol)
        err = _norm_error(sysenv.psi)
        err > norm_tol &&
            @warn "`$fname()`: Norm error $(round(err, sigdigits = 2)) of the cell of the " *
                  "last sweep > `norm_tol` = $norm_tol; the returned state, in canonical " *
                  "form, may differ from the state of the sweeps; may or may not be a problem."
    end

    _idmrg_finish!(fname, sysenv; envs_tol = envs_tol, regauge_alg = regauge_alg)
    _check_injective(fname, sysenv.psi; warn = true)
    if outputlevel > 0
        println(_rule)
        println("iDMRG final state => E=$(sysenv.energy / L), ",
                "MaxLinkDim=$(maxlinkdim(sysenv.psi))")
        println(_rule)
        flush(stdout)
    end
    return swdata
end

#################################################################################

# `idmrg1`, `idmrg2`
function _idmrg(fname::String, psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::DMRGParams,
                nsite::Int; kwargs...)::Tuple{Float64, UnitCellMPS{I}} where I <: Index
    _check_dmrg_params(params, fname)
    _check_idmrg_options(fname, kwargs)
    _check_cell_size(fname, psi0)
    sysenv = UnitCellEnvs(psi0, H; envs_tol = get(kwargs, :envs_tol, _default_envs_tol))
    idmrg!(sysenv, params, nsite; kwargs...)
    return sysenv.energy / length(sysenv.psi), getpsi(sysenv)
end

#################################################################################

"""
    function idmrg1(psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::DMRGParams;
                    kwargs...) where I <: Index

Single-site iDMRG (`idmrg!` with `nsite = 1`) from `psi0`, as `dmrg1` of a finite MPS. The
bonds grow only while the noise of `params` is on. The cell must have at least 2 sites.

#### Named arguments and their default values:
Those of `idmrg!`, with the same defaults.

#### Return values:
 - `::Float64`: The energy per site of the final state, computed exactly (real).
 - `::UnitCellMPS{I}`: The final state.

#### Example:
    params = DMRGParams(; maxdim = [16, 32], nsweeps = [10, 10], noise = [1e-4, 0.0])
    energy, psi = idmrg1(psi0, H, params)
"""
function idmrg1(psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::DMRGParams;
                kwargs...)::Tuple{Float64, UnitCellMPS{I}} where I <: Index
    return _idmrg("idmrg1", psi0, H, params, 1; kwargs...)
end

#################################################################################

"""
    function idmrg2(psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::DMRGParams;
                    kwargs...) where I <: Index

Two-site iDMRG (`idmrg!` with `nsite = 2`) from `psi0`, as `dmrg2` of a finite MPS. The cell
must have at least 2 sites.

#### Named arguments and their default values:
Those of `idmrg!`, with the same defaults.

#### Return values:
 - `::Float64`: The energy per site of the final state, computed exactly (real).
 - `::UnitCellMPS{I}`: The final state.

#### Example:
    params = DMRGParams(; maxdim = [16, 32, 64], nsweeps = [5, 5, 10], cutoff = 1e-12)
    energy, psi = idmrg2(psi0, H, params)
"""
function idmrg2(psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::DMRGParams;
                kwargs...)::Tuple{Float64, UnitCellMPS{I}} where I <: Index
    return _idmrg("idmrg2", psi0, H, params, 2; kwargs...)
end
