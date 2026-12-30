#################################################################################
#
# iDMRG on a unit-cell MPS (McCulloch, arXiv:0804.2509): DMRG sweeps over the cell of an
# infinite MPS. The environments start from the fixed points of `UnitCellEnvs` and are moved
# across the cell by transfers, so that every sweep adds one cell to each side of the system
# (two with two-site updates on a cell of two sites). The layers and the options are those of
# the finite DMRG: `update_position!`, `fullsweep!`, `idmrg!`, `idmrg1`, `idmrg2`.
#
# During the sweeps the state of `sysenv` has a moving center: the bond tensor `C` of one bond,
# `AL` left of it and `AR` right of it (in every cell). The two-site update of the bond between
# two cells starts from a state guessed with the inverse of `C` (McCulloch). After the bond
# between two cells changes, the tensor on the other side of the cell is made consistent with
# it, also with the inverse of `C`.
# At the end, `idmrg!` brings the state to the mixed canonical form and computes the
# environments again as fixed points.
#
#################################################################################

# The final step of `idmrg!` (`regauge_alg`): the last right-canonical tensor of the cell as
# made in the sweeps (with the inverse of `C`), or from the regauge of VUMPS
const _idmrg_regauge_algs = ("inverse", "qr", "polar")

# The defaults of `eig_solver` in iDMRG; the finite DMRG has 5 and 2. The guesses of iDMRG are
# predictions, poor far from the fixed point: from a random state, they are nearly orthogonal
# to the result. A local solve that keeps much of a poor guess makes the next guess worse, and
# the sweeps diverge. Finite DMRG is safe: its guess is the current state, so any Krylov step
# lowers the energy. With 5 vectors, the cell left by the sweeps is also less consistent at
# large bond dimensions, and the final state can be wrong.
const _idmrg_solver_krylovdim = 10
const _idmrg_solver_maxiter = 2

#################################################################################

# The tags of the link of bond `b` (`0`: the bond between cells 0 and 1)
_bond_tags(b::Int, L::Int)::String = b == 0 ? "Link,c=0,l=$L" : "Link,c=1,l=$b"

# The site index of site `n` of the chain
_site_index(psi::UnitCellMPS, n::Int)::Index =
    _translate_cell(psi.sites[mod1(n, length(psi))], fld1(n, length(psi)) - 1)

#################################################################################

# The pseudo-inverse of the bond tensor `C`, whose left link is `a` (as `C` holds it). It
# holds the links of `C` with the arrows reversed, so that it removes `C` on either side:
# `AC * Cinv` is `AC C^-1` when `AC` holds the right link of `C`, and `Cinv * AC` is
# `C^-1 AC` when `AC` holds the left link. Singular values below `1e-10` times the largest
# are left out.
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

# `AL[n] = C[n-1] AR[n] C[n]^-1` from `AR[n]`, and `AR[n] = C[n-1]^-1 AL[n] C[n]` from
# `AL[n]`, with the inverses of the bond tensors. They give the guesses at the bond between
# two cells, and they make the tensors on the other side of the cell consistent with that
# bond after it changed.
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
# finite MPS: a perturbation of the reduced density matrix of the bond to be cut. It is built
# from the left environment (`ortho = "left"`) or the right one, with the MPO tensor of its
# site, applied to `phi`.
function _idmrg_noiseterm(sysenv::UnitCellEnvs, first::Int, last::Int, phi::ITensor,
                          ortho::String)::ITensor
    nt = ortho == "left" ? (sysenv.GL[first - 1] * sysenv.H.W[first]) * phi :
                           phi * (sysenv.H.W[last] * sysenv.GR[last])
    return nt * dag(noprime(nt))
end

#################################################################################

# `phi` split after the indices `linds` into `L` and `R`, and truncated as in the finite code:
# by an SVD, or with a noise term `drho` by the eigendecomposition of the perturbed reduced
# density matrix. `L` is left-canonical for `ortho = "left"`, `R` right-canonical for
# `"right"`. `L` holds the new link `In`.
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

Updates one site (`nsite = 1`) or one bond (`nsite = 2`) of the state of `sysenv` with
`solver`, as one step of an iDMRG sweep in the direction `ortho`. Returns the eigenvalue of
the effective Hamiltonian, the truncation error and the spectrum at the bond. It is the
counterpart of `update_position!` for a finite MPS. The cell must have at least 2 sites.

The effective problem is solved with `solver`, and the result is split with the truncation
and any noise. Then the environments move by one site. With `nsite = 1`, the left
environment moves across the updated site for `ortho = "left"`, and the right one for
`"right"`. With `nsite = 2`, both move, each across the updated site on its side. The bond
right of site `L` is the bond between two cells.

Unlike for a finite MPS, the orthogonality center is not moved first: it must be where
`fullsweep!` leaves it. With `ortho = "left"`, it is on the bond left of the updated sites.
With `ortho = "right"`, it is on the bond right of them, which is bond 1 for the update of
the bond between two cells.

#### Arguments:
 - `sysenv::UnitCellEnvs`: Holds the state and its environments. Modified.
 - `solver`: Solver for the update: `eig_solver`, or a user-defined solver called as
   `solver(heff, phi0, nothing; kwargs...)`, where `heff` applies the effective Hamiltonian.
   Not `exp_solver`: iDMRG has no time step.
 - `pos::Int`: Position of the site (`nsite = 1`), or of the first site of the bond
   (`nsite = 2`), in `1 : L`.
 - `nsite::Int`: `1` for a single-site update, `2` for a two-site update.
 - `ortho::String`: Direction of the sweep: `"left"` for left-to-right, `"right"` for
   right-to-left.

#### Named arguments and their default values:
 - `normalize::Bool = true`: Whether to normalize after the update.
 - `maxdim::Int = typemax(Int)`: Maximum bond dimension after SVD truncation.
 - `mindim::Int = 1`: Minimum bond dimension after SVD truncation.
 - `cutoff::Float64 = Float64_threshold()`: Cutoff for SVD truncation.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.
 - `noise::Float64 = 0.0`: Strength of the noise, a perturbation of the reduced density
   matrix of the truncation.

#### Named arguments of the solver and their default values:
See [`eig_solver`](@ref). The defaults are those of the finite DMRG, except
`solver_krylovdim`.
 - `ishermitian::Bool = true`.
 - `solver_tol::Float64 = 1e-12`.
 - `solver_krylovdim::Int = 10` (`5` for a finite MPS): The guesses of iDMRG are poor far
   from convergence: from a random state, they are nearly orthogonal to the result. With
   too few Krylov vectors, the sweeps can then diverge.
 - `solver_maxiter::Int = 2`.
 - `solver_outputlevel::Int = 0`: See `verbosity` in KrylovKit.jl.
 - `solver_eager::Bool = false`.
 - `solver_check_convergence::Bool = false`: Whether to raise an error if the solver has
   not converged.
 - `solver_which_eigenvalue::Symbol = :SR`: Which eigenvalue to find: `:SR` for the
   smallest real part, `:LR` for the largest.

#### Return values:
 - `::Union{Float64, ComplexF64}`: The eigenvalue of the effective Hamiltonian, which grows
   with the system. It is complex if `ishermitian == false`.
 - `::Float64`: The truncation error.
 - `::Vector{Float64}`: The eigenvalues of the reduced density matrix that are kept at the
   bond, i.e., the squared singular values. With `noise`, they are those of the perturbed
   density matrix.

#### Example:
    # a two-site sweep over a cell of L sites, as fullsweep! does
    sysenv = UnitCellEnvs(psi0, H)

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
    # Checked before the options: a call with `exp_solver` usually brings `time_step`, which
    # would be reported as unknown
    solver == exp_solver &&
        error("`$fname()`: iDMRG cannot use `exp_solver`, which needs a time step !!")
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

# The single-site update at site `pos`; the center moves to the next bond. With noise, the
# reduced density matrix and its noise term are those of `AC` alone, as the two-site ones of
# the finite code are when the next tensor is an isometry.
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

# The two-site update at the bond right of site `pos`; the center stays at that bond. For
# `pos = L`, it is the bond between cells 0 and 1, with the sites `L` of cell 0 and 1 of
# cell 1.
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
    # then the center split off without truncation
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

Performs a full sweep (left-to-right and right-to-left) of iDMRG over the cell of `sysenv`
with `solver`, records it in `swdata`, and returns the changes of the energy per site and of
the entanglement entropy. It is the sweep of `idmrg!`, as `fullsweep!` of a finite MPS is
the sweep of `dmrg!`. The cell must have at least 2 sites.

The updates (`update_position!`) are single-site (`nsite = 1`) or two-site (`nsite = 2`).
Each two-site half sweep ends with the bond between two cells. Every sweep adds one cell to
each side of the system, or two cells with two-site updates on a cell of 2 sites.

`swdata` records the energy per site and the entropy of the bond between two cells. The
energy per site is the growth of the eigenvalue at the same position, divided by the number
of sites added. It is `NaN` for a single-site sweep that starts from environments computed
as fixed points. This estimate holds for whole sweeps: updates by hand (`update_position!`)
in another order may change it.

After the sweep, the state of `sysenv` is in the form of the sweeps, not in the mixed
canonical form, and its environments are not fixed points. Such a `sysenv` serves only
further sweeps, by `fullsweep!` or by `idmrg!`, which brings the state back to the mixed
canonical form at its end. The functions of VUMPS, `truncate!` and `subspace_expand!` raise
an error. `getpsi(sysenv)` returns the state in the mixed canonical form.

With `optimize = false`, it is an environment sweep: the same updates without the solver.
Each update keeps its guess and splits it again with the truncation. The guess is the
current state, and at the bond between two cells the guess from the other side of the cell.
The environments grow as in any sweep, and nothing is added to `swdata`.

#### Arguments:
 - `sysenv::UnitCellEnvs`: Holds the state and its environments. Modified.
 - `solver`: Solver for the updates: `eig_solver`, or a user-defined solver called as
   `solver(heff, phi0, nothing; kwargs...)`, where `heff` applies the effective Hamiltonian.
   Not `exp_solver`: iDMRG has no time step. Not used with `optimize = false`.
 - `nsite::Int`: `1` for single-site updates, `2` for two-site updates.
 - `swdata::SweepData`: The data of the sweeps. Updated (not with `optimize = false`).

#### Named arguments and their default values:
 - `optimize::Bool = true`: `false` for an environment sweep.
 - `normalize::Bool = true`: Whether to normalize after each update.
 - `maxdim::Int = typemax(Int)`: Maximum bond dimension after SVD truncation.
 - `mindim::Int = 1`: Minimum bond dimension after SVD truncation.
 - `cutoff::Float64 = Float64_threshold()`: Cutoff for SVD truncation.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.
 - `noise::Float64 = 0.0`: Strength of the noise, a perturbation of the reduced density
   matrix of each truncation.
 - `outputlevel::Int = 1`: `0` prints nothing, `1` prints after every sweep, and `2` after
   every update.

#### Named arguments of the solver and their default values:
See [`eig_solver`](@ref). The defaults are those of the finite DMRG, except
`solver_krylovdim`.
 - `ishermitian::Bool = true`.
 - `solver_tol::Float64 = 1e-12`.
 - `solver_krylovdim::Int = 10` (`5` for a finite MPS): With fewer Krylov vectors, the
   sweeps from a random state can diverge (see `update_position!`).
 - `solver_maxiter::Int = 2`.
 - `solver_outputlevel::Int = 0`: See `verbosity` in KrylovKit.jl.
 - `solver_eager::Bool = false`.
 - `solver_check_convergence::Bool = false`: Whether to raise an error if the solver has
   not converged.
 - `solver_which_eigenvalue::Symbol = :SR`: Which eigenvalue to find: `:SR` for the
   smallest real part, `:LR` for the largest.

#### Return values:
 - `::NamedTuple`: `(energy_change, entropy_change)`, which can be unpacked as
   `dE, dS = fullsweep!(...)`. `energy_change` is the change of the energy per site since
   the previous sweep, complex if `ishermitian == false`. `entropy_change` is the change of
   the entanglement entropy of the bond between two cells. Both are `NaN` for the first
   sweep recorded in `swdata` and after an environment sweep. `energy_change` is also `NaN`
   after the second single-site sweep from fixed-point environments.

#### Example:
    # twenty two-site sweeps by hand, as idmrg! does (without its environment sweeps),
    # then the state in the mixed canonical form
    sysenv = UnitCellEnvs(psi0, H)
    swdata = SweepData()

    for sweep = 1 : 20
        fullsweep!(sysenv, eig_solver, 2, swdata; maxdim = 64, cutoff = 1e-12)
    end

    psi = getpsi(sysenv)
"""
function fullsweep!(sysenv::UnitCellEnvs, solver, nsite::Int, swdata::SweepData;
                    kwargs...)::NamedTuple{(:energy_change, :entropy_change)}
    fname = "fullsweep!"
    optimize::Bool = get(kwargs, :optimize, true)
    # Checked before the options: a call with `exp_solver` usually brings `time_step`, which
    # would be reported as unknown. A sweep with `optimize = false` does not use the solver.
    optimize && solver == exp_solver &&
        error("`$fname()`: iDMRG cannot use `exp_solver`, which needs a time step !!")
    _check_options(fname, solver, kwargs, _idmrg_sweep_options; pairing = false)
    _check_cell_size(fname, sysenv.psi)
    nsite in (1, 2) || error("`$fname()`: `nsite` must be 1 or 2 !!")
    _check_between_sweeps(fname, sysenv)
    outputlevel::Int = get(kwargs, :outputlevel, 1)
    noise::Float64 = get(kwargs, :noise, 0.0)
    updkwargs = _without_options(kwargs, (:outputlevel, :optimize))
    ishermitian::Bool = get(kwargs, :ishermitian, true)
    optimize || (solver = _keep_guess)
    psi = sysenv.psi
    L = length(psi)
    sweep = swdata.sweepcount + 1
    # The first single-site update uses the right environment of bond 1, the last one the
    # environment grown from bond `L`: they are on the same chain unless the first is a fixed
    # point (the fixed points subtract the energy at every bond)
    fresh = nsite == 1 && sysenv.ageR[1] == 0

    # The updates of the half sweeps; the energies of two of them, at the same position, give
    # the energy per site: the first and the last (single-site), the two at the bond between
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
two-site (`nsite = 2`) updates, and returns the data of the sweeps, as `dmrg!` does for a
finite MPS. The cell must have at least 2 sites.

Single-site updates grow the bonds only while the noise is on. So with `nsite = 1`, a stage
that raises `maxdim` without noise prints a warning.

The environments start from those of `sysenv`: the fixed points, unless sweeps by hand have
grown them. Every sweep (`fullsweep!`) grows them by one cell on each side, or by two cells
with two-site updates on a cell of 2 sites.

After every convergence check and at the end of every stage, `num_env_sweeps` environment
sweeps (`fullsweep!` with `optimize = false`) move the environments without optimizing the
state. They split the state again with the truncation of the stage.

At the end of the run:
 1. The cell of the last sweep is tested for the canonical form (`norm_tol`). The test only
    warns. No more environment sweeps follow: without an optimizing sweep after them, they
    could turn the cell into another canonical state.
 2. The final state is built from the right-canonical tensors of the last sweep, the last
    of them made as `regauge_alg` sets. The gauge fixing of `mixed_gauge!` brings it to the
    mixed canonical form, with its default tolerance `10 * Float64_threshold()`, which is
    not an option here.
 3. Its environments are computed again as fixed points. So `sysenv.energy` is the exact
    energy per cell, and the run can be continued with `idmrg!`, `vumps!` or `truncate!`.
    A warning is given if the final state is not injective.

#### Arguments:
 - `sysenv::UnitCellEnvs`: Holds the state and its environments. Modified.
 - `params::DMRGParams`: The stages of the sweeps. They set `maxdim`, `cutoff` and `noise`,
   which cannot be given as named arguments.
 - `nsite::Int`: `1` for single-site updates, `2` for two-site updates.

#### Named arguments and their default values:
 - `normalize::Bool = true`: Whether to normalize after each update.
 - `mindim::Int = 1`: Minimum bond dimension after SVD truncation.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.
 - `outputlevel::Int = 1`: `0` prints nothing, `1` prints after every sweep, and `2` after
   every update.
 - `num_env_sweeps::Int = nsweeps_check ÷ 2`: Number of environment sweeps after every check
   and at the end of every stage. `0` means none. With a weaker solver than the default, e.g.,
   `solver_krylovdim = 5`, those after the last stage may spoil the final state.
 - `norm_tol::Union{Nothing, Float64} = 1e-6`: A warning is given if the cell of the last
   sweep is farther than this from the canonical form. `nothing` skips the test. The
   distance combines, over the sites, the norms of
   ``\\theta_n \\theta_n^\\dagger - C_{n-1} C_{n-1}^\\dagger`` and
   ``\\theta_n^\\dagger \\theta_n - C_n^\\dagger C_n``, with ``\\theta_n = C_{n-1} A_R^n``.
   The returned state is always in the mixed canonical form, built from that cell. A large
   distance says only that it may differ from the state of the sweeps.
 - `regauge_alg::String = "inverse"`: How the last right-canonical tensor of the final state
   is made:
   - `"inverse"`: As in the sweeps, with the inverse of the bond tensor on its left. It is
     the most accurate when the sweeps have converged, but unconverged sweeps can give a
     wrong final state.
   - `"qr"` or `"polar"`: The right isometry from the regauge of VUMPS (see
     `vumps_update_site`), which can avoid that.
 - `envs_tol::Float64 = 1e-12`: Tolerance of the linear solve of the environments computed
   at the end.

#### Convergence criteria:
The convergence is checked only after every `nsweeps_check` sweeps of a stage, unlike in the
finite `dmrg!`. A sweep counts as without noise if its noise is below
`100 * Float64_threshold()`.
 - `nsweeps_check::Int = 10`: Number of sweeps between two checks. A stage that ends
   between two checks has no check at its end.
 - `energy_err_goal::Union{Nothing, Float64} = nothing`: Ends the current stage at a check
   when the energy per site has changed by less than this per sweep. The change is averaged
   over the `nsweeps_check` sweeps since the previous check, or since the start of the
   stage, and all of these sweeps must be without noise. The first check of the first stage
   has no energy to compare with: it never ends the stage.
 - `entropy_err_goal::Union{Nothing, Float64} = nothing`: The same for the entanglement
   entropy of the bond between two cells. With both goals, both must be met.

#### Named arguments of the solver and their default values:
See [`eig_solver`](@ref). The defaults are those of the finite DMRG, except
`solver_krylovdim`.
 - `ishermitian::Bool = true`.
 - `solver_tol::Float64 = 1e-12`.
 - `solver_krylovdim::Int = 10` (`5` for a finite MPS): With fewer Krylov vectors, the
   sweeps from a random state can diverge (see `update_position!`), and the final state at
   large bond dimensions can be wrong.
 - `solver_maxiter::Int = 2`.
 - `solver_outputlevel::Int = 0`: See `verbosity` in KrylovKit.jl.
 - `solver_eager::Bool = false`.
 - `solver_check_convergence::Bool = false`: Whether to raise an error if the solver has
   not converged.
 - `solver_which_eigenvalue::Symbol = :SR`: Which eigenvalue to find: `:SR` for the
   smallest real part, `:LR` for the largest.

#### Return values:
 - `::SweepData`: The data of all sweeps (energies per site estimated from the sweeps).

#### Example:
    sysenv = UnitCellEnvs(psi0, H)

    params = DMRGParams(; maxdim = [16, 32, 64], nsweeps = [5, 5, 10], cutoff = 1e-12)
    swdata = idmrg!(sysenv, params, 2)

    energy = sysenv.energy / length(psi0)  # the exact energy per site
    psi = getpsi(sysenv)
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

Finds the ground state of the infinite Hamiltonian `H` by single-site iDMRG, starting from
`psi0`, and returns the energy per site and the state, as `dmrg1` does for a finite MPS. It
runs [`idmrg!`](@ref) with `nsite = 1`. The cell must have at least 2 sites.

Single-site updates are cheaper than two-site ones, but the bonds grow only while the noise
is on: a stage that raises `maxdim` needs noise.

#### Arguments:
 - `psi0::UnitCellMPS{I}`: The initial state (not changed).
 - `H::UnitCellMPO{I}`: The Hamiltonian.
 - `params::DMRGParams`: The stages of the sweeps. They set `maxdim`, `cutoff` and `noise`,
   which cannot be given as named arguments.

#### Named arguments and their default values:
Those of `idmrg!` (e.g., `outputlevel`, `energy_err_goal` and `nsweeps_check`), with the same
defaults. `envs_tol` is also the tolerance of the initial environments.

#### Return values:
 - `::Float64`: The energy per site of the optimized state, computed exactly (not estimated
   from the sweeps).
 - `::UnitCellMPS{I}`: The optimized state.

#### Example:
    # noise in every stage: single-site updates grow the bonds only with noise
    params = DMRGParams(; maxdim = [16, 32],
                        nsweeps = [10, 10],
                        cutoff = 1e-12,
                        noise = [1e-4, 1e-6],
                        noisedecay = 2.0,
                        disable_noise_after = [5, 5])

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

Finds the ground state of the infinite Hamiltonian `H` by two-site iDMRG, starting from
`psi0`, and returns the energy per site and the state, as `dmrg2` does for a finite MPS. It
runs [`idmrg!`](@ref) with `nsite = 2`. The cell must have at least 2 sites.

#### Arguments:
 - `psi0::UnitCellMPS{I}`: The initial state (not changed).
 - `H::UnitCellMPO{I}`: The Hamiltonian.
 - `params::DMRGParams`: The stages of the sweeps. They set `maxdim`, `cutoff` and `noise`,
   which cannot be given as named arguments.

#### Named arguments and their default values:
Those of `idmrg!` (e.g., `outputlevel`, `energy_err_goal` and `nsweeps_check`), with the same
defaults. `envs_tol` is also the tolerance of the initial environments.

#### Return values:
 - `::Float64`: The energy per site of the optimized state, computed exactly (not estimated
   from the sweeps).
 - `::UnitCellMPS{I}`: The optimized state.

#### Example:
    params = DMRGParams(; maxdim = [16, 32, 64], nsweeps = [5, 5, 10], cutoff = 1e-12)
    energy, psi = idmrg2(psi0, H, params)
"""
function idmrg2(psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::DMRGParams;
                kwargs...)::Tuple{Float64, UnitCellMPS{I}} where I <: Index
    return _idmrg("idmrg2", psi0, H, params, 2; kwargs...)
end
