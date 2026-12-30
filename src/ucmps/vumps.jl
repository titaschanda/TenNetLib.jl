#################################################################################
#
# VUMPS (variational uniform MPS; Zauner-Stauber et al., Phys. Rev. B 97, 045145 (2018)), with
# the sequential update of the paper (default) or the parallel update, and the bond growth of
# `subspace_expand!`.
#
# Layers (each public, as the finite code):
#  - `UnitCellEnvs`: state and environments;
#  - `vumps_update_site`: the effective problems of one site and of the bond right of it;
#  - `vumps_iteration!`: one iteration over the cell, gauge fixing and new environments;
#  - `vumps!`: iterations until convergence, with the growth of the bond dimension;
#  - `vumps`: from a Hamiltonian and a starting state.
#
#################################################################################

# Tolerance that follows the error `err` of the last iteration
_dynamic_tol(err::Float64, iter::Int, factor::Float64)::Float64 =
    clamp(factor * err / sqrt(max(iter, 1)), 10 * Float64_threshold(), 1e-4)

#################################################################################

# `regauge_alg` among `algs` (VUMPS: the two ways of `_regauge_left`, `_regauge_right`)
function _check_regauge_alg(fname::String, regauge_alg::String,
                            algs::Tuple = ("qr", "polar"))::Nothing
    regauge_alg in algs ||
        error("`$fname()`: `regauge_alg` must be one of $(join(repr.(algs), ", ")) !!")
    return nothing
end

#################################################################################

# The new left-canonical tensor from the solutions `AC` and `C` of a site: `AL = Q_AC Q_C'`
# from positive QR decompositions (default), or `AL = U_AC U_C'` from polar decompositions.
# Both minimize `‖AC - AL C‖` at convergence, where `AC = AL C`.
function _regauge_left(AC::ITensor, C::ITensor, regauge_alg::String)::ITensor
    if regauge_alg == "qr"
        # The arrows of the new links depend on the other indices: both are set by the
        # convention (Q left of the new link holds it `In`) before they are joined
        QAC, RAC = qr(AC, uniqueinds(AC, C); positive = true)
        QAC, _ = _arrow_left_in(QAC, RAC)
        QC, RC = qr(C, uniqueinds(C, AC); positive = true)
        QC, _ = _arrow_left_in(QC, RC)
        q1 = _held(QAC, only(uniqueinds(QAC, AC)))
        q2 = _held(QC, only(uniqueinds(QC, C)))
        return QAC * _index_identity(q1, q2) * dag(QC)
    end
    UAC, _ = polar(AC, uniqueinds(AC, C))
    UC, _ = polar(C, uniqueinds(C, AC))
    return UAC * dag(UC)
end

#################################################################################

# The new right-canonical tensor from the solutions `C` (bond left of the site) and `AC`:
# `AR = Q_C' Q_AC` from positive LQ decompositions (default), or from polar decompositions
# (the mirror of `_regauge_left`). Both minimize `‖AC - C AR‖` at convergence.
function _regauge_right(C::ITensor, AC::ITensor, regauge_alg::String)::ITensor
    if regauge_alg == "qr"
        # The arrows of the new links depend on the other indices: both are set by the
        # convention (Q right of the new link holds it `Out`) before they are joined
        LAC, QAC = lq(AC, commoninds(AC, C); positive = true)
        _, QAC = _arrow_left_in(LAC, QAC)
        LC, QC = lq(C, commoninds(C, AC); positive = true)
        _, QC = _arrow_left_in(LC, QC)
        q1 = _held(QAC, only(uniqueinds(QAC, AC)))
        q2 = _held(QC, only(uniqueinds(QC, C)))
        return dag(QC) * _index_identity(q1, q2) * QAC
    end
    UAC, _ = polar(AC, commoninds(AC, C))
    UC, _ = polar(C, commoninds(C, AC))
    return noprime(dag(UC) * UAC)
end

#################################################################################

# The normalized eigenvector `x`, with the phase that makes its overlap with the start `x0`
# real and positive. An eigensolver returns an arbitrary phase (a sign for real tensors), and
# the tensors of the cell must agree (`AL C = C AR`).
function _phase_like(x::ITensor, x0::ITensor)::ITensor
    z = dot(x0, x)
    return abs(z) > 0 ? x * (conj(z) / abs(z)) : x
end

#################################################################################

# The options of the eigensolver of VUMPS (defaults of VUMPS, not of DMRG)
_vumps_solver_kwargs(kwargs) =
    (; ishermitian = get(kwargs, :ishermitian, true),
     solver_tol = get(kwargs, :solver_tol, 1e-12),
     solver_krylovdim = get(kwargs, :solver_krylovdim, 30),
     solver_maxiter = get(kwargs, :solver_maxiter, 10),
     solver_outputlevel = get(kwargs, :solver_outputlevel, 0),
     solver_eager = get(kwargs, :solver_eager, true),
     solver_check_convergence = get(kwargs, :solver_check_convergence, false))

#################################################################################

"""
    function vumps_update_site(sysenv::UnitCellEnvs, pos::Int; kwargs...)

Computes the VUMPS update of site `pos` and returns the new tensors ``A_L``, ``A_C`` and
``C``, without changing `sysenv`. It solves the effective eigenproblems of the site (for
``A_C``) and of the bond right of it (for ``C``) with the environments of `sysenv`, then makes
the left-canonical ``A_L`` from the two. The cell must have at least 2 sites.

#### Arguments:
 - `sysenv::UnitCellEnvs`: Holds the state and its environments. Not changed.
 - `pos::Int`: The site, in `1 : L`.

#### Named arguments and their default values:
 - `regauge_alg::String = "qr"`: How ``A_L`` is made from ``A_C`` and ``C``: `"qr"`
   (positive QR decompositions) or `"polar"` (polar decompositions).

#### Named arguments of the solver and their default values:
See [`eig_solver`](@ref). The defaults of `solver_krylovdim`, `solver_maxiter` and
`solver_eager` differ from those of DMRG. There is no `solver_which_eigenvalue`: the lowest
eigenvalue is always found.
 - `ishermitian::Bool = true`.
 - `solver_tol::Float64 = 1e-12`.
 - `solver_krylovdim::Int = 30`.
 - `solver_maxiter::Int = 10`.
 - `solver_outputlevel::Int = 0`: See `verbosity` in KrylovKit.jl.
 - `solver_eager::Bool = true`.
 - `solver_check_convergence::Bool = false`: Whether to raise an error if the solver has
   not converged.

#### Return values:
 - `::ITensor`: ``A_L`` of site `pos`.
 - `::ITensor`: ``A_C`` of site `pos`.
 - `::ITensor`: ``C`` of the bond right of site `pos`.
"""
function vumps_update_site(sysenv::UnitCellEnvs, pos::Int;
                           kwargs...)::Tuple{ITensor, ITensor, ITensor}
    fname = "vumps_update_site"
    _check_known_options(fname, kwargs, _vumps_site_options)
    _check_cell_size(fname, sysenv.psi)
    _check_settled(fname, sysenv)
    L = length(sysenv.psi)
    1 <= pos <= L || error("`$fname()`: `pos` must be in 1 : $L !!")
    u = _vumps_update_site(sysenv, pos; kwargs...)
    return u.AL, u.AC, u.C
end

# `vumps_update_site`, also with the lowest eigenvalues of the two effective Hamiltonians and
# the time of the eigensolves and of the regauge (for the output of `vumps!`)
function _vumps_update_site(sysenv::UnitCellEnvs, pos::Int; kwargs...)
    regauge_alg::String = get(kwargs, :regauge_alg, "qr")
    _check_regauge_alg("vumps_update_site", regauge_alg)
    psi = sysenv.psi
    solver_kwargs = _vumps_solver_kwargs(kwargs)
    AC0 = psi.AL[pos] * psi.C[pos]
    t_eig = @elapsed begin
        eAC, AC = eig_solver(_heff_ac(sysenv, pos), AC0, nothing; solver_kwargs...)
        eC, C = eig_solver(_heff_c(sysenv, pos), psi.C[pos], nothing; solver_kwargs...)
    end
    t_gauge = @elapsed begin
        AC = _phase_like(AC, AC0)
        C = _phase_like(C, psi.C[pos])
        AL = _regauge_left(AC, C, regauge_alg)
    end
    return (; AL, AC, C, eAC = real(eAC), eC = real(eC), t_eig, t_gauge)
end

#################################################################################

"""
    function galerkin_error(sysenv::UnitCellEnvs)

Returns the Galerkin error of the state of `sysenv`, which is zero at a fixed point of VUMPS.

The error is the largest, over the sites of the cell, of
``\\Vert (1 - A_L A_L^\\dagger) H_{A_C} A_C \\Vert``, where ``H_{A_C}`` is the effective
Hamiltonian of the site. The vector in the norm is the part of ``H_{A_C} A_C`` outside the
space of ``A_L``: the gradient of the energy.

The error is absolute, in units of energy, like the residuals of the eigensolver: it scales
with the Hamiltonian, and does not change when a constant is added to it.

With `using_threaded_loop(true)`, the sites are computed in parallel threads (see
`vumps_iteration!`).

#### Arguments:
 - `sysenv::UnitCellEnvs`: Holds the state and its environments.

#### Return values:
 - `::Float64`: The Galerkin error.
"""
function galerkin_error(sysenv::UnitCellEnvs)::Float64
    _check_settled("galerkin_error", sysenv)
    psi = sysenv.psi
    errs = zeros(Float64, length(psi))
    @threaded_loop for ii = 1 : length(psi)
        AL = psi.AL[ii]
        X = _heff_ac(sysenv, ii)(AL * psi.C[ii])
        errs[ii] = norm(_left_complement(AL, X))
    end
    return maximum(errs)
end

#################################################################################

# Closes the gauge of the cell with the left-canonical tensors `AL`, for the parallel update
# and for `force_regauge` after sequential updates. `AR` and `C` are rebuilt from `AL`, with
# `C0` as the guess of the bond tensor right of site L. The link ids are kept, and the
# environments are recomputed. Returns the Galerkin error of the new state and the time of
# the gauge fixing, of the environments and of the Galerkin error.
function _close_gauge!(fname::String, sysenv::UnitCellEnvs, AL::CellVector, C0::ITensor;
                       gauge_tol::Float64, gauge_maxiter::Int, envs_tol::Float64)
    psi = sysenv.psi
    t_gauge = @elapsed begin
        AR, C, res = _uniform_rightorth(AL, C0; tol = gauge_tol, maxiter = gauge_maxiter)
        res > gauge_tol &&
            @warn "`$fname()`: Gauge fixing not converged (residual " *
                  "$(round(res, sigdigits = 2)))."
        new = _keep_link_ids(UnitCellMPS(AL, AR, C, psi.sites; check = false), psi)
    end
    t_envs = @elapsed _set_state!(sysenv, new; envs_tol = envs_tol)
    t_galerkin = @elapsed (err = galerkin_error(sysenv))
    return (; err, t_gauge, t_envs, t_galerkin)
end

#################################################################################

"""
    function vumps_iteration!(sysenv::UnitCellEnvs; kwargs...)

Performs one iteration of VUMPS on `sysenv`, in place, and returns the Galerkin error of the
new state. Every site of the cell is updated by `vumps_update_site`, one after the other or
all at once (`update`), and the environments are computed again. The cell must have at least
2 sites.

#### Arguments:
 - `sysenv::UnitCellEnvs`: Holds the state and its environments. Modified.

#### Named arguments and their default values:
 - `update::String = "sequential"`: How the sites are updated:
   - `"sequential"`: One site after the other, with new environments before each, as in
     Zauner-Stauber et al. Each site also gets a new ``C`` on the bond left of it and a new
     ``A_R`` (made with `regauge_alg`). The cell is consistent (`AL C = C AR`) only to the
     accuracy of the iteration (see `force_regauge` of `vumps!`).
   - `"parallel"`: All the sites with the same environments, then the gauge of the whole
     cell is fixed. It usually needs more iterations, but each is cheaper, since the
     environments are computed once, and can use several threads (see below). For now, it
     can stall far from the solution for dense states that break a continuous symmetry at
     finite bond dimension, depending on the start. The sequential update converges there.
     Check the Galerkin error.
 - `gauge_tol::Float64 = 10 * Float64_threshold()`: Tolerance of the gauge fixing of the
   parallel update (`1e-14` with the default threshold). Giving it with `"sequential"`,
   which does not fix the gauge, is an error.
 - `gauge_maxiter::Int = 1000`: Maximum number of iterations of that gauge fixing. Giving it
   with `"sequential"` is an error.
 - `envs_tol::Float64 = 1e-12`: Tolerance of the linear solve of the environments.
 - The options of `vumps_update_site`, also those of the solver.

**Threads.** `"parallel"` names the algorithm, in which no site sees the new tensors of the
others. It does not mean several CPUs: by default, its sites are solved one after the other.

With `using_threaded_loop(true)` and Julia started with several threads (`julia -t N`), each
site is solved in its own thread. In an iteration, only the site updates of `"parallel"` and
the Galerkin error use these threads. Inside the threaded loop, BLAS, Strided and
block-sparse threading are switched off. So for small cells, the default, which keeps the
BLAS threading, can be faster.

#### Return values:
 - `::Float64`: The Galerkin error after the iteration (see `galerkin_error`).

#### Example:
    # iterations at fixed bond dimensions until the Galerkin error is below 1e-6, as in a
    # stage of vumps!
    sysenv = UnitCellEnvs(psi0, H)

    for n = 1 : 50
        err = vumps_iteration!(sysenv)
        err < 1e-6 && break
    end
"""
function vumps_iteration!(sysenv::UnitCellEnvs; kwargs...)::Float64
    fname = "vumps_iteration!"
    _check_known_options(fname, kwargs, _vumps_options)
    get(kwargs, :update, "sequential") == "sequential" &&
        _reject_options(fname, kwargs, (:gauge_tol, :gauge_maxiter),
                        "is used only by the parallel update")
    _check_cell_size(fname, sysenv.psi)
    _check_settled(fname, sysenv)
    return first(_vumps_iteration!(sysenv; kwargs...))
end

# `vumps_iteration!`, also with what the output of `vumps!` shows: the lowest eigenvalues of
# the effective Hamiltonians of every site (`eAC`, `eC`: of `H_AC` and of the `H_C` right of
# the site) and the time of the eigensolves, of the gauge fixing, of the environments and of
# the Galerkin error
function _vumps_iteration!(sysenv::UnitCellEnvs; kwargs...)
    fname = "vumps_iteration!"
    update::String = get(kwargs, :update, "sequential")
    update == "sequential" && return _vumps_iteration_sequential!(sysenv; kwargs...)
    update == "parallel" ||
        error("`$fname()`: `update` must be \"parallel\" or \"sequential\" !!")
    gauge_tol::Float64 = get(kwargs, :gauge_tol, _default_gauge_tol())
    gauge_maxiter::Int = get(kwargs, :gauge_maxiter, _default_gauge_maxiter)
    envs_tol::Float64 = get(kwargs, :envs_tol, _default_envs_tol)

    L = length(sysenv.psi)
    # The sites are independent: each writes its own slot (threads with `@threaded_loop`)
    ups = Vector{Any}(undef, L)
    @threaded_loop for ii = 1 : L
        ups[ii] = _vumps_update_site(sysenv, ii; kwargs...)
    end
    c = _close_gauge!(fname, sysenv, CellVector([u.AL for u in ups]), ups[L].C;
                      gauge_tol = gauge_tol, gauge_maxiter = gauge_maxiter,
                      envs_tol = envs_tol)
    info = (; eAC = [u.eAC for u in ups], eC = [u.eC for u in ups],
            t_eig = sum(u.t_eig for u in ups),
            t_gauge = sum(u.t_gauge for u in ups) + c.t_gauge, t_envs = c.t_envs,
            t_galerkin = c.t_galerkin)
    return c.err, info
end

#################################################################################

# One iteration of VUMPS with the sites updated one after the other, from left to right
# (Zauner-Stauber et al.). For each site, the environments are computed again, started from
# the old ones. Then `AC` of the site and `C` of the bonds on both sides are found, `AL` of
# the site is made from `AC` and the right `C`, and `AR` from the left `C` and `AC`. The cell
# is not gauge-fixed as a whole: it is consistent (`AL C = C AR`) only to the accuracy of the
# iteration. `vumps!` can close it with `force_regauge`.
function _vumps_iteration_sequential!(sysenv::UnitCellEnvs; kwargs...)
    regauge_alg::String = get(kwargs, :regauge_alg, "qr")
    envs_tol::Float64 = get(kwargs, :envs_tol, _default_envs_tol)
    solver_kwargs = _vumps_solver_kwargs(kwargs)
    psi = copy(sysenv.psi)
    L = length(psi)
    eAC = zeros(L)
    eC = zeros(L)
    t_eig, t_gauge, t_envs = 0.0, 0.0, 0.0
    for pos = 1 : L
        # The environments of `sysenv` are those of `psi` for the first site; a copy of `psi`
        # is stored, as `psi` keeps changing
        pos > 1 && (t_envs += @elapsed _set_state!(sysenv, copy(psi); envs_tol = envs_tol))
        u = _vumps_update_site(sysenv, pos; kwargs...)
        eAC[pos], eC[pos] = u.eAC, u.eC
        t_eig += u.t_eig
        t_gauge += u.t_gauge
        t_eig += @elapsed begin
            _, Cl = eig_solver(_heff_c(sysenv, pos - 1), psi.C[pos - 1], nothing;
                               solver_kwargs...)
        end
        Cl = _phase_like(Cl, psi.C[pos - 1])
        t_gauge += @elapsed (psi.AR[pos] = _regauge_right(Cl, u.AC, regauge_alg))
        psi.AL[pos] = u.AL
        psi.C[pos] = u.C
        psi.C[pos - 1] = Cl
    end
    t_envs += @elapsed _set_state!(sysenv, psi; envs_tol = envs_tol)
    t_galerkin = @elapsed (err = galerkin_error(sysenv))
    return err, (; eAC, eC, t_eig, t_gauge, t_envs, t_galerkin)
end

#################################################################################

"""
    mutable struct VUMPSParams
        maxdim::Vector{Int}
        niter::Vector{Int}
        cutoff::Vector{Float64}
        galerkin_tol::Vector{Float64}
        nexpand::Vector{Int}
        expand_cutoff::Vector{Float64}
    end

    function VUMPSParams(; maxdim, niter, cutoff = Float64_threshold(),
                         galerkin_tol = 1e-10, nexpand = nothing, expand_cutoff = 1e-6)

The schedule of [`vumps`](@ref) and [`vumps!`](@ref) in stages, as `DMRGParams` is for
DMRG. Each field holds one value per stage. In stage `k`:
 1. The bonds grow toward `maxdim[k]`.
 2. The state is iterated until the Galerkin error is below `galerkin_tol[k]`.
 3. Every bond is truncated with `cutoff[k]` and `maxdim[k]`.
 4. If the truncation removed states, a *round* of more iterations follows.

A stage has at most `niter[k]` iterations in all. The run ends after the last stage, or
earlier when the truncation shows that every bond needs fewer than `maxdim[k]` states (see
"The stages in detail" below).

The constructor takes only named arguments. A number in place of a vector is used for every
stage, and a number `maxdim` gives one stage.

#### Named arguments and their default values:
 - `maxdim::Union{Vector{Int}, Int}` (required): Bond dimension of each stage: the bonds grow
   toward it, and the truncation keeps at most that many states on each bond.
 - `niter::Union{Vector{Int}, Int}` (required): Maximum number of iterations of each stage,
   at least 4.
 - `cutoff::Union{Vector{<:Real}, Real} = Float64_threshold()`: Cutoff of the truncation of
   each stage: on each bond, the discarded singular values ``\\sigma_k`` satisfy
   ``\\sum_{\\mathrm{discarded}} \\sigma_k^2 \\le \\mathrm{cutoff}`` (the state is normalized).
 - `galerkin_tol::Union{Vector{<:Real}, Real} = 1e-10`: Tolerance of the Galerkin error of
   each stage, positive: the iterations have converged when the error is below it. The error
   is absolute, in units of energy (see `galerkin_error`).
 - `nexpand::Union{Nothing, Vector{Int}, Int} = nothing`: Number of growths in each stage:
   `0` never grows, `1` grows only before the first iteration. It is at most ``n_B`` (see
   below), and ``n_B / 2`` by default.
 - `expand_cutoff::Union{Vector{<:Real}, Real} = 1e-6`: Relative cutoff of the growth in each
   stage (see `subspace_expand!`). The smallest new directions, whose weights add up to at
   most this fraction of the total weight, are not added.

**The stages in detail.** The iterations of stage `k` are split in two: up to ``n_B`` before
the truncation and up to ``n_R`` after it. ``n_B`` is `cld(niter[k], 2)` rounded down to an
even number, and ``n_R`` is the rest of `niter[k]`. The bonds *can grow* while a bond is
below `maxdim[k]` and fewer than `nexpand[k]` growths have been made in the stage. The stage
runs as follows:
 1. Growth: if the bonds can grow, `subspace_expand!` grows them toward `maxdim[k]`, with
    `expand_cutoff[k]`.
 2. Iterations: up to ``n_B``. After each, the bonds grow if they can, and the convergence
    is not checked. Once they cannot, the iterations stop as soon as they have converged.
 3. Truncation: every bond is truncated with `cutoff[k]` and `maxdim[k]`, as by
    `truncate!`, whether or not the iterations have converged. If nothing is removed, the
    next stage starts.
 4. Round: otherwise, up to ``n_R`` iterations at fixed bond dimensions, which stop once
    converged. If the round converges and every bond is *cut*, the run stops. Otherwise, the
    next stage starts.

A bond is cut when the truncation of the stage removed states there and left it below
`maxdim[k]`: only a cut shows that the state needs fewer than `maxdim[k]` states there. A
stage whose truncation removes nothing has at most ``n_B`` iterations, about half of
`niter[k]`.

**Degenerate singular values.** Without conserved quantum numbers, a state that keeps a
symmetry has degenerate singular values (e.g., pairs ``S^z \\leftrightarrow -S^z``). A bond
dimension that splits such a group keeps the state from converging: the Galerkin error stays
flat. Conserve the quantum numbers (the growth and the truncation then keep degenerate groups
whole), or choose bond dimensions that do not split the groups.

#### Example:
    # one stage, with bond dimension 64
    params = VUMPSParams(; maxdim = 64, niter = 100, cutoff = 1e-12, galerkin_tol = 1e-6)
    energy, psi = vumps(psi0, H, params)

    # bond dimensions 16, 32 and 64, with a smaller growth cutoff in each stage
    params = VUMPSParams(; maxdim = [16, 32, 64],
                         niter = [20, 20, 100],
                         cutoff = 1e-12,
                         galerkin_tol = 1e-6,
                         expand_cutoff = [1e-6, 1e-8, 1e-10])

    energy, psi = vumps(psi0, H, params)
"""
mutable struct VUMPSParams
    maxdim::Vector{Int}
    niter::Vector{Int}
    cutoff::Vector{Float64}
    galerkin_tol::Vector{Float64}
    nexpand::Vector{Int}
    expand_cutoff::Vector{Float64}
end

function VUMPSParams(; maxdim::Union{Vector{Int}, Int}, niter::Union{Vector{Int}, Int},
                     cutoff::Union{Vector{<:Real}, Real} = Float64_threshold(),
                     galerkin_tol::Union{Vector{<:Real}, Real} = 1e-10,
                     nexpand::Union{Nothing, Vector{Int}, Int} = nothing,
                     expand_cutoff::Union{Vector{<:Real}, Real} =
                         _default_expand_cutoff)::VUMPSParams
    fname = "VUMPSParams"
    maxdim = maxdim isa Int ? [maxdim] : maxdim
    nstages = length(maxdim)
    stageint(x) = x isa Int ? fill(x, nstages) : copy(x)
    stagevec(x) = x isa Real ? fill(Float64(x), nstages) : Float64.(x)
    niterVec = stageint(niter)
    nexpandVec = isnothing(nexpand) ? [first(_vumps_split(n)) ÷ 2 for n in niterVec] :
                 stageint(nexpand)
    cutoffVec = stagevec(cutoff)
    galerkin_tolVec = stagevec(galerkin_tol)
    expand_cutoffVec = stagevec(expand_cutoff)
    nstages >= 1 || error("`$fname()`: At least one stage is needed !!")
    all(==(nstages), (length(niterVec), length(cutoffVec), length(galerkin_tolVec),
                      length(nexpandVec), length(expand_cutoffVec))) ||
        error("`$fname()`: All the stages must have the same length !!")
    (all(>=(1), maxdim) && all(>(0), galerkin_tolVec)) ||
        error("`$fname()`: `maxdim` and `galerkin_tol` must be positive !!")
    all(>=(4), niterVec) || error("`$fname()`: `niter` must be at least 4 !!")
    (all(>=(0), nexpandVec) && all(>=(0), cutoffVec) && all(>=(0), expand_cutoffVec)) ||
        error("`$fname()`: `nexpand`, `cutoff` and `expand_cutoff` cannot be negative !!")
    for k = 1 : nstages
        nB = first(_vumps_split(niterVec[k]))
        nexpandVec[k] <= nB ||
            error("`$fname()`: `nexpand` of stage $k must be at most $nB (the iterations " *
                  "before the truncation of a stage of $(niterVec[k]) iterations) !!")
    end
    return VUMPSParams(copy(maxdim), niterVec, cutoffVec, galerkin_tolVec, nexpandVec,
                       expand_cutoffVec)
end

#################################################################################

# The two parts of a stage of `niter` iterations: the iterations before its truncation and
# those of the round after it. The first part has an even number of iterations, and the
# growths happen in it.
function _vumps_split(niter::Int)::Tuple{Int, Int}
    nB = cld(niter, 2)
    isodd(nB) && (nB -= 1)
    return nB, niter - nB
end

#################################################################################

"""
    mutable struct VUMPSData
        itercount::Int
        stage::Vector{Int}
        energy::Vector{Float64}
        entropy::Vector{Float64}
        maxchi::Vector{Int}
        galerkin::Vector{Float64}
        time::Vector{Float64}
        truncations::Vector{@NamedTuple{stage::Int, iteration::Int, truncerr::Float64,
                                        linkdims::Vector{Int}}}
    end

The record of a run of `vumps!`, as `SweepData` is for `dmrg!`.
 - `itercount::Int`: Number of iterations performed.
 - `stage::Vector{Int}`: The stage of each iteration.
 - `energy::Vector{Float64}`: The energy per site after each iteration.
 - `entropy::Vector{Float64}`: The entanglement entropy of the bond between two cells (bond
   `L`) after each iteration.
 - `maxchi::Vector{Int}`: The largest bond dimension after each iteration.
 - `galerkin::Vector{Float64}`: The Galerkin error after each iteration.
 - `time::Vector{Float64}`: The time of each iteration, in seconds.
 - `truncations`: The truncations that removed states, as named tuples: `stage`,
   `iteration` (the number of iterations of the run before it), `truncerr` (the largest
   discarded weight) and `linkdims` (the bond dimensions after it).
"""
mutable struct VUMPSData
    itercount::Int
    stage::Vector{Int}
    energy::Vector{Float64}
    entropy::Vector{Float64}
    maxchi::Vector{Int}
    galerkin::Vector{Float64}
    time::Vector{Float64}
    truncations::Vector{@NamedTuple{stage::Int, iteration::Int, truncerr::Float64,
                                    linkdims::Vector{Int}}}
end

VUMPSData() = VUMPSData(0, Int[], Float64[], Float64[], Int[], Float64[], Float64[],
                        @NamedTuple{stage::Int, iteration::Int, truncerr::Float64,
                                    linkdims::Vector{Int}}[])

#################################################################################

"""
    function vumps!(sysenv::UnitCellEnvs, params::VUMPSParams; kwargs...)

Runs the VUMPS stages of `params` on `sysenv`, in place, and returns the record of the run,
as `dmrg!` does for a finite MPS. The cell must have at least 2 sites.

In each stage, the bonds grow toward the bond dimension of the stage (`subspace_expand!`),
the state is iterated (`vumps_iteration!`) until the Galerkin error is below the tolerance of
the stage, and every bond is truncated with the cutoff of the stage. The run stops before
the last stage if two things hold: the truncation shows that every bond needs fewer states
than the bond dimension of the stage, and the iterations after it converge (see
`VUMPSParams`).

The run can be continued with another call, after `truncate!(sysenv; ...)` if needed.

#### Arguments:
 - `sysenv::UnitCellEnvs`: Holds the state and its environments. Modified.
 - `params::VUMPSParams`: The schedule.

#### Named arguments and their default values:
 - `outputlevel::Int = 1`: What is printed:
   - `0`: Nothing.
   - `1`: The parameters of every stage, two lines per iteration (energy per site, entropy
     of the bond between two cells, largest bond dimension, change of the energy, Galerkin
     error and time), and the growths and the truncations.
   - `2`: Also, in every iteration, the lowest eigenvalues of the effective Hamiltonians of
     every site and the time of each step.
 - `update::String = "sequential"`: `"sequential"` or `"parallel"`. See `vumps_iteration!`,
   also for the threads of `"parallel"`. For now, `"parallel"` can stall for dense states
   that break a continuous symmetry.
 - `force_regauge::String = "never"`: When a sequential run closes the gauge of the cell,
   by rebuilding `AR` and `C` from `AL` within the iteration, as the parallel update does in
   every iteration. A value other than `"never"` is an error with `update = "parallel"`.
   - `"never"`: The cell is consistent only to the accuracy of the iterations.
   - `"every_two"`: In every second iteration of a stage. Only a state whose gauge is
     closed counts as converged.
   - `"at_convergence"`: In the iteration where the Galerkin error falls below the
     tolerance of the stage. The error of the closed state then decides: if it is above the
     tolerance, the iterations go on.
 - `regauge_alg::String = "qr"`: How ``A_L`` is made from ``A_C`` and ``C``, and also
   ``A_R`` in the sequential update; see `vumps_update_site`.
 - `envs_tol::Float64`: Tolerance of the linear solve of the environments. By default it
   follows the Galerkin error (see below).
 - `gauge_tol::Float64`: Tolerance of the gauge fixing in the iterations. By default it
   follows the Galerkin error (see below). Accepted only with the parallel update or a
   `force_regauge` other than `"never"`. Giving it otherwise is an error. The gauge fixing
   after a truncation always uses `10 * Float64_threshold()`.
 - `gauge_maxiter::Int = 1000`: Maximum number of iterations of every gauge fixing, in the
   iterations and after each truncation. Accepted with every `update`, since the
   truncations fix the gauge also in a sequential run. `vumps_iteration!`, in contrast,
   rejects it with `"sequential"`.

#### Named arguments of the solver and their default values:
Those of `vumps_update_site`, with the same defaults, except:
 - `solver_tol::Float64`: By default it follows the Galerkin error (see below).

**Tolerances that follow the Galerkin error.** Unless they are given, `solver_tol`,
`envs_tol` and `gauge_tol` are set from the Galerkin error ``\\epsilon`` and the number ``n``
of iterations so far, as ``f \\epsilon / \\sqrt{\\max(n, 1)}``, kept between
`10 * Float64_threshold()` and ``10^{-4}``. The factor is ``f = 10^{-3}`` for `solver_tol`,
``10^{-4}`` for `envs_tol` and ``10^{-6}`` for `gauge_tol`.

**Warnings.** `vumps!` warns:
 - If the iterations of a stage before its truncation have not converged, and a bond below
   the bond dimension of the stage got nothing from its last growth. The projected two-site
   gradient vanishes there (e.g., for an eigenstate of the local terms), or its largest
   degenerate group does not fit below the bond dimension.
 - If these iterations have converged, but at a bond below the bond dimension the projected
   two-site gradient is at least the tolerance. The state may be stationary only at its
   present bond dimensions, which may or may not be a problem.
 - If the stage where the run ends has not converged.
 - If the final state is not injective: a degenerate dominant eigenvalue of the transfer
   matrix (see `correlation_length`).

#### Return values:
 - `::VUMPSData`: The record of the run.

#### Example:
    sysenv = UnitCellEnvs(psi, H)

    params = VUMPSParams(; maxdim = [16, 32, 64],
                         niter = [20, 20, 100],
                         cutoff = 1e-12,
                         galerkin_tol = 1e-6)

    data = vumps!(sysenv, params)

    # continue at a smaller bond dimension
    truncate!(sysenv; maxdim = 32)

    params32 = VUMPSParams(; maxdim = 32, niter = 40, galerkin_tol = 1e-6)
    data = vumps!(sysenv, params32)
"""
function vumps!(sysenv::UnitCellEnvs, params::VUMPSParams; kwargs...)::VUMPSData
    fname = "vumps!"
    _check_known_options(fname, kwargs, _vumps_driver_options)
    _check_cell_size(fname, sysenv.psi)
    _check_settled(fname, sysenv)
    outputlevel::Int = get(kwargs, :outputlevel, 1)
    gauge_maxiter::Int = get(kwargs, :gauge_maxiter, _default_gauge_maxiter)
    update::String = get(kwargs, :update, "sequential")
    force_regauge::String = get(kwargs, :force_regauge, "never")
    (update == "sequential" && force_regauge == "never") &&
        _reject_options(fname, kwargs, (:gauge_tol,),
                        "is used only by the parallel update and `force_regauge`")
    force_regauge in ("never", "every_two", "at_convergence") ||
        error("`$fname()`: `force_regauge` must be \"never\", \"every_two\" or " *
              "\"at_convergence\" !!")
    (update == "parallel" && force_regauge != "never") &&
        error("`$fname()`: `force_regauge` is only possible with `update = \"sequential\"` !!")
    iterkwargs = collect(_without_options(kwargs, (:outputlevel, :force_regauge)))
    L = length(sysenv.psi)
    nstages = length(params.maxdim)
    data = VUMPSData()
    err = Ref(galerkin_error(sysenv))       # Galerkin error of the present state
    stageiter = Ref(0)                      # iterations done in the present stage
    closed = Ref(true)                      # whether the gauge of the cell is closed

    # The tolerances: the given ones, or following the Galerkin error
    dyntol(key::Symbol, factor::Float64) =
        get(kwargs, key, _dynamic_tol(err[], data.itercount, factor))

    # One iteration (with `force_regauge`, the closing of the gauge is part of it), recorded
    # in `data` and printed
    function iterate!(stage::Int)::Nothing
        stageiter[] += 1
        tols = (; solver_tol = dyntol(:solver_tol, 1e-3), envs_tol = dyntol(:envs_tol, 1e-4),
                gauge_tol = dyntol(:gauge_tol, 1e-6))
        elapsed = @elapsed begin
            err[], info = _vumps_iteration!(sysenv; iterkwargs..., tols...)
            closed[] = update == "parallel"
            if (force_regauge == "every_two" && iseven(stageiter[])) ||
               (force_regauge == "at_convergence" && err[] < params.galerkin_tol[stage])
                c = _close_gauge!(fname, sysenv, sysenv.psi.AL, sysenv.psi.C[L];
                                  gauge_tol = tols.gauge_tol, gauge_maxiter = gauge_maxiter,
                                  envs_tol = tols.envs_tol)
                err[] = c.err
                closed[] = true
                info = merge(info, (; t_gauge = info.t_gauge + c.t_gauge,
                                    t_envs = info.t_envs + c.t_envs,
                                    t_galerkin = info.t_galerkin + c.t_galerkin))
            end
        end
        data.itercount += 1
        n = data.itercount
        push!(data.stage, stage)
        push!(data.energy, sysenv.energy / L)
        push!(data.entropy, entanglement_entropy(sysenv.psi, L))
        push!(data.maxchi, maxlinkdim(sysenv.psi))
        push!(data.galerkin, err[])
        push!(data.time, elapsed)
        if outputlevel > 1
            println(_heavy_rule)
            for ii = 1 : L
                println("At iteration $n site $ii => E(AC)=$(info.eAC[ii]), ",
                        "E(C)=$(info.eC[ii])")
            end
            println("At iteration $n => Time: eigensolves=$(round(info.t_eig, digits = 3)), ",
                    "gauge=$(round(info.t_gauge, digits = 3)), ",
                    "environments=$(round(info.t_envs, digits = 3)), ",
                    "Galerkin=$(round(info.t_galerkin, digits = 3))")
        end
        if outputlevel > 0
            dE = n > 1 ? data.energy[end] - data.energy[end - 1] : NaN
            println(_rule)
            println("At iteration $n => E=$(data.energy[end]), S=$(data.entropy[end]), ",
                    "MaxLinkDim=$(data.maxchi[end])")
            println("At iteration $n => ΔE=$(dE), Galerkin=$(_sci(err[])), ",
                    "Time=$(round(elapsed, digits = 3))")
            println(_rule)
        end
        outputlevel > 1 && println(_heavy_rule)
        outputlevel > 0 && flush(stdout)
        return nothing
    end

    # With `force_regauge = "every_two"`, only a state with a closed gauge has converged
    converged(stage::Int) = err[] < params.galerkin_tol[stage] &&
                            (force_regauge != "every_two" || closed[])

    # A round: up to `nR` iterations at fixed bond dimensions after a truncation (none if the
    # truncated state has already converged); whether they converged
    function round!(stage::Int, nR::Int)::Bool
        for _ = 1 : nR
            converged(stage) && return true
            iterate!(stage)
        end
        return converged(stage)
    end

    # The bonds where the truncation of the present stage removed states
    cutbonds = fill(false, L)
    # Whether every bond is cut: states removed there, and below the bond dimension of the
    # stage (only a cut shows that the state needs fewer states)
    allcut(stage::Int) = all(cutbonds .& (linkdims(sysenv.psi) .< params.maxdim[stage]))

    # The truncation of every bond with the cutoff of the stage; whether states were removed
    function cut!(stage::Int)::Bool
        truncerr, removed = _truncate!(fname, sysenv, params.cutoff[stage],
                                       params.maxdim[stage];
                                       envs_tol = dyntol(:envs_tol, 1e-4),
                                       gauge_tol = _default_gauge_tol(),
                                       gauge_maxiter = gauge_maxiter)
        if any(removed)
            err[] = galerkin_error(sysenv)
            closed[] = true
            cutbonds .|= removed
            push!(data.truncations, (; stage, iteration = data.itercount, truncerr,
                                     linkdims = linkdims(sysenv.psi)))
        end
        if outputlevel > 0
            println(_rule)
            println("Truncation at stage $stage => discarded weight=$(_sci(truncerr)), ",
                    "LinkDims=$(linkdims(sysenv.psi))")
            println(_rule)
            flush(stdout)
        end
        return any(removed)
    end

    endstage = nstages
    for stage = 1 : nstages
        maxdim = params.maxdim[stage]
        nB, nR = _vumps_split(params.niter[stage])
        stageiter[] = 0
        fill!(cutbonds, false)
        if outputlevel > 0
            println(_rule)
            println("VUMPS level=$stage => maxdim=$maxdim, niter=$(params.niter[stage]), ",
                    "cutoff=$(_sci(params.cutoff[stage]))")
            println("VUMPS level=$stage => galerkin_tol=$(_sci(params.galerkin_tol[stage])), ",
                    "nexpand=$(params.nexpand[stage]), ",
                    "expand_cutoff=$(_sci(params.expand_cutoff[stage]))")
            println(_rule)
            flush(stdout)
        end

        # A. Growth, at most `nexpand` times in the stage; `added`: the directions added to
        # each bond by the last growth (-1: none yet)
        added = fill(-1, L)
        tries = Ref(0)
        cangrow() = any(<(maxdim), linkdims(sysenv.psi)) && tries[] < params.nexpand[stage]
        function grow!()::Nothing
            tries[] += 1
            added .= subspace_expand!(sysenv; maxdim = maxdim, expand_dim = maxdim,
                                      expand_cutoff = params.expand_cutoff[stage],
                                      envs_tol = dyntol(:envs_tol, 1e-4))
            any(>(0), added) && (err[] = galerkin_error(sysenv))
            if outputlevel > 0
                println("After iteration $(data.itercount) => Growth: added=$(added), ",
                        "LinkDims=$(linkdims(sysenv.psi))")
                flush(stdout)
            end
            return nothing
        end

        # B. Up to nB iterations; while a growth is possible the bonds grow and the
        # convergence is not checked
        cangrow() && grow!()
        for _ = 1 : nB
            iterate!(stage)
            if cangrow()
                grow!()
            elseif converged(stage)
                break
            end
        end

        dims = linkdims(sysenv.psi)
        if converged(stage)
            # Converged with a bond below the bond dimension where the two-site gradient is
            # large: stationary only at the present bond dimensions
            below = [ii for ii = 1 : L if dims[ii] < maxdim]
            grads = [norm(_project_twosite(sysenv.psi, ii, _gradient_twosite(sysenv, ii)))
                     for ii in below]
            tol = params.galerkin_tol[stage]
            large = below[grads .>= tol]
            if !isempty(large)
                @warn "`$fname()`: Stage $stage converged with bonds $large below maxdim, " *
                      "two-site gradient $(round(maximum(grads), sigdigits = 2)) >= " *
                      "`galerkin_tol` = $(round(tol, sigdigits = 2)); may or may not be " *
                      "a problem."
            end
            if outputlevel > 0
                println(_rule)
                println("Galerkin error goal for maxdim=$maxdim met at iteration ",
                        "$(data.itercount)")
                println(_rule)
                flush(stdout)
            end
        else
            # Not converged, a bond below the bond dimension of the stage, and its last
            # growth added nothing
            stuck = [ii for ii = 1 : L if dims[ii] < maxdim && added[ii] == 0]
            if !isempty(stuck)
                @warn "`$fname()`: Stage $stage not converged; bonds $stuck below maxdim " *
                      "could not grow."
            end
        end

        # C (converged) or D (not converged): one truncation, at most one round
        outcome = :next
        if converged(stage)
            if cut!(stage)
                if allcut(stage)
                    round!(stage, nR) && (outcome = :stop)
                else
                    round!(stage, nR)
                end
            end
        else
            cut!(stage) && round!(stage, nR) && allcut(stage) && (outcome = :stop)
        end

        if outputlevel > 0
            println(_rule)
            if outcome == :stop || stage == nstages
                println("VUMPS Finished !!")
            else
                println("Continuing with maxdim=$(params.maxdim[stage + 1])")
            end
            println(_rule)
            flush(stdout)
        end
        if outcome == :stop
            endstage = stage
            break
        end
    end

    gtol = params.galerkin_tol[endstage]
    if !converged(endstage)
        err[] < gtol ?
            @warn("`$fname()`: Not converged (gauge of the cell not closed).") :
            @warn("`$fname()`: Not converged (Galerkin error " *
                  "$(round(err[], sigdigits = 2)) > $gtol).")
    end
    _check_injective(fname, sysenv.psi; warn = true)
    return data
end

#################################################################################

"""
    function vumps(psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::VUMPSParams;
                   kwargs...) where I <: Index

Finds the ground state of the infinite Hamiltonian `H` by VUMPS, starting from `psi0`, and
returns the energy per site and the state. It runs [`vumps!`](@ref) with the schedule
`params`. The bonds grow toward the bond dimensions of `params`, so `psi0` can have small
bond dimensions. The cell must have at least 2 sites.

#### Arguments:
 - `psi0::UnitCellMPS{I}`: The initial state (not changed).
 - `H::UnitCellMPO{I}`: The Hamiltonian.
 - `params::VUMPSParams`: The schedule.

#### Named arguments and their default values:
Those of `vumps!` (e.g., `outputlevel` and `update`), with the same defaults. A given
`envs_tol` is also the tolerance of the initial environments, which are otherwise computed
with `1e-12`, the default of `UnitCellEnvs`.

#### Return values:
 - `::Float64`: The energy per site of the optimized state.
 - `::UnitCellMPS{I}`: The optimized state.

#### Example:
    L = 2
    sites = siteinds("S=1/2", L; conserve_qns = true)
    sites = unitcell_siteinds(sites)

    os = OpStrings()
    for j = 1 : L
        os += 1.0, "Sz" => j, "Sz" => j + 1
        os += 0.5, "S+" => j, "S-" => j + 1
        os += 0.5, "S-" => j, "S+" => j + 1
    end

    H = UnitCellMPO(os, sites)

    psi0 = random_unitcell_mps(sites; linkdims = 8)

    params = VUMPSParams(; maxdim = [16, 32, 64],
                         niter = [20, 20, 100],
                         cutoff = 1e-12,
                         galerkin_tol = 1e-6)

    energy, psi = vumps(psi0, H, params)
"""
function vumps(psi0::UnitCellMPS{I}, H::UnitCellMPO{I}, params::VUMPSParams;
               kwargs...)::Tuple{Float64, UnitCellMPS{I}} where I <: Index
    _check_known_options("vumps", kwargs, _vumps_driver_options)
    _check_cell_size("vumps", psi0)
    sysenv = UnitCellEnvs(psi0, H; envs_tol = get(kwargs, :envs_tol, _default_envs_tol))
    vumps!(sysenv, params; kwargs...)
    return sysenv.energy / length(sysenv.psi), getpsi(sysenv)
end

#################################################################################
