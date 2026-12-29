
#################################################################################
"""
    function eig_solver(env, phi0::ITensor, time_step::Nothing; kwargs...)

Finds the eigenvalue of the effective Hamiltonian `env` selected by
`solver_which_eigenvalue` (by default the one with the smallest real part), and its
eigenvector, starting from `phi0`.

#### Arguments:
 - `env`: The effective Hamiltonian: an environment, or a function that applies it to a
   tensor.
 - `phi0::ITensor`: The initial vector.
 - `time_step::Nothing`: Unused; always `nothing` for DMRG.

#### Named arguments of the solver and their default values:
See the documentation of KrylovKit.jl.
 - `ishermitian::Bool = true`.
 - `solver_tol::Float64 = 1e-12`.
 - `solver_krylovdim::Int = 5`.
 - `solver_maxiter::Int = 2`.
 - `solver_outputlevel::Int = 0`: See `verbosity` in KrylovKit.jl.
 - `solver_eager::Bool = false`.
 - `solver_check_convergence::Bool = false`: Raise an error if the solver has not
   converged.
 - `solver_which_eigenvalue::Symbol = :SR`: Which eigenvalue to target (see `which` in
   `eigsolve` of KrylovKit.jl); `:LR` targets the largest.

#### Return values:
 - `::Union{Float64, ComplexF64}`: Eigenvalue.
 - `::ITensor`: Eigenstate corresponding to the eigenvalue.
"""
function eig_solver(env, phi0::ITensor,
                    time_step::Nothing;
                    kwargs...)::Tuple{Union{Float64, ComplexF64}, ITensor}
    howmany = 1
    which = get(kwargs, :solver_which_eigenvalue, :SR)
    solver_kwargs = (;
                     ishermitian = get(kwargs, :ishermitian, true),
                     tol = get(kwargs, :solver_tol, 1e-12),
                     krylovdim = get(kwargs, :solver_krylovdim, 5),
                     maxiter = get(kwargs, :solver_maxiter, 2),
                     verbosity = get(kwargs, :solver_outputlevel, 0),
                     eager = get(kwargs, :solver_eager, false)
                     )
    vals, vecs, info = eigsolve(env, phi0, howmany, which; solver_kwargs...)

    check_conv = get(kwargs, :solver_check_convergence, false)
    if check_conv && info.converged < 1
        error("`eig_solver()`: Not converged !!")
    end
    return vals[1], vecs[1]
end

#################################################################################

"""
    function exp_solver(env, phi0::ITensor, time_step::Union{Float64, ComplexF64};
                        kwargs...)

Exponentiation solver: returns ``e^{\\tau H_{\\mathrm{eff}}} \\phi_0``, where ``\\tau`` is
`time_step`, ``H_{\\mathrm{eff}}`` the effective Hamiltonian `env` and ``\\phi_0`` the tensor
`phi0`.

#### Arguments:
 - `env`: The effective Hamiltonian: an environment, or a function that applies it to a
   tensor.
 - `phi0::ITensor`: The initial vector.
 - `time_step::Union{Float64, ComplexF64}`: The time step ``\\tau``; the backward steps of
   TDVP pass ``-\\tau``.

#### Named arguments of the solver and their default values:
See the documentation of KrylovKit.jl.
 - `ishermitian::Bool = true`.
 - `solver_tol::Float64 = 1e-12`.
 - `solver_krylovdim::Int = 30`.
 - `solver_maxiter::Int = 100`.
 - `solver_outputlevel::Int = 0`: See `verbosity` in KrylovKit.jl.
 - `solver_eager::Bool = true`.
 - `solver_check_convergence::Bool = true`: Raise an error if the solver has not
   converged.

#### Return values:
 - `::Float64`: `NaN`, in place of the energy, which `exp_solver` does not compute.
 - `::ITensor`: Exponentiated `ITensor`.
"""
function exp_solver(env, phi0::ITensor,
                    time_step::Union{Float64, ComplexF64};
                    kwargs...)::Tuple{Float64, ITensor}
    solver_kwargs = (;
                     ishermitian = get(kwargs, :ishermitian, true),
                     tol = get(kwargs, :solver_tol, 1e-12),
                     krylovdim = get(kwargs, :solver_krylovdim, 30),
                     maxiter = get(kwargs, :solver_maxiter, 100),
                     verbosity = get(kwargs, :solver_outputlevel, 0),
                     eager = get(kwargs, :solver_eager, true),
                     )
    psi, info = exponentiate(env, time_step, phi0; solver_kwargs...)

    check_conv = get(kwargs, :solver_check_convergence, true)
    if check_conv && info.converged < 1
        error("`exp_solver()`: Not converged !!")
    end

    return NaN, psi
end

#################################################################################

# All the options of the MPS functions that are passed down through `kwargs...`
const _mps_options = Set([:time_step, :normalize, :maxdim, :mindim, :cutoff, :svd_alg,
                          :noise, :reverse_step, :outputlevel,
                          :energy_err_goal, :entropy_err_goal,
                          :eigthreshold, :extendat, :dynamic_threshold,
                          :extension_krylovdim, :extension_applyH_cutoff,
                          :extension_applyH_maxdim, :extension_applyH_oversample,
                          :extension_applyH_sketch_cutoff,
                          :extension_cutoff, :extension_maxdim,
                          :ishermitian, :solver_tol, :solver_krylovdim, :solver_maxiter,
                          :solver_outputlevel, :solver_eager, :solver_check_convergence,
                          :solver_which_eigenvalue])

# All the options of the LFTN functions that are passed down through `kwargs...`
const _lftn_options = Set([:time_step, :normalize, :maxdim, :mindim, :cutoff, :svd_alg,
                          :noise, :reverse_step, :expand_dim, :max_expand_dim,
                          :expand_numiter, :sweeppath,
                          :linkwise_maxdim, :outputlevel, :energy_err_goal,
                          :extension_krylovdim, :extension_applyH_cutoff,
                          :extension_applyH_maxdim, :extension_applyH_oversample,
                          :extension_applyH_sketch_cutoff,
                          :extension_applyH_operator_cutoff,
                          :extension_applyH_cache_operator,
                          :extension_cutoff, :extension_maxdim,
                          :ishermitian, :solver_tol, :solver_krylovdim, :solver_maxiter,
                          :solver_outputlevel, :solver_eager, :solver_check_convergence,
                          :solver_which_eigenvalue])

# The options of the unit-cell (infinite) MPS, one set per layer. The gauge fixing
# (`UnitCellMPS` from a cell, `mixed_gauge!`):
const _gauge_options = Set([:gauge_tol, :gauge_maxiter, :check_injective])

# VUMPS: the update of one site (`vumps_update_site`), the iterations (`vumps_iteration!`,
# which also compute the environments and fix the gauge), and the drivers `vumps!` and `vumps`
const _vumps_site_options = Set([:regauge_alg, :ishermitian, :solver_tol, :solver_krylovdim,
                                 :solver_maxiter, :solver_outputlevel, :solver_eager,
                                 :solver_check_convergence])
const _vumps_options = union(_vumps_site_options,
                             Set([:update, :envs_tol, :gauge_tol, :gauge_maxiter]))
const _vumps_driver_options = union(_vumps_options, Set([:outputlevel, :force_regauge]))

# iDMRG: `update_position!`, `fullsweep!` and `idmrg!` (each passes its options on to the one
# before); `idmrg!` takes `maxdim`, `cutoff` and `noise` from `DMRGParams`
const _idmrg_update_options = Set([:normalize, :svd_alg, :maxdim, :mindim, :cutoff, :noise,
                                   :ishermitian, :solver_tol, :solver_krylovdim,
                                   :solver_maxiter, :solver_outputlevel, :solver_eager,
                                   :solver_check_convergence, :solver_which_eigenvalue])
const _idmrg_sweep_options = union(_idmrg_update_options, Set([:outputlevel, :optimize]))
const _idmrg_driver_options = union(_idmrg_update_options,
                                    Set([:outputlevel, :energy_err_goal, :entropy_err_goal,
                                         :nsweeps_check, :num_env_sweeps, :norm_tol,
                                         :envs_tol, :regauge_alg]))

# User-defined solvers may have their own options, so check only for the built-in ones. With
# `pairing = true`, also check that `time_step` is given with `exp_solver` and only with it;
# the functions that do not pass the options on to the solver as they are use `false`.
function _check_options(fname::String, solver, kwargs,
                        options::Set{Symbol} = _mps_options; pairing::Bool = true)::Nothing
    (solver == eig_solver || solver == exp_solver) || return nothing
    # The penalty states and their weight are given to `StateEnvs` (or `dmrg1`, `dmrg2`); a
    # user-defined solver may have an option of its own called `weight`
    haskey(kwargs, :weight) &&
        error("`$fname()`: `weight` needs penalty states, which are given to `StateEnvs` !!")
    _check_known_options(fname, kwargs, options)
    pairing || return nothing
    timed = !isnothing(get(kwargs, :time_step, nothing))
    if solver == eig_solver
        # The options of time evolution would send `eig_solver` into the TDVP updates
        timed && error("`$fname()`: `time_step` needs `exp_solver`, not `eig_solver` !!")
        get(kwargs, :reverse_step, false) &&
            error("`$fname()`: `reverse_step` needs `exp_solver`, not `eig_solver` !!")
    else
        timed || error("`$fname()`: `exp_solver` needs a `time_step` !!")
    end
    return nothing
end

#################################################################################

# Unknown options (names not in `allowed`) are an error
function _check_known_options(fname::String, kwargs, allowed)::Nothing
    for key in keys(kwargs)
        key in allowed || error("`$fname()`: Unknown option `$key` !!")
    end
    return nothing
end

#################################################################################

# Options that a function accepts in general, but that would have no effect here
function _reject_options(fname::String, kwargs, keys, why::String)::Nothing
    for key in keys
        haskey(kwargs, key) && error("`$fname()`: `$key` $why !!")
    end
    return nothing
end

# The options of Global Subspace Expansion
const _gse_options = (:extension_krylovdim, :extension_applyH_cutoff, :extension_applyH_maxdim,
                      :extension_applyH_oversample, :extension_applyH_sketch_cutoff,
                      :extension_applyH_operator_cutoff, :extension_applyH_cache_operator,
                      :extension_cutoff, :extension_maxdim)

# The options of the dynamic sweeps of an MPS (`dynamic_fullsweep!`)
const _dynamic_options = (:extendat, :eigthreshold, :dynamic_threshold)

# The named arguments `kwargs` without the options `keys`, to pass on to another function
_without_options(kwargs, keys) = (k => v for (k, v) in pairs(kwargs) if !(k in keys))

#################################################################################

# The weight of the penalty states of excited states must be positive and finite (not `NaN`)
function _check_weight(fname::String, weight::Real)::Nothing
    if !(0 < weight < Inf)
        error("`$fname()`: `weight` must be > 0 (value passed was `weight=$weight`) !!")
    end
    return nothing
end

# The weight of the penalty states given to `dmrg1` or `dmrg2`, which has no default
function _penalty_weight(fname::String, kwargs)::Real
    haskey(kwargs, :weight) || error("`$fname()`: Penalty states need `weight` !!")
    _check_weight(fname, kwargs[:weight])
    return kwargs[:weight]
end

#################################################################################

# `tdvpsweep!` sets the time step of each half sweep and always evolves backward
function _check_tdvp_options(kwargs)::Nothing
    for key in (:time_step, :reverse_step)
        haskey(kwargs, key) &&
            error("`tdvpsweep!()`: `$key` is set by `tdvpsweep!` and cannot be given !!")
    end
    return nothing
end

#################################################################################
