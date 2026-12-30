#################################################################################

"""
    function dmrg!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, params::DMRGParams;
                   kwargs...)

Runs the DMRG stages of `params` on the loop-free network in `sysenv`, in place, with
single-site updates, and returns the data of the sweeps.

With noise, the links grow by subspace expansion, and they are truncated with `maxdim` and
`cutoff`. Without noise, they cannot grow, and only `maxdim` truncates them. A stage that
raises `maxdim` without noise prints a warning.

#### Arguments:
 - `sysenv::StateEnvs`: Holds the network and its environments. Modified.
 - `params::DMRGParams`: The stages of the sweeps. They set `maxdim`, `cutoff` and `noise`,
   which cannot be given as named arguments.

#### Named arguments and their default values:
 - `sweeppath::Vector{LFTNNode} = default_sweeppath(psi)`: The nodes in the order of the
   first half sweep. The second half sweep follows the reverse order. It must contain every
   node of the network once and no other node.
 - `normalize::Bool = true`: Whether to normalize after each update.
 - `mindim::Int = 1`: Minimum bond dimension after SVD truncation.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.
 - `outputlevel::Int = 1`: `0` prints nothing, `1` prints after every sweep, and `2` after
   every update.
 - `expand_dim`, `max_expand_dim`, `expand_numiter` and `linkwise_maxdim`: The options of
   the subspace expansion; see
   [`fullsweep!`](@ref fullsweep!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any, ::SweepData)).

#### Convergence criteria:
A sweep counts as without noise if its noise is below `100 * Float64_threshold()`. There is
no `entropy_err_goal`, since a network has no middle bond.
 - `energy_err_goal::Union{Nothing, Float64} = nothing`: Ends the current stage when the
   energy changes by less than this between two consecutive sweeps of the stage, both
   without noise.

#### Named arguments of the solver and their default values:
See [`eig_solver`](@ref).
 - `ishermitian::Bool = true`.
 - `solver_tol::Float64 = 1e-12`.
 - `solver_krylovdim::Int = 5`.
 - `solver_maxiter::Int = 2`.
 - `solver_outputlevel::Int = 0`: See `verbosity` in KrylovKit.jl.
 - `solver_eager::Bool = false`.
 - `solver_check_convergence::Bool = false`: Whether to raise an error if the solver has
   not converged.
 - `solver_which_eigenvalue::Symbol = :SR`: Which eigenvalue to find: `:SR` for the
   smallest real part, `:LR` for the largest.

#### Return values:
 - `::SweepData`: The data of all sweeps. Only `sweepcount`, `maxchi`, `energy` and
   `maxtruncerr` are filled.

#### Example:
    # psi0: an LFTN or a BTTN; H: an LFTNO, a BTTNO or a CouplingModel
    sysenv = StateEnvs(psi0, H)

    params = DMRGParams(; maxdim = [32, 64],
                        nsweeps = [5, 5],
                        cutoff = 1e-12,
                        noise = [1e-3, 1e-5],
                        disable_noise_after = [4, 4])

    swdata = dmrg!(sysenv, params)

    energy = swdata.energy[end]
    psi = getpsi(sysenv)
"""
function dmrg!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, params::DMRGParams;
               kwargs...)::SweepData

    _check_dmrg_params(params, "dmrg!")
    _check_options("dmrg!", eig_solver, kwargs, _lftn_options)
    _check_schedule_options("dmrg!", kwargs)
    _reject_options("dmrg!", kwargs, _gse_options,
                    "is an option of `krylov_extend!`, which `dmrg!` does not call")

    outputlevel = get(kwargs, :outputlevel, 1)
    enerrgoal = get(kwargs, :energy_err_goal, nothing)
    sweeppath::Vector{LFTNNode} = get(() -> default_sweeppath(sysenv.psi), kwargs, :sweeppath)

    swdata = SweepData()

    for ii = 1 : length(params.nsweeps)
        maxdim = params.maxdim[ii]
        cutoff = params.cutoff[ii]
        noise = params.noise[ii]

        # Single-site updates cannot grow the bonds without noise
        prevmaxdim = ii == 1 ? maxlinkdim(sysenv.psi) : params.maxdim[ii-1]
        _warn_stage_growth("dmrg!", params, ii, prevmaxdim)
        outputlevel > 0 && _print_stage("DMRG", params, ii)

        quiet_sweeps = 0
        for jj = 1 : params.nsweeps[ii]
            quiet_sweeps = _noiseless(noise) ? quiet_sweeps + 1 : 0

            enerr, _ = fullsweep!(sysenv, eig_solver, swdata;
                               maxdim = maxdim,
                               cutoff = cutoff,
                               noise = noise,
                               kwargs...,
                               sweeppath = sweeppath)

            if quiet_sweeps >= 2 && _goals_met(enerr, nothing, enerrgoal, nothing)
                outputlevel > 0 && _print_goal_met("DMRG", params, ii, swdata.sweepcount)
                break
            end
            noise = _next_noise(noise, params, ii, jj, swdata.sweepcount, outputlevel)
        end
    end
    return swdata
end

#################################################################################

"""
    function dmrg1(psi0::AbstractLFTN, H::Union{CouplingModel, AbstractLFTNO},
                   params::DMRGParams; kwargs...)
    function dmrg1(psi0::AbstractLFTN, H::Union{CouplingModel, AbstractLFTNO},
                   Ms::Vector{<:AbstractLFTN}, params::DMRGParams; kwargs...)

Finds the ground state of `H` by single-site DMRG, starting from the loop-free network
`psi0`, and returns the energy and the state. With the penalty states `Ms`, it finds an
excited state instead: the ground state of `H` plus `weight` times the projector onto each
penalty state. It runs
[`dmrg!`](@ref dmrg!(::StateEnvs{<:AbstractLFTNProjEnv}, ::DMRGParams)).

The links grow only while the noise is on, by subspace expansion, so a stage that raises
`maxdim` needs noise.

#### Arguments:
 - `psi0::AbstractLFTN`: The initial network, an `LFTN` or a `BTTN` (not changed). With QNs,
   its symmetry sector is kept.
 - `H::Union{CouplingModel, AbstractLFTNO}`: The Hamiltonian: a `CouplingModel`, or an
   `LFTNO` or a `BTTNO` with the structure of `psi0`.
 - `Ms::Vector{<:AbstractLFTN}`: The penalty states, for an excited state. With QNs, they
   must be in the symmetry sector of `psi0`.
 - `params::DMRGParams`: The stages of the sweeps. They set `maxdim`, `cutoff` and `noise`,
   which cannot be given as named arguments.

#### Named arguments and their default values:
 - `weight::Real` (required with `Ms`, `> 0`): Weight of the penalty projectors. It has no
   default, and without `Ms` it must not be given.
 - The other named arguments, the convergence criterion and the options of the solver are
   those of [`dmrg!`](@ref dmrg!(::StateEnvs{<:AbstractLFTNProjEnv}, ::DMRGParams)), with
   the same defaults.

#### Return values:
 - `::Union{Float64, ComplexF64}`: The energy. It is complex if `ishermitian == false`.
 - `::AbstractLFTN`: The optimized state, of the same type as `psi0`.

#### Example:
    sites = siteinds("S=1/2", N; conserve_qns = true)
    psi0 = random_bttn(sites; linkdims = 32, qn = QN("Sz", 0))
    H = BTTNO(os, psi0)

    # noise in every stage: the links grow only with noise
    params = DMRGParams(; maxdim = [32, 64],
                        nsweeps = [5, 5],
                        cutoff = 1e-12,
                        noise = [1e-3, 1e-5],
                        noisedecay = 2.0,
                        disable_noise_after = [4, 4])

    energy, psi = dmrg1(psi0, H, params)

    # first excited state
    energy1, psi1 = dmrg1(psi0, H, [psi], params; weight = 10.0)
"""
function dmrg1(psi0::AbstractLFTN, H::Union{CouplingModel, AbstractLFTNO},
               params::DMRGParams;
               kwargs...)::Tuple{Union{Float64, ComplexF64}, AbstractLFTN}
    _reject_options("dmrg1", kwargs, (:weight,), "needs penalty states")
    sysenv = StateEnvs(psi0, H)
    swdata = dmrg!(sysenv, params; kwargs...)
    return swdata.energy[end], sysenv.psi
end

function dmrg1(psi0::AbstractLFTN, H::Union{CouplingModel, AbstractLFTNO},
               Ms::Vector{<:AbstractLFTN}, params::DMRGParams;
               kwargs...)::Tuple{Union{Float64, ComplexF64}, AbstractLFTN}
    weight = _penalty_weight("dmrg1", kwargs)
    sysenv = StateEnvs(psi0, H, Ms; weight)
    # `weight` belongs to the `StateEnvs`, not to the sweeps
    swdata = dmrg!(sysenv, params; (k => v for (k, v) in kwargs if k != :weight)...)
    return swdata.energy[end], sysenv.psi
end

#################################################################################
