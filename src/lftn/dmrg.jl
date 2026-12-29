#################################################################################

"""
    function dmrg!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, params::DMRGParams;
                   kwargs...)

Performs single-site DMRG of a loop-free tensor network. Without noise the bond dimensions
cannot grow; with noise they grow by subspace expansion.

#### Arguments:
 - `sysenv::StateEnvs`: Holds the network and its environments. Modified.
 - `params::DMRGParams`: The stages of the sweeps. `cutoff` is used only in sweeps with
   noise; without noise, only `maxdim` truncates the bonds.

#### Named arguments and their default values:
 - `sweeppath::Vector{LFTNNode} = default_sweeppath(psi)`: The nodes in the order of the
   first half sweep; the second half sweep follows the reverse order. Must contain every
   node of the network once, and no other node.
 - `normalize::Bool = true`: Whether to normalize after update.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.
 - `outputlevel::Int = 1`: `0` prints nothing, `1` prints after every sweep, and `2` after
   every update.
 - The options of the subspace expansion, see
   [`fullsweep!`](@ref fullsweep!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any, ::SweepData)).

`maxdim`, `cutoff` and `noise` are set by `params`; giving them as named arguments is an
error.

#### Convergence criteria:
 - `energy_err_goal::Union{Nothing, Float64} = nothing`: Ends the current stage when the
   energy changes by less than this between two consecutive sweeps of the same stage,
   both without noise (below `100 * Float64_threshold()`).

#### Named arguments of the solver and their default values:
See the documentation of KrylovKit.jl.
 - `ishermitian::Bool = true`.
 - `solver_tol::Float64 = 1000 * Float64_threshold()` (`1e-12` by default).
 - `solver_krylovdim::Int = 5`.
 - `solver_maxiter::Int = 2`.
 - `solver_outputlevel::Int = 0`: See `verbosity` in KrylovKit.jl.
 - `solver_eager::Bool = false`.
 - `solver_check_convergence::Bool = false`: Raise an error if the solver has not
   converged.
 - `solver_which_eigenvalue::Symbol = :SR`: Which eigenvalue to target (see `which` in
   `eigsolve` of KrylovKit.jl); `:LR` targets the largest.

#### Return values:
 - `::SweepData`: The data of all sweeps. Only `sweepcount`, `maxchi`, `energy` and
   `maxtruncerr` are filled.

#### Example:
    # psi0: an LFTN or a BTTN; H: an LFTNO, a BTTNO or a CouplingModel
    sysenv = StateEnvs(psi0, H)
    params = DMRGParams(; maxdim = [32, 64], nsweeps = [5, 5], cutoff = 1e-12,
                        noise = [1e-3, 1e-5], disable_noise_after = [4, 4])
    swdata = dmrg!(sysenv, params)
    psi = getpsi(sysenv)
"""
function dmrg!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, params::DMRGParams;
               kwargs...)::SweepData

    _check_dmrg_params(params, "dmrg!")
    _check_options("dmrg!", eig_solver, kwargs, _lftn_options)
    for key in (:maxdim, :cutoff, :noise)
        haskey(kwargs, key) &&
            error("`dmrg!()`: `$key` must be given in `DMRGParams`, not as an option !!")
    end
    _reject_options("dmrg!", kwargs, _gse_options,
                    "is an option of `krylov_extend!`, which `dmrg!` does not call")

    outputlevel = get(kwargs, :outputlevel, 1)
    enerrgoal = get(kwargs, :energy_err_goal, nothing)
    sweeppath::Vector{LFTNNode} = get(() -> default_sweeppath(sysenv.psi), kwargs, :sweeppath)

    swdata = SweepData()

    for ii = 1 : length(params.nsweeps)
        errGoalMet = false
        maxdim = params.maxdim[ii]
        cutoff = params.cutoff[ii]
        noise = params.noise[ii]
        noisedecay = params.noisedecay[ii]
        disable_noise_after = params.disable_noise_after[ii]

        # Single-site updates cannot grow the bonds without noise
        prevmaxdim = ii == 1 ? maxlinkdim(sysenv.psi) : params.maxdim[ii-1]
        if abs(noise) < 100 * Float64_threshold() && maxdim > prevmaxdim
            @warn "`dmrg!()`: Stage $ii raises `maxdim` to $maxdim without noise. The bonds cannot grow without noise !!"
        end

        if outputlevel > 0
            @printf("-----------------------------------------------------------------------------------\n")
            @printf("DMRG level=%d => maxdim=%d, nsweeps=%d, cutoff=%0.2E\n",
                    ii, maxdim, params.nsweeps[ii], cutoff)
            @printf("DMRG level=%d => noise=%0.2E, noisedecay=%0.3f, disable_noise_after=%d\n",
                    ii, noise, noisedecay, disable_noise_after)
            @printf("-----------------------------------------------------------------------------------\n")
            flush(stdout)
        end

        quiet_sweeps = 0
        for jj = 1 : params.nsweeps[ii]
            quiet_sweeps = noise < 100 * Float64_threshold() ? quiet_sweeps + 1 : 0

            enerr, _ = fullsweep!(sysenv, eig_solver, swdata;
                               maxdim=maxdim,
                               cutoff=cutoff,
                               noise=noise,
                               kwargs...,
                               sweeppath=sweeppath)

            if !isnothing(enerrgoal)
                errGoalMet = (abs(enerr) < abs(enerrgoal))
            end

            if quiet_sweeps >= 2 && errGoalMet
                if outputlevel > 0
                    @printf("-----------------------------------------------------------------------------------\n")
                    @printf("Error goal for maxdim=%d met at sweep %d \n",
                            params.maxdim[ii], swdata.sweepcount)
                    if ii != length(params.nsweeps)
                        @printf("Continuing with maxdim=%d \n",
                                params.maxdim[ii+1])
                    else
                        @printf("DMRG Finished !! \n")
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
    return swdata
end

#################################################################################

"""
    function dmrg1(psi0::AbstractLFTN, H::Union{CouplingModel, AbstractLFTNO},
                   params::DMRGParams; kwargs...)
    function dmrg1(psi0::AbstractLFTN, H::Union{CouplingModel, AbstractLFTNO},
                   Ms::Vector{<:AbstractLFTN}, params::DMRGParams; kwargs...)

Performs single-site DMRG of a loop-free tensor network. An `LFTNO` or `BTTNO` must have the
structure of `psi0`. `Ms` are the penalty states for excited states; with QNs, they must be
in the symmetry sector of `psi0`. All other details are the same as in
[`dmrg!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, params::DMRGParams; kwargs...)`](@ref).

#### Named arguments and their default values:
 - `weight::Real` (required with `Ms`, `> 0`): Weight of the penalty states. It has no
   default, and without `Ms` it must not be given.

#### Return values:
 - `::Union{Float64, ComplexF64}`: Energy. It is complex if `ishermitian == false`.
 - `::AbstractLFTN`: The optimized state, of the same type as `psi0`.

#### Example:
    sites = siteinds("S=1/2", N; conserve_qns = true)
    psi0 = random_bttn(sites; linkdims = 8, qn = QN("Sz", 0))
    H = BTTNO(os, psi0)
    params = DMRGParams(; maxdim = [32, 64], nsweeps = [5, 5], cutoff = 1e-12,
                        noise = [1e-3, 1e-5], noisedecay = 2.0,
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
