#################################################################################

"""
    function dmrg!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, params::DMRGParams;
                   kwargs...)

Performs single-site DMRG of a loop-free tensor network. Without noise the bond dimensions
cannot grow; with noise they grow by subspace expansion.

#### Arguments:
 - `sysenv::StateEnvs` holding an `AbstractLFTN`.
 - `params::DMRGParams`. `cutoff` is used only in sweeps with noise; without noise, only
   `maxdim` truncates the bonds.

#### Named arguments and their default values:
 - `sweeppath::Vector{LFTNNode} = default_sweeppath(psi)`: The path to be followed during a
   (half)sweep. Must contain every node of the network once.
 - `normalize::Bool = true`: Whether to normalize after update.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.
 - `outputlevel::Int = 1`: `0` prints nothing, `1` prints after every sweep, and `2` after
   every update.
 - The options of the subspace expansion, see
   [`fullsweep!`](@ref fullsweep!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any, ::SweepData)).

`maxdim`, `cutoff` and `noise` are set by `params`; giving them as named arguments is an
error.

#### Convergence criteria:
 - `energyErrGoal::Union{Nothing, Float64} = nothing`: DMRG (at a particular stage) stops
   when the energy difference between two consecutive sweeps falls below this threshold,
   and DMRG moves to the next stage. `noise` must be below `Float64_threshold()` to trigger
   this early stopping.

#### Named arguments of the solver and their default values:
See the documentation of KrylovKit.jl.
 - `ishermitian::Bool = true`.
 - `solver_tol::Float64 = 1E-14`.
 - `solver_krylovdim::Int = 5`.
 - `solver_maxiter::Int = 2`.
 - `solver_outputlevel::Int = 0`: See `verbosity` in KrylovKit.jl.
 - `solver_eager::Bool = false`.
 - `solver_check_convergence::Bool = false`: Raise an error if the solver has not
   converged.
 - `solver_which_eigenvalue::Symbol = :SR`: Which eigenvalue to target (see `which` in
   `eigsolve` of KrylovKit.jl); `:LR` targets the largest.

#### Return values:
 - `::SweepData`: The data of all sweeps. Only `sweepcount`, `maxchi`, `energy` and `maxtruncerr`
   are filled.

#### Example:
    # psi0: an LFTN or a BTTN; H: an LFTNO, a BTTNO or a CouplingModel
    sysenv = StateEnvs(psi0, H)
    params = DMRGParams(; maxdim = [32, 64], nsweeps = [5, 5], cutoff = 1e-12,
                        noise = [1e-3, 1e-5])
    swdata = dmrg!(sysenv, params)
    psi = getpsi(sysenv)
"""
function dmrg!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, params::DMRGParams;
               kwargs...)::SweepData

    _check_options("dmrg!", eig_solver, kwargs, _lftn_options)
    for key in (:maxdim, :cutoff, :noise)
        haskey(kwargs, key) &&
            error("`dmrg!()`: `$key` must be given in `DMRGParams`, not as an option !!")
    end
    _reject_options("dmrg!", kwargs, _gse_options,
                    "is an option of `krylov_extend!`, which `dmrg!` does not call")

    outputlevel = get(kwargs, :outputlevel, 1)
    enerrgoal = get(kwargs, :energyErrGoal, nothing)
    sweeppath::Vector{LFTNNode} = get(() -> default_sweeppath(sysenv.psi), kwargs, :sweeppath)

    swdata = SweepData()

    for ii = 1 : length(params.nsweeps)
        errGoalMet = false
        maxdim = params.maxdim[ii]
        cutoff = params.cutoff[ii]
        noise = params.noise[ii]
        noisedecay = params.noisedecay[ii]
        disable_noise_after = params.disable_noise_after[ii]

        # One-site updates cannot grow the bonds without noise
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

        for jj = 1 : params.nsweeps[ii]

            enerr = fullsweep!(sysenv, eig_solver, swdata;
                               maxdim=maxdim,
                               cutoff=cutoff,
                               noise=noise,
                               kwargs...,
                               sweeppath=sweeppath)

            if !isnothing(enerrgoal)
                errGoalMet = (abs(enerr) < abs(enerrgoal))
            end

            if errGoalMet && abs(noise) < Float64_threshold()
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
structure of `psi0`. `Ms` are the penalty states for
excited states, and need `weight > 0`. All other details are the same as in
[`dmrg!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, params::DMRGParams; kwargs...)`](@ref).

#### Return values:
 - `::Union{Float64, ComplexF64}`: Energy. It is complex if `ishermitian == false`.
 - `::AbstractLFTN`: The optimized state, of the same type as `psi0`.

#### Example:
    sites = siteinds("S=1/2", N; conserve_qns = true)
    psi0 = random_bttn(sites; linkdims = 8, qn = QN("Sz", 0))
    H = BTTNO(os, psi0)
    params = DMRGParams(; maxdim = [32, 64], nsweeps = [5, 5], cutoff = 1e-12,
                        noise = [1e-3, 1e-5], noisedecay = 2.0)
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
    weight::Float64 = get(kwargs, :weight, -1.0)
    sysenv = StateEnvs(psi0, H, Ms; weight)
    swdata = dmrg!(sysenv, params; kwargs...)
    return swdata.energy[end], sysenv.psi
end

#################################################################################
