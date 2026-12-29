
#################################################################################

"""
    mutable struct DMRGParams
        maxdim::Vector{Int}
        nsweeps::Vector{Int}
        cutoff::Vector{Float64}
        noise::Vector{Float64}
        noisedecay::Vector{Float64}
        disable_noise_after::Vector{Int}
    end

Holds parameters to control DMRG sweeps of an MPS or a loop-free tensor network.
 - `maxdim::Vector{Int}`: Maximum bond dimension in each stage of DMRG.
 - `nsweeps::Vector{Int}`: Number of sweeps to be performed in each stage of DMRG.
 - `cutoff::Vector{Float64}`: Cutoff for SVD truncation in each stage of DMRG.
 - `noise::Vector{Float64}`: Noise level in each stage of DMRG.
 - `noisedecay::Vector{Float64}`: Decay of noise level at each stage of DMRG.
   Noise is divided by `noisedecay` after each sweep.
 - `disable_noise_after::Vector{Int}`: Switch off noise after this many sweeps at each
   stage of DMRG. A value below `1` never switches the noise off.

All vectors must have the same nonzero length. Each stage needs a positive `maxdim`
and `nsweeps`, finite nonnegative `cutoff` and `noise`, and finite positive `noisedecay`.
"""
mutable struct DMRGParams
    maxdim::Vector{Int}
    nsweeps::Vector{Int}
    cutoff::Vector{Float64}
    noise::Vector{Float64}
    noisedecay::Vector{Float64}
    disable_noise_after::Vector{Int}

    function DMRGParams(maxdim, nsweeps, cutoff, noise, noisedecay, disable_noise_after)
        params = new(maxdim, nsweeps, cutoff, noise, noisedecay, disable_noise_after)
        _check_dmrg_params(params)
        return params
    end
end

#################################################################################

# Check again before the sweeps, since the user may have changed the vectors. `fname` is the
# function that reports the error.
function _check_dmrg_params(params::DMRGParams, fname::String = "DMRGParams")::Nothing
    if !(length(params.maxdim) == length(params.nsweeps) == length(params.cutoff) ==
         length(params.noise) == length(params.noisedecay) == length(params.disable_noise_after))
        error("`$fname()`: Size mismatch in input vectors. Give one entry per stage !!")
    end
    isempty(params.nsweeps) && error("`$fname()`: At least one stage is required !!")
    for ii = 1 : length(params.nsweeps)
        params.maxdim[ii] > 0 || error("`$fname()`: `maxdim` must be positive at stage $ii !!")
        params.nsweeps[ii] > 0 || error("`$fname()`: `nsweeps` must be positive at stage $ii !!")
        0 <= params.cutoff[ii] < Inf ||
            error("`$fname()`: `cutoff` must be finite and nonnegative at stage $ii !!")
        0 <= params.noise[ii] < Inf ||
            error("`$fname()`: `noise` must be finite and nonnegative at stage $ii !!")
        0 < params.noisedecay[ii] < Inf ||
            error("`$fname()`: `noisedecay` must be finite and positive at stage $ii !!")
    end
    return nothing
end

#################################################################################

"""
    function Base.copy(params::DMRGParams)

Shallow copy of `DMRGParams`.
"""
Base.copy(params::DMRGParams) = DMRGParams(Base.copy(params.maxdim),
                                           Base.copy(params.nsweeps),
                                           Base.copy(params.cutoff),
                                           Base.copy(params.noise),
                                           Base.copy(params.noisedecay),
                                           Base.copy(params.disable_noise_after))

#################################################################################

"""
    function Base.show(io::IO, params::DMRGParams)

Prints the number of stages of a `DMRGParams`, and, in the REPL, the parameters of each stage.
"""
Base.show(io::IO, params::DMRGParams) =
    print(io, "DMRGParams with ", length(params.maxdim),
          length(params.maxdim) == 1 ? " stage" : " stages")

function Base.show(io::IO, ::MIME"text/plain", params::DMRGParams)
    show(io, params)
    rows = [["stage", "maxdim", "nsweeps", "cutoff", "noise", "noisedecay",
             "disable_noise_after"]]
    for ii = 1 : length(params.maxdim)
        push!(rows, [string(ii), string(params.maxdim[ii]), string(params.nsweeps[ii]),
                     string(params.cutoff[ii]), string(params.noise[ii]),
                     string(params.noisedecay[ii]), string(params.disable_noise_after[ii])])
    end
    widths = [maximum(length(row[jj]) for row in rows) for jj = 1 : length(rows[1])]
    for row in rows
        print(io, "\n ")
        for jj = 1 : length(row)
            print(io, " ", jj == length(row) ? row[jj] : rpad(row[jj], widths[jj]))
        end
    end
end

#################################################################################

"""
    function DMRGParams(; maxdim::Vector{Int}, nsweeps::Vector{Int},
                         cutoff::Union{Vector{<:Real}, Real} = Float64_threshold(),
                         noise::Union{Vector{<:Real}, Real} = 0.0,
                         noisedecay::Union{Vector{<:Real}, Real} = 1.0,
                         disable_noise_after::Union{Vector{Int}, Int} = -1)

Constructor for `DMRGParams`. Takes only named arguments.

#### Named arguments and their default values:
 - `maxdim::Vector{Int}` (required): Maximum bond dimension in each stage of DMRG.
 - `nsweeps::Vector{Int}` (required): Number of sweeps in each stage of DMRG.
 - `cutoff::Union{Vector{<:Real}, Real} = Float64_threshold()`: Cutoff for SVD truncation
   in each stage of DMRG. A number is used for every stage.
 - `noise::Union{Vector{<:Real}, Real} = 0.0`: Noise level in each stage of DMRG.
   A number is used for every stage.
 - `noisedecay::Union{Vector{<:Real}, Real} = 1.0`: Decay of the noise in each stage of
   DMRG: the noise is divided by `noisedecay` after each sweep. A number is used for every
   stage.
 - `disable_noise_after::Union{Vector{Int}, Int} = -1`: Switches off the noise after this
   many sweeps in each stage of DMRG. A value below `1`, e.g., the default `-1`, never switches
   the noise off. A number is used for every stage.

#### Example:
    # 5 sweeps with maxdim = 32, then 5 sweeps with maxdim = 64;
    # noise 1e-4 in the first stage, halved after each sweep and switched off after 3 sweeps
    params = DMRGParams(; maxdim = [32, 64], nsweeps = [5, 5], cutoff = 1e-12,
                        noise = [1e-4, 0.0], noisedecay = 2.0,
                        disable_noise_after = [3, -1])
"""
function DMRGParams(;maxdim::Vector{Int}, nsweeps::Vector{Int},
                    cutoff::Union{Vector{<:Real}, Real} = Float64_threshold(),
                    noise::Union{Vector{<:Real}, Real} = 0.0,
                    noisedecay::Union{Vector{<:Real}, Real} = 1.0,
                    disable_noise_after::Union{Vector{Int}, Int} = -1)

    cutoffVec = typeof(cutoff) <: Real ?
        fill(Float64(cutoff), length(nsweeps)) : Float64.(cutoff)

    noiseVec = typeof(noise) <: Real ?
        fill(Float64(noise), length(nsweeps)) : Float64.(noise)

    noisedecayVec = typeof(noisedecay) <: Real ?
        fill(Float64(noisedecay), length(nsweeps)) : Float64.(noisedecay)

    disable_noise_afterVec = typeof(disable_noise_after) == Int ?
        fill(disable_noise_after, length(nsweeps)) : disable_noise_after

    return DMRGParams(maxdim, nsweeps, cutoffVec,
                      noiseVec, noisedecayVec, disable_noise_afterVec)
end

#################################################################################

"""
    function dmrg!(sysenv::StateEnvs{<:ProjEnv}, params::DMRGParams, nsite::Int;
                   kwargs...)

Runs the DMRG stages of `params` on `sysenv`, in place, with single-site (`nsite = 1`) or
two-site (`nsite = 2`) updates. Single-site updates grow the bonds only while the noise is
on: with `nsite = 1`, a stage that raises `maxdim` without noise prints a warning.

#### Arguments:
 - `sysenv::StateEnvs`: Holds the MPS and its environments. Modified.
 - `params::DMRGParams`: The stages of the sweeps.
 - `nsite::Int`: `1` for single-site updates, `2` for two-site updates.

#### Named arguments and their default values:
 - `normalize::Bool = true`: Whether to normalize after update.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.
 - `outputlevel::Int = 1`: `0` prints nothing, `1` prints after every sweep, and `2` after
   every update.

`maxdim`, `cutoff` and `noise` are set by `params`; giving them as named arguments is an
error.

#### Convergence criteria:
 - `energy_err_goal::Union{Nothing, Float64} = nothing`: Ends the current stage when the
   energy changes by less than this between two consecutive sweeps of the same stage,
   both without noise (below `100 * Float64_threshold()`).
 - `entropy_err_goal::Union{Nothing, Float64} = nothing`: Ends the current stage when the
   entanglement entropy of the middle bond changes by less than this between two consecutive
   sweeps of the same stage, both without noise.
When both are given, both conditions must hold.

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
 - `::SweepData`: The data of all sweeps.

#### Example:
    sysenv = StateEnvs(psi0, H)
    swdata = dmrg!(sysenv, params, 2)         # two-site updates
    params1 = DMRGParams(; maxdim = [64], nsweeps = [4], cutoff = 1e-12)
    swdata = dmrg!(sysenv, params1, 1)        # then single-site updates without noise
    energy = swdata.energy[end]
    psi = getpsi(sysenv)
"""
function dmrg!(sysenv::StateEnvs{<:ProjEnv}, params::DMRGParams, nsite::Int;
               kwargs...)::SweepData

    _check_dmrg_params(params, "dmrg!")
    _check_options("dmrg!", eig_solver, kwargs)
    for key in (:maxdim, :cutoff, :noise)
        haskey(kwargs, key) &&
            error("`dmrg!()`: `$key` must be given in `DMRGParams`, not as an option !!")
    end
    _reject_options("dmrg!", kwargs, _dynamic_options, "is an option of the dynamic sweeps only")
    _reject_options("dmrg!", kwargs, _gse_options,
                    "is an option of `krylov_extend!`, which `dmrg!` does not call")

    outputlevel = get(kwargs, :outputlevel, 1)
    enerrgoal = get(kwargs, :energy_err_goal, nothing)
    enterrgoal = get(kwargs, :entropy_err_goal, nothing)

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
        if nsite == 1 && abs(noise) < 100 * Float64_threshold() && maxdim > prevmaxdim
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

            enerr, enterr = fullsweep!(sysenv, eig_solver, nsite, swdata;
                                       maxdim=maxdim,
                                       cutoff=cutoff,
                                       noise=noise,
                                       kwargs...)

            if !isnothing(enerrgoal) ||  !isnothing(enterrgoal)
                if !isnothing(enerrgoal) &&  !isnothing(enterrgoal)
                    errGoalMet = (abs(enerr) < abs(enerrgoal)) && (abs(enterr) < abs(enterrgoal))
                elseif !isnothing(enerrgoal)
                    errGoalMet = (abs(enerr) < abs(enerrgoal))
                elseif !isnothing(enterrgoal)
                    errGoalMet = (abs(enterr) < abs(enterrgoal))
                end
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

function dmrg(psi0::MPS, H::T, params::DMRGParams, nsite::Int;
              kwargs...)::Tuple{Union{Float64, ComplexF64}, MPS} where T <: Union{MPO, Vector{MPO}, CouplingModel}
    _reject_options(nsite == 1 ? "dmrg1" : "dmrg2", kwargs, (:weight,), "needs penalty states")
    sysenv = StateEnvs(psi0, H)
    swdata = dmrg!(sysenv, params, nsite; kwargs...)
    return swdata.energy[end], sysenv.psi
end

function dmrg(psi0::MPS, H::T, Ms::Vector{MPS}, params::DMRGParams, nsite::Int;
              kwargs...)::Tuple{Union{Float64, ComplexF64}, MPS} where T <: Union{MPO, Vector{MPO}, CouplingModel}
    weight = _penalty_weight(nsite == 1 ? "dmrg1" : "dmrg2", kwargs)
    sysenv = StateEnvs(psi0, H, Ms; weight)
    # `weight` belongs to the `StateEnvs`, not to the sweeps
    swdata = dmrg!(sysenv, params, nsite; (k => v for (k, v) in kwargs if k != :weight)...)
    return swdata.energy[end], sysenv.psi
end

#################################################################################

"""
    function dmrg2(psi0::MPS, H::MPO, params::DMRGParams; kwargs...)
    function dmrg2(psi0::MPS, H::CouplingModel, params::DMRGParams; kwargs...)
    function dmrg2(psi0::MPS, Hs::Vector{MPO}, params::DMRGParams; kwargs...)
    function dmrg2(psi0::MPS, H::MPO, Ms::Vector{MPS}, params::DMRGParams; kwargs...)
    function dmrg2(psi0::MPS, Hs::Vector{MPO}, Ms::Vector{MPS}, params::DMRGParams;
                   kwargs...)
    function dmrg2(psi0::MPS, H::CouplingModel, Ms::Vector{MPS}, params::DMRGParams;
                   kwargs...)

Performs two-site DMRG, and returns the energy and the state.

#### Arguments:
 - `psi0::MPS`: Initial MPS.
 - `H::MPO`, `H::CouplingModel` or `Hs::Vector{MPO}`: The Hamiltonian (for a vector of MPOs,
   their sum).
 - `Ms::Vector{MPS}`: The penalty states, for excited states.
 - `params::DMRGParams`: The stages of the sweeps.

#### Named arguments and their default values:
 - `normalize::Bool = true`: Whether to normalize after update.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.
 - `weight::Real` (required with `Ms`, `> 0`): Weight of the penalty states for excited
   states. It has no default, and without `Ms` it must not be given.
 - `outputlevel::Int = 1`: `0` prints nothing, `1` prints after every sweep, and `2` after
   every update.

`maxdim`, `cutoff` and `noise` are set by `params`; giving them as named arguments is an
error.

#### Convergence criteria:
 - `energy_err_goal::Union{Nothing, Float64} = nothing`: Ends the current stage when the
   energy changes by less than this between two consecutive sweeps of the same stage,
   both without noise (below `100 * Float64_threshold()`).
 - `entropy_err_goal::Union{Nothing, Float64} = nothing`: Ends the current stage when the
   entanglement entropy of the middle bond changes by less than this between two consecutive
   sweeps of the same stage, both without noise.
When both are given, both conditions must hold.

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
 - `::Union{Float64, ComplexF64}`: Energy. It is complex if `ishermitian == false`.
 - `::MPS`: The optimized state.

#### Example:
    sites = siteinds("S=1/2", N; conserve_qns = true)
    H = MPO(os, sites)
    psi0 = random_mps(sites, [isodd(n) ? "Up" : "Dn" for n = 1 : N]; linkdims = 4)
    params = DMRGParams(; maxdim = [32, 64], nsweeps = [5, 5], cutoff = 1e-12)
    energy, psi = dmrg2(psi0, H, params)

    # first excited state
    energy1, psi1 = dmrg2(psi0, H, [psi], params; weight = 10.0)
"""
dmrg2(psi0::MPS, H::T, params::DMRGParams;
      kwargs...) where T <: Union{MPO, Vector{MPO}, CouplingModel} =
          dmrg(psi0::MPS, H::T, params::DMRGParams, 2; kwargs...)

dmrg2(psi0::MPS, H::T, Ms::Vector{MPS}, params::DMRGParams;
      kwargs...) where T <: Union{MPO, Vector{MPO}, CouplingModel} =
          dmrg(psi0::MPS, H::T, Ms::Vector{MPS}, params::DMRGParams, 2; kwargs...)


"""
    function dmrg1(psi0::MPS, H::MPO, params::DMRGParams; kwargs...)
    function dmrg1(psi0::MPS, H::CouplingModel, params::DMRGParams; kwargs...)
    function dmrg1(psi0::MPS, Hs::Vector{MPO}, params::DMRGParams; kwargs...)
    function dmrg1(psi0::MPS, H::MPO, Ms::Vector{MPS}, params::DMRGParams; kwargs...)
    function dmrg1(psi0::MPS, Hs::Vector{MPO}, Ms::Vector{MPS}, params::DMRGParams;
                   kwargs...)
    function dmrg1(psi0::MPS, H::CouplingModel, Ms::Vector{MPS}, params::DMRGParams;
                   kwargs...)

Performs single-site DMRG, and returns the energy and the state. All other details are the
same as in [`dmrg2`](@ref).

#### Example:
    params = DMRGParams(; maxdim = [32, 64], nsweeps = [5, 5], cutoff = 1e-12,
                        noise = [1e-4, 1e-6], noisedecay = 2.0,
                        disable_noise_after = [4, 4])
    energy, psi = dmrg1(psi0, H, params)
"""
dmrg1(psi0::MPS, H::T, params::DMRGParams;
      kwargs...) where T <: Union{MPO, Vector{MPO}, CouplingModel} =
          dmrg(psi0::MPS, H::T, params::DMRGParams, 1; kwargs...)

dmrg1(psi0::MPS, H::T, Ms::Vector{MPS}, params::DMRGParams;
      kwargs...) where T <: Union{MPO, Vector{MPO}, CouplingModel} =
          dmrg(psi0::MPS, H::T, Ms::Vector{MPS}, params::DMRGParams, 1; kwargs...)

#################################################################################
