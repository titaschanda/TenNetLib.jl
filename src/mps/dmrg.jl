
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

The parameters of the DMRG sweeps, stage by stage, for every kind of state: finite MPS,
loop-free networks, CAMPS (CA-DMRG) and infinite MPS (iDMRG). Stage `ii` runs `nsweeps[ii]`
sweeps with at most `maxdim[ii]` states per bond. Make it with the constructor
`DMRGParams(; maxdim, nsweeps, ...)`, which takes named arguments.
 - `maxdim::Vector{Int}`: Maximum bond dimension in each stage.
 - `nsweeps::Vector{Int}`: Number of sweeps in each stage.
 - `cutoff::Vector{Float64}`: Cutoff of the SVD truncation in each stage.
 - `noise::Vector{Float64}`: Noise at the start of each stage.
 - `noisedecay::Vector{Float64}`: In each stage, the noise is divided by `noisedecay` after
   each sweep.
 - `disable_noise_after::Vector{Int}`: In each stage, the noise is switched off after this
   many sweeps. A value below `1` never switches it off.

All vectors must have the same nonzero length. Each stage needs a positive `maxdim` and
`nsweeps`, finite nonnegative `cutoff` and `noise`, and finite positive `noisedecay`.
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

# Checks the stages of `params`: in the constructor, and again before the sweeps, since the
# user may have changed the vectors. `fname` is the function that reports the error.
function _check_dmrg_params(params::DMRGParams, fname::String = "DMRGParams")::Nothing
    if !(length(params.maxdim) == length(params.nsweeps) == length(params.cutoff) ==
         length(params.noise) == length(params.noisedecay) ==
         length(params.disable_noise_after))
        error("`$fname()`: Size mismatch in input vectors. Give one entry per stage !!")
    end
    isempty(params.nsweeps) && error("`$fname()`: At least one stage is required !!")
    for ii = 1 : length(params.nsweeps)
        params.maxdim[ii] > 0 || error("`$fname()`: `maxdim` must be positive at stage $ii !!")
        params.nsweeps[ii] > 0 ||
            error("`$fname()`: `nsweeps` must be positive at stage $ii !!")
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

# Raises an error if `maxdim`, `cutoff` or `noise` is given as an option: a driver takes them
# from its `DMRGParams`
function _check_schedule_options(fname::String, kwargs)::Nothing
    for key in (:maxdim, :cutoff, :noise)
        haskey(kwargs, key) &&
            error("`$fname()`: `$key` must be given in `DMRGParams`, not as an option !!")
    end
    return nothing
end

#################################################################################
#
# The parts of the stage loop shared by the drivers of `DMRGParams` (`dmrg!` of an MPS and of a
# loop-free network, `clifford_dmrg`, `idmrg!`). `label` names the algorithm in the output.
#
#################################################################################

# The warning of a stage of single-site updates that raises `maxdim` without noise
# (`prevmaxdim`: the bond dimension before the stage)
function _warn_stage_growth(fname::String, params::DMRGParams, ii::Int,
                            prevmaxdim::Int)::Nothing
    if _noiseless(params.noise[ii]) && params.maxdim[ii] > prevmaxdim
        @warn "`$fname()`: Stage $ii raises `maxdim` to $(params.maxdim[ii]) without " *
              "noise; the bonds cannot grow."
    end
    return nothing
end

# The header of stage `ii`
function _print_stage(label::String, params::DMRGParams, ii::Int)::Nothing
    println(_rule)
    println("$label level=$ii => maxdim=$(params.maxdim[ii]), nsweeps=$(params.nsweeps[ii]), ",
            "cutoff=$(_sci(params.cutoff[ii]))")
    println("$label level=$ii => noise=$(_sci(params.noise[ii])), ",
            "noisedecay=$(params.noisedecay[ii]), ",
            "disable_noise_after=$(params.disable_noise_after[ii])")
    println(_rule)
    flush(stdout)
    return nothing
end

# The message of stage `ii` ending at sweep `sweep` because its error goals are met
function _print_goal_met(label::String, params::DMRGParams, ii::Int, sweep::Int)::Nothing
    println(_rule)
    println("Error goal for maxdim=$(params.maxdim[ii]) met at sweep $sweep")
    if ii != length(params.nsweeps)
        println("Continuing with maxdim=$(params.maxdim[ii + 1])")
    else
        println("$label Finished !!")
    end
    println(_rule)
    flush(stdout)
    return nothing
end

# Whether the changes `enerr`, `enterr` meet the error goals that are given. With both goals,
# both must be met; without goals, the result is `false`.
function _goals_met(enerr, enterr, enerrgoal, enterrgoal)::Bool
    isnothing(enerrgoal) && isnothing(enterrgoal) && return false
    return (isnothing(enerrgoal) || abs(enerr) < abs(enerrgoal)) &&
           (isnothing(enterrgoal) || abs(enterr) < abs(enterrgoal))
end

# The noise of the sweep after sweep `jj` of stage `ii`; `sweep` counts the sweeps of the run,
# for the output. The noise is switched off after `disable_noise_after` sweeps, divided by
# `noisedecay`, and set to zero once it counts as no noise.
function _next_noise(noise::Float64, params::DMRGParams, ii::Int, jj::Int, sweep::Int,
                     outputlevel::Int)::Float64
    if jj == params.disable_noise_after[ii]
        if outputlevel > 0
            println(_rule)
            println("Disabling noise after $sweep sweeps. Last noise level=$(_sci(noise))")
            println(_rule)
            flush(stdout)
        end
        noise = 0.0
    end
    noise /= params.noisedecay[ii]
    return _noiseless(noise) ? 0.0 : noise
end

#################################################################################

"""
    function Base.copy(params::DMRGParams)

Returns a copy of `params`, with copies of its vectors: changing the copy does not change
`params`.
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

Returns the `DMRGParams` of a schedule of DMRG sweeps in stages: stage `ii` runs
`nsweeps[ii]` sweeps with at most `maxdim[ii]` states per bond. `maxdim` and `nsweeps` give
one value per stage. The other arguments take either one value per stage or one number for
all stages.

#### Named arguments and their default values:
 - `maxdim::Vector{Int}` (required): Maximum bond dimension in each stage.
 - `nsweeps::Vector{Int}` (required): Number of sweeps in each stage.
 - `cutoff::Union{Vector{<:Real}, Real} = Float64_threshold()`: Cutoff of the SVD
   truncation in each stage.
 - `noise::Union{Vector{<:Real}, Real} = 0.0`: Noise at the start of each stage.
 - `noisedecay::Union{Vector{<:Real}, Real} = 1.0`: The noise is divided by `noisedecay`
   after each sweep.
 - `disable_noise_after::Union{Vector{Int}, Int} = -1`: The noise is switched off after this
   many sweeps of a stage. A value below `1`, such as the default, never switches it off.

#### Example:
    # 5 sweeps with maxdim = 32, then 5 sweeps with maxdim = 64
    params = DMRGParams(; maxdim = [32, 64], nsweeps = [5, 5], cutoff = 1e-12)
    energy, psi = dmrg2(psi0, H, params)

    # the same with noise: 1e-4 in the first stage, halved after each sweep and
    # switched off after 3 sweeps
    params = DMRGParams(; maxdim = [32, 64],
                        nsweeps = [5, 5],
                        cutoff = 1e-12,
                        noise = [1e-4, 0.0],
                        noisedecay = 2.0,
                        disable_noise_after = [3, -1])

    energy, psi = dmrg2(psi0, H, params)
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

Runs the DMRG stages of `params` on the MPS of `sysenv`, in place, with single-site
(`nsite = 1`) or two-site (`nsite = 2`) updates, and returns the data of the sweeps.
[`dmrg2`](@ref dmrg2(::MPS, ::MPO, ::DMRGParams)) and
[`dmrg1`](@ref dmrg1(psi0::MPS, H::T, params::DMRGParams; kwargs...) where T <: Union{MPO, Vector{MPO}, CouplingModel})
call it on a new `StateEnvs`. Call it directly to continue the sweeps of the same
`StateEnvs`, e.g., with single-site sweeps after two-site ones.

Single-site updates grow the bonds only while the noise is on. So with `nsite = 1`, a stage
that raises `maxdim` without noise prints a warning.

#### Arguments:
 - `sysenv::StateEnvs`: Holds the MPS and its environments. Modified.
 - `params::DMRGParams`: The stages of the sweeps. They set `maxdim`, `cutoff` and `noise`,
   which cannot be given as named arguments.
 - `nsite::Int`: `1` for single-site updates, `2` for two-site updates.

#### Named arguments and their default values:
 - `outputlevel::Int = 1`: `0` prints nothing, `1` prints after every sweep, and `2` after
   every update.
 - `normalize::Bool = true`: Whether to normalize after each update.
 - `mindim::Int = 1`: Minimum bond dimension after SVD truncation.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.

#### Convergence criteria:
A sweep counts as without noise if its noise is below `100 * Float64_threshold()`.
 - `energy_err_goal::Union{Nothing, Float64} = nothing`: Ends the current stage when the
   energy changes by less than this between two consecutive sweeps of the stage, both
   without noise.
 - `entropy_err_goal::Union{Nothing, Float64} = nothing`: Ends the current stage when the
   entanglement entropy of the middle bond changes by less than this between two
   consecutive sweeps of the stage, both without noise. With both goals, both must be met.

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
 - `::SweepData`: The data of all sweeps: the energy, the entropy of the middle bond, the
   largest bond dimension and the largest truncation error of each sweep (see
   [`SweepData`](@ref)).

#### Example:
    sysenv = StateEnvs(psi0, H)

    # two-site updates
    params2 = DMRGParams(; maxdim = [32, 64], nsweeps = [5, 5], cutoff = 1e-12)
    swdata = dmrg!(sysenv, params2, 2)

    # then single-site updates, without noise
    params1 = DMRGParams(; maxdim = [64], nsweeps = [4], cutoff = 1e-12)
    swdata = dmrg!(sysenv, params1, 1)

    energy = swdata.energy[end]
    psi = getpsi(sysenv)
"""
function dmrg!(sysenv::StateEnvs{<:ProjEnv}, params::DMRGParams, nsite::Int;
               kwargs...)::SweepData

    _check_dmrg_params(params, "dmrg!")
    _check_options("dmrg!", eig_solver, kwargs)
    _check_schedule_options("dmrg!", kwargs)
    _reject_options("dmrg!", kwargs, _dynamic_options,
                    "is an option of the dynamic sweeps only")
    _reject_options("dmrg!", kwargs, _gse_options,
                    "is an option of `krylov_extend!`, which `dmrg!` does not call")

    outputlevel = get(kwargs, :outputlevel, 1)
    enerrgoal = get(kwargs, :energy_err_goal, nothing)
    enterrgoal = get(kwargs, :entropy_err_goal, nothing)

    swdata = SweepData()

    for ii = 1 : length(params.nsweeps)
        maxdim = params.maxdim[ii]
        cutoff = params.cutoff[ii]
        noise = params.noise[ii]

        # Single-site updates cannot grow the bonds without noise
        prevmaxdim = ii == 1 ? maxlinkdim(sysenv.psi) : params.maxdim[ii-1]
        nsite == 1 && _warn_stage_growth("dmrg!", params, ii, prevmaxdim)
        outputlevel > 0 && _print_stage("DMRG", params, ii)

        quiet_sweeps = 0
        for jj = 1 : params.nsweeps[ii]
            quiet_sweeps = _noiseless(noise) ? quiet_sweeps + 1 : 0

            enerr, enterr = fullsweep!(sysenv, eig_solver, nsite, swdata;
                                       maxdim = maxdim,
                                       cutoff = cutoff,
                                       noise = noise,
                                       kwargs...)

            if quiet_sweeps >= 2 && _goals_met(enerr, enterr, enerrgoal, enterrgoal)
                outputlevel > 0 && _print_goal_met("DMRG", params, ii, swdata.sweepcount)
                break
            end
            noise = _next_noise(noise, params, ii, jj, swdata.sweepcount, outputlevel)
        end
    end
    return swdata
end

#################################################################################

function dmrg(psi0::MPS, H::Union{MPO, Vector{MPO}, CouplingModel}, params::DMRGParams,
              nsite::Int; kwargs...)::Tuple{Union{Float64, ComplexF64}, MPS}
    _reject_options(nsite == 1 ? "dmrg1" : "dmrg2", kwargs, (:weight,), "needs penalty states")
    sysenv = StateEnvs(psi0, H)
    swdata = dmrg!(sysenv, params, nsite; kwargs...)
    return swdata.energy[end], sysenv.psi
end

function dmrg(psi0::MPS, H::Union{MPO, Vector{MPO}, CouplingModel}, Ms::Vector{MPS},
              params::DMRGParams, nsite::Int;
              kwargs...)::Tuple{Union{Float64, ComplexF64}, MPS}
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

Finds the ground state of `H` by two-site DMRG, starting from `psi0`, and returns the energy
and the state. With the penalty states `Ms`, it finds an excited state instead: the ground
state of `H` plus `weight` times the projector onto each penalty state. It runs
[`dmrg!`](@ref dmrg!(::StateEnvs{<:ProjEnv}, ::DMRGParams, ::Int)) with `nsite = 2`.

#### Arguments:
 - `psi0::MPS`: The initial state (not changed). With QNs, its symmetry sector is kept.
 - `H::MPO`, `H::CouplingModel` or `Hs::Vector{MPO}`: The Hamiltonian (for a vector of MPOs,
   their sum).
 - `Ms::Vector{MPS}`: The penalty states, for an excited state.
 - `params::DMRGParams`: The stages of the sweeps. They set `maxdim`, `cutoff` and `noise`,
   which cannot be given as named arguments.

#### Named arguments and their default values:
 - `weight::Real` (required with `Ms`, `> 0`): Weight of the penalty projectors. It has no
   default, and without `Ms` it must not be given.
 - `outputlevel::Int = 1`: `0` prints nothing, `1` prints after every sweep, and `2` after
   every update.
 - `normalize::Bool = true`: Whether to normalize after each update.
 - `mindim::Int = 1`: Minimum bond dimension after SVD truncation.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.

#### Convergence criteria:
A sweep counts as without noise if its noise is below `100 * Float64_threshold()`.
 - `energy_err_goal::Union{Nothing, Float64} = nothing`: Ends the current stage when the
   energy changes by less than this between two consecutive sweeps of the stage, both
   without noise.
 - `entropy_err_goal::Union{Nothing, Float64} = nothing`: Ends the current stage when the
   entanglement entropy of the middle bond changes by less than this between two
   consecutive sweeps of the stage, both without noise. With both goals, both must be met.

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
 - `::Union{Float64, ComplexF64}`: The energy. It is complex if `ishermitian == false`.
 - `::MPS`: The optimized state.

#### Example:
    N = 20
    sites = siteinds("S=1/2", N; conserve_qns = true)

    os = OpStrings()
    for j = 1 : N - 1
        os += 1.0, "Sz" => j, "Sz" => j + 1
        os += 0.5, "S+" => j, "S-" => j + 1
        os += 0.5, "S-" => j, "S+" => j + 1
    end

    H = MPO(os, sites)

    neel = [isodd(n) ? "Up" : "Dn" for n = 1 : N]
    psi0 = random_mps(sites, neel; linkdims = 4)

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

Finds the ground state of `H` by single-site DMRG, starting from `psi0`, and returns the
energy and the state. With the penalty states `Ms`, it finds an excited state instead: the
ground state of `H` plus `weight` times the projector onto each penalty state. It runs
[`dmrg!`](@ref dmrg!(::StateEnvs{<:ProjEnv}, ::DMRGParams, ::Int)) with `nsite = 1`.

Single-site updates are cheaper than two-site ones, but the bonds grow only while the noise
is on: a stage that raises `maxdim` needs noise.

#### Arguments:
 - `psi0::MPS`: The initial state (not changed). With QNs, its symmetry sector is kept.
 - `H::MPO`, `H::CouplingModel` or `Hs::Vector{MPO}`: The Hamiltonian (for a vector of MPOs,
   their sum).
 - `Ms::Vector{MPS}`: The penalty states, for an excited state.
 - `params::DMRGParams`: The stages of the sweeps. They set `maxdim`, `cutoff` and `noise`,
   which cannot be given as named arguments.

#### Named arguments and their default values:
 - `weight::Real` (required with `Ms`, `> 0`): Weight of the penalty projectors. It has no
   default, and without `Ms` it must not be given.
 - The other named arguments, the convergence criteria and the options of the solver are
   those of [`dmrg2`](@ref), with the same defaults.

#### Return values:
 - `::Union{Float64, ComplexF64}`: The energy. It is complex if `ishermitian == false`.
 - `::MPS`: The optimized state.

#### Example:
    # noise in every stage: single-site updates grow the bonds only with noise
    params = DMRGParams(; maxdim = [32, 64],
                        nsweeps = [5, 5],
                        cutoff = 1e-12,
                        noise = [1e-4, 1e-6],
                        noisedecay = 2.0,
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
