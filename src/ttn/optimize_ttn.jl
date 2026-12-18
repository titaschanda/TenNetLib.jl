
#################################################################################

"""
    mutable struct OptimizeParamsTTN
        maxdim::Vector{Int}
        nsweeps::Vector{Int}
        cutoff::Vector{Float64}
        noise::Vector{Float64}
        noisedecay::Vector{Float64}
        disable_noise_after::Vector{Int}
    end

Holds parameters to control the optimzation sweeps of the TTN.
 - `maxdim::Vector{Int}`: Maximum allowed TTN bond/link dimensions at each stages of optimization.
 - `nsweeps::Vector{Int}`: Number of sweeps to be performed at each statges of optimization.
 - `cutoff::Vector{Float64}`: Cutoff for SVD truncation at each stages of optimization.
   Used only in sweeps with noise; without noise, only `maxdim` truncates the bonds.
 - `noise::Vector{Float64}`: Noise level at each stages of optimization.
 - `noisedecay::Vector{Float64}`: Decay of noise level at each states of optimization.
Noise is divided by `noisedecay` after each sweep.
 - `disable_noise_after::Vector{Int}`: Switch of noise after this many sweeps at each
states of optimization.

All these `Vector`s must have same dimension.
"""
mutable struct OptimizeParamsTTN
    maxdim::Vector{Int}
    nsweeps::Vector{Int}
    cutoff::Vector{Float64}
    noise::Vector{Float64}
    noisedecay::Vector{Float64}
    disable_noise_after::Vector{Int}
end

#################################################################################

"""
    Base.copy(params::OptimizeParamsTTN)

Shallow copy OptimizeParamsTTN.
"""
Base.copy(params::OptimizeParamsTTN) = OptimizeParamsTTN(Base.copy(params.maxdim),
                                                         Base.copy(params.nsweeps),
                                                         Base.copy(params.cutoff),
                                                         Base.copy(params.noise),
                                                         Base.copy(params.noisedecay),
                                                         Base.copy(params.disable_noise_after))

#################################################################################

"""
    function OptimizeParamsTTN(;maxdim::Vector{Int}, nsweeps::Vector{Int}, 
                               cutoff::Union{Vector{<:Real}, Real} = Float64_threshold(),
                               noise::Union{Vector{<:Real}, Real} = 0.0,
                               noisedecay::Union{Vector{<:Real}, Real} = 1.0,
                               disable_noise_after::Union{Vector{Int}, Int} = typemax(Int))

Constructor for `OptimizeParamsTTN`. Takes named arguments.
 - `maxdim::Vector{Int}`: Maximum allowed TTN bond/link dimensions at each stages of optimization.
 - `nsweeps::Vector{Int}`: Number of sweeps to be performed at each statges of optimization.
 - `cutoff::Union{Real, Vector{<:Real}} = Float64_threshold()`: Cutoff for SVD truncation
   at each stages of optimization. If a number, `cutoff` remains same throughout the
   optimization simulation. Used only in sweeps with noise; without noise, only `maxdim`
   truncates the bonds.
 - `noise::Union{Real, Vector{<:Real}} = 0.0`: Noise level at each stages of
   optimization. If a number, initial `noise` remains same throughout the optimization.
   Without noise, the bond dimensions cannot grow.
 - `noisedecay::Union{Real, Vector{<:Real}} = 1.0`: Decay of noise level at each states
   of optimization. Noise is divided by `noisedecay` after each sweep.
   If a number, `noisedecay` remains same throughout the optimization.
 - `disable_noise_after::Union{Int, Vector{Int}} = typemax(Int)`: Switch of noise after this
   many sweeps at each states of optimization. If `Int`, `disable_noise_after` remains same
   throughout the optimization.
"""
function OptimizeParamsTTN(;maxdim::Vector{Int}, nsweeps::Vector{Int}, 
                           cutoff::Union{Vector{<:Real}, Real} = Float64_threshold(),
                           noise::Union{Vector{<:Real}, Real} = 0.0,
                           noisedecay::Union{Vector{<:Real}, Real} = 1.0,
                           disable_noise_after::Union{Vector{Int}, Int} = typemax(Int))
    
    cutoffVec = typeof(cutoff) <: Real ?
        fill(Float64(cutoff), length(nsweeps)) : Float64.(cutoff)

    noiseVec = typeof(noise) <: Real ?
        fill(Float64(noise), length(nsweeps)) : Float64.(noise)

    noisedecayVec = typeof(noisedecay) <: Real ?
        fill(Float64(noisedecay), length(nsweeps)) : Float64.(noisedecay)
    
    disable_noise_afterVec = typeof(disable_noise_after) == Int ?
        fill(disable_noise_after, length(nsweeps)) : disable_noise_after
    
    
    sanitycheck = length(nsweeps) == length(maxdim) ==
        length(cutoffVec) == length(noiseVec) == length(noisedecayVec) ==
        length(disable_noise_afterVec)
    
    if !sanitycheck
        error(string("`OptimizeParamsTTN()` :: Size mismatch in input vectors !! \n",
                     "Lengths of `maxdim` and `nsweeps` must be same !!\n",            
                     "`cutoff`, `noise`, `noisedecay`, `disable_noise_after` ",
                     "can be either scalar or vector having length = `length(maxdim)` !!"))
    end
    return OptimizeParamsTTN(maxdim, nsweeps, cutoffVec,
                             noiseVec, noisedecayVec, disable_noise_afterVec)
end

#################################################################################

"""
    function optimize!(sysenv::StateEnvsTTN,
                       params::OptimizeParamsTTN,
                       sweeppath::Vector{Int2};
                       kwargs...)

Performs optimization of the TTN.

#### Arguments:
 - `sysenv::StateEnvsTTN`.
 - `params::OptimizeParamsTTN`.
 - `sweeppath::Vector{Int2}`: The path to be followed during optimization sweep. A vector
   that must contain all the nodes atleast once.

#### Named arguments and their default values:
 - `normalize::Bool = true`: Whether to normalize after update.
 - `svd_alg::String = "divide_and_conquer"`.
 - `weight::Float64 = -1.0`: Weight for the excited state calculation.
   Must be set to greater than `0` for the excited state optimization.
 - `outputlevel::Int = 1`. If `0` prints no information, for `1` outputs after
   every fullsweep, if `2` prints at every update step.

`maxdim`, `cutoff` and `noise` are set by `params`; giving them as named arguments is an
error.

#### Convergence criteria:
 - `energyErrGoal`: Optimization (at a particluar stage) stops when energy difference between
   two consecutive sweeps falls below this threshold and the optimzation moves to the next stage.
   `noise` must be below `Float64_threshold()` to trigger this early stopping.

#### Named arguments for `eig_solver` and their default values:
See documentation of KrylovKit.jl.
 - `ishermitian::Bool = true`
 - `solver_tol::Float64 = 1E-14`.
 - `solver_krylovdim::Int = 5`.
 - `solver_maxiter::Int = 2`.
 - `solver_outputlevel::Int = 0`: See `verbosity` in KrylovKit.jl.
 - `solver_eager::Bool = false`.
 - `solver_check_convergence::Bool = false`.

#### Return values:
 - `SweepDataTTN`
"""
function optimize!(sysenv::StateEnvsTTN,
                   params::OptimizeParamsTTN,
                   sweeppath::Vector{Int2};
                   kwargs...)::SweepDataTTN

    _check_options("optimize!", eig_solver, kwargs, _ttn_options)
    for key in (:maxdim, :cutoff, :noise)
        haskey(kwargs, key) &&
            error("`optimize!()`: `$key` must be given in `OptimizeParamsTTN`, not as an option !!")
    end
    
    outputlevel = get(kwargs, :outputlevel, 1)
    enerrgoal = get(kwargs, :energyErrGoal, nothing)
    
    swdata = SweepDataTTN()
    
    for ii=1:length(params.nsweeps) 
        errGoalMet = false
        maxdim = params.maxdim[ii]
        cutoff = params.cutoff[ii]
        errGoalMet = false
        noise = params.noise[ii]
        noisedecay = params.noisedecay[ii]
        disable_noise_after = params.disable_noise_after[ii]

        # One-site updates cannot grow the bonds without noise
        prevmaxdim = ii == 1 ? maxlinkdim(sysenv.psi) : params.maxdim[ii-1]
        if abs(noise) < 100 * Float64_threshold() && maxdim > prevmaxdim
            @warn "`optimize!()`: Stage $ii raises `maxdim` to $maxdim without noise. The bonds cannot grow without noise !!"
        end

        if outputlevel > 0
            @printf("-----------------------------------------------------------------------------------\n")
            @printf("TTN Optimization level=%d => maxdim=%d, nsweeps=%d, cutoff=%0.2E\n",
                    ii, maxdim, params.nsweeps[ii], cutoff)   
            @printf("TTN Optimization level=%d => noise=%0.2E, noisedecay=%0.3f, disable_noise_after=%d\n",
                    ii, noise, noisedecay, disable_noise_after)
            @printf("-----------------------------------------------------------------------------------\n")
            flush(stdout)
        end

        
        
        for jj=1:params.nsweeps[ii]  

            enerr = fullsweep!(sysenv, sweeppath, eig_solver, swdata;
                               maxdim=maxdim,
                               cutoff=cutoff,
                               noise=noise,
                               kwargs...)
            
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
                        @printf("TTN Optimization Finished !! \n")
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
            noise < 100 * Float64_threshold() && (noise = 0)
        end
    end
    return swdata
end

#################################################################################

"""
    function optimize(psi0::TTN, H::CouplingModel,
                      params::OptimizeParamsTTN,
                      sweeppath::Vector{Int2};
                      kwargs...)

    function optimize(psi0::TTN, H::CouplingModel, Ms::Vector{TTN},
                      params::OptimizeParamsTTN,
                      sweeppath::Vector{Int2};
                      kwargs...)

Performs optimization of the TTN.

#### Arguments:
 - `psi0::TTN`: Initial TTN.
 - `H::CouplingModel`, `Ms::Vector{TTN}`.
 - `params::OptimizeParamsTTN`.
 - `sweeppath::Vector{Int2}`: The path to be followed during optimization sweep. A vector
   that must contain all the nodes atleast once.

#### Named arguments and their default values:
 - `normalize::Bool = true`: Whether to normalize after update.
 - `svd_alg::String = "divide_and_conquer"`.
 - `weight::Float64 = -1.0`: Weight for the excited state calculation.
   Must be set to greater than `0` for the excited state optimization.
 - `outputlevel::Int = 1`. If `0` prints no information, for `1` outputs after
   every fullsweep, if `2` prints at every update step.

`maxdim`, `cutoff` and `noise` are set by `params`; giving them as named arguments is an
error.

#### Convergence criteria:
 - `energyErrGoal`: Optimization (at a particluar stage) stops when energy difference between
   two consecutive sweeps falls below this threshold and the optimzation moves to the next stage.
   `noise` must be below `Float64_threshold()` to trigger this early stopping.

#### Named arguments for `eig_solver` and their default values:
See documentation of KrylovKit.jl.
 - `ishermitian::Bool = true`
 - `solver_tol::Float64 = 1E-14`.
 - `solver_krylovdim::Int = 5`.
 - `solver_maxiter::Int = 2`.
 - `solver_outputlevel::Int = 0`: See `verbosity` in KrylovKit.jl.
 - `solver_eager::Bool = false`.
 - `solver_check_convergence::Bool = false`.

#### Return values:
 - `::Union{Float64, ComplexF64}`: Energy. It is complex if `ishermitian == false`.
 - `::TTN`: The state psi.
"""
function optimize(psi0::TTN, H::CouplingModel,
                  params::OptimizeParamsTTN,
                  sweeppath::Vector{Int2};
                  kwargs...)::Tuple{Union{Float64, ComplexF64}, TTN}

    sysenv = StateEnvsTTN(psi0, H)
    swdata = optimize!(sysenv, params, sweeppath; kwargs...)
    return swdata.energy[end], sysenv.psi
end

function optimize(psi0::TTN, H::CouplingModel, Ms::Vector{TTN},
                  params::OptimizeParamsTTN,
                  sweeppath::Vector{Int2};
                  kwargs...)::Tuple{Union{Float64, ComplexF64}, TTN}
    weight::Float64 = get(kwargs, :weight, -1.0)
    sysenv = StateEnvsTTN(psi0, H, Ms; weight)
    swdata = optimize!(sysenv, params, sweeppath; kwargs...)
    return swdata.energy[end], sysenv.psi
end

function optimize(psi0::TTN, H::CouplingModel, Ms::Vector{TTN{T}},
                  params::OptimizeParamsTTN,
                  sweeppath::Vector{Int2};
                  kwargs...)::Tuple{Union{Float64, ComplexF64}, TTN} where T
    weight::Float64 = get(kwargs, :weight, -1.0)
    sysenv = StateEnvsTTN(psi0, H, Ms; weight)
    swdata = optimize!(sysenv, params, sweeppath; kwargs...)
    return swdata.energy[end], sysenv.psi
end

#################################################################################
