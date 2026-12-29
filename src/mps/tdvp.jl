
#################################################################################

"""
    mutable struct TDVPEngine{T, S}
        sysenv::StateEnvs{T, S}
        swdata::SweepData
        abstime::Float64
    end

Holds the state (an `MPS` or a loop-free network), `SweepData`, and the time evolved for TDVP
simulations.
 - `sysenv::StateEnvs`: Holds the state `psi` and environments `PH`.
 - `swdata::SweepData`: Holds the data of each full sweep.
 - `abstime::Float64`: Time evolved so far.
"""
mutable struct TDVPEngine{T, S}
    sysenv::StateEnvs{T, S}
    swdata::SweepData
    abstime::Float64
end

#################################################################################

"""
    function Base.copy(engine::TDVPEngine)

Shallow copy of `TDVPEngine`.
"""
Base.copy(engine::TDVPEngine) = TDVPEngine(Base.copy(engine.sysenv),
                                           Base.copy(engine.swdata), engine.abstime)

#################################################################################

"""
    function TDVPEngine(psi::MPS, H::T)
                        where T <: Union{MPO, Vector{MPO}, CouplingModel}

Constructor of the `TDVPEngine`. `H` can be an `MPO`, a `Vector{MPO}` or a `CouplingModel`.

#### Example:
    engine = TDVPEngine(psi0, H)
    for step = 1 : 100
        tdvpsweep!(engine, -im * dt; nsite = 2, maxdim = 128, cutoff = 1e-12)
        psi = getpsi(engine)
        # measure psi here
    end
"""
function TDVPEngine(psi::MPS, H::T) where T <: Union{MPO, Vector{MPO}, CouplingModel}
    sysenv = StateEnvs(psi, H)
    swdata = SweepData()
    return TDVPEngine(sysenv, swdata, 0.0)
end

#################################################################################

"""
    function TDVPEngine(sysenv::StateEnvs{<:ProjEnv})

Constructor of the `TDVPEngine` from an existing `StateEnvs`, to continue a calculation from
it, e.g., after `dmrg!` or with a user-defined environment, without computing its environments
again. The engine works on `sysenv` itself, not on a copy, so `sysenv` follows the time
evolution; `TDVPEngine(copy(sysenv))` keeps `sysenv` unchanged. The other constructors copy
`psi`, which the time evolution leaves unchanged.
"""
TDVPEngine(sysenv::StateEnvs{<:ProjEnv}) = TDVPEngine(sysenv, SweepData(), 0.0)

#################################################################################

"""
    function TDVPEngine(psi::MPS, H::T, Ms::Vector{MPS}; weight::Real)
                        where T <: Union{MPO, Vector{MPO}, CouplingModel}

Constructor of the `TDVPEngine` with the penalty states `Ms`. `H` can be an `MPO`, a
`Vector{MPO}` or a `CouplingModel`.

#### Named arguments and their default values:
 - `weight::Real` (required, `> 0`): Weight of the penalty projectors.
"""
function TDVPEngine(psi::MPS, H::T, Ms::Vector{MPS};
                    weight::Real) where T <: Union{MPO, Vector{MPO}, CouplingModel}
    _check_weight("TDVPEngine", weight)
    sysenv = StateEnvs(psi, H, Ms; weight = weight)
    swdata = SweepData()
    return TDVPEngine(sysenv, swdata, 0.0)
end

#################################################################################

"""
    function getpsi(engine::TDVPEngine)

Returns a shallow copy of the state `psi`.
"""
function getpsi(engine::TDVPEngine)
    return Base.copy(engine.sysenv.psi)
end

#################################################################################

"""
    function sweepcount(engine::TDVPEngine)

Returns the number of sweeps performed.
"""
sweepcount(engine::TDVPEngine) = engine.swdata.sweepcount

#################################################################################

"""
    function getenergy(engine::TDVPEngine)

Returns the energy of the state `psi` after the last sweep.
"""
getenergy(engine::TDVPEngine) = engine.swdata.energy[end]

#################################################################################

"""
    function getentropy(engine::TDVPEngine{<:ProjEnv})

Returns the mid-chain entropy of the `MPS` after the last sweep. Not available for loop-free
networks: use `entanglement_entropy(getpsi(engine), link)` there.
"""
getentropy(engine::TDVPEngine{<:ProjEnv}) = engine.swdata.entropy[end]

#################################################################################

"""
    function maxchi(engine::TDVPEngine)

Returns the largest bond dimension of the state `psi` after the last sweep.
"""
maxchi(engine::TDVPEngine) = engine.swdata.maxchi[end]

#################################################################################

"""
    function totalerror(engine::TDVPEngine)

Returns the sum, over all the sweeps performed, of the largest truncation error of each sweep.
"""
totalerror(engine::TDVPEngine) = sum(engine.swdata.maxtruncerr)

#################################################################################

"""
    function sweeperror(engine::TDVPEngine)

Returns the largest truncation error of the last sweep.
"""
sweeperror(engine::TDVPEngine) = engine.swdata.maxtruncerr[end]

#################################################################################

"""
    function krylov_extend!(engine::TDVPEngine; kwargs...)

Performs Global Subspace Expansion of the state of the engine, an `MPS` or a loop-free
network, as `krylov_extend!(engine.sysenv; kwargs...)`. The environment must define
`applyH`. Afterwards all environments are recomputed; for an `MPS`, the `StateEnvs` is set
to two-site updates (`nsite = 2`). For a loop-free network, see
[`krylov_extend!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}; kwargs...)`](@ref), which also
lists its options `extension_applyH_operator_cutoff` and `extension_applyH_cache_operator`.

#### Named arguments and their default values:
 - `extension_krylovdim::Int = 3`: Number of Krylov vectors used for GSE.
 - `extension_applyH_cutoff::Float64 = Float64_threshold()`: Cutoff of `applyH` for the
   Krylov vectors.
 - `extension_applyH_maxdim::Int = maxlinkdim(psi) + 2`: Maximum bond dimension of the
   Krylov vectors.
 - `extension_applyH_oversample::Int = 10`: Oversampling in `applyH` for `CouplingModel`
   and `Vector{MPO}` (see [`applyH`](@ref applyH(H::CouplingModel, phi::MPS; kwargs...))).
   Not used for a single `MPO` or a user-defined environment.
 - `extension_applyH_sketch_cutoff::Float64 = Float64_threshold()`: `sketch_cutoff` of
   `applyH` for `CouplingModel` and `Vector{MPO}`, the cutoff of the SVDs that build its
   basis. Not used for a single `MPO` or a user-defined environment.
 - `extension_cutoff::Float64 = 1e-7`: Cutoff for the basis extension step in GSE: the
   largest total weight of the Krylov vectors that may be left out at each bond. It is
   at least the rounding level, `Float64_threshold()` times the number of candidate states.
 - `extension_maxdim::Int = typemax(Int)`: Largest number of states added to each bond by
   GSE; see [`krylov_extend!`](@ref krylov_extend!(::MPS, ::Any)).
 - `outputlevel::Int = 1`: `0` prints nothing, `1` prints the options, the largest bond
   dimension after the expansion and its time.
"""
krylov_extend!(engine::TDVPEngine; kwargs...) =
    krylov_extend!(engine.sysenv; kwargs...)

#################################################################################

"""
    function sweepdata(engine::TDVPEngine)

Returns a shallow copy of the `SweepData`.
"""
sweepdata(engine::TDVPEngine) = Base.copy(engine.swdata)

#################################################################################

"""
    function abstime(engine::TDVPEngine)

Returns the time evolved so far: the sum of the absolute values of the time steps.
"""
abstime(engine::TDVPEngine) = engine.abstime

#################################################################################

"""
    function updateH!(engine::TDVPEngine{<:ProjEnv}, H::T)
                      where T <: Union{MPO, Vector{MPO}, CouplingModel}

Updates the Hamiltonian `H` in `engine::TDVPEngine`. All the environments are recalculated.

#### Example:
    # H(t): a function that returns the MPO at time t
    engine = TDVPEngine(psi0, H(0.0))
    for step = 1 : 100
        updateH!(engine, H((step - 0.5) * dt))
        tdvpsweep!(engine, -im * dt; nsite = 2, maxdim = 128, cutoff = 1e-12)
    end
"""
updateH!(engine::TDVPEngine{<:ProjEnv},
         H::T) where T <: Union{MPO, Vector{MPO}, CouplingModel} =
    updateH!(engine.sysenv, H)

#################################################################################

"""
    function updateH!(engine::TDVPEngine{<:ProjEnv}, H::T, Ms::Vector{MPS};
                      weight::Real) where T <: Union{MPO, Vector{MPO}, CouplingModel}

Updates the Hamiltonian `H` and the penalty states `Ms` in `engine::TDVPEngine`. All the
environments are recalculated.

#### Named arguments and their default values:
 - `weight::Real` (required, `> 0`): Weight of the penalty projectors.
"""
updateH!(engine::TDVPEngine{<:ProjEnv}, H::T, Ms::Vector{MPS};
         weight::Real) where T <: Union{MPO, Vector{MPO}, CouplingModel} =
             updateH!(engine.sysenv, H, Ms; weight)

#################################################################################

"""
    function tdvpsweep!(engine::TDVPEngine{<:ProjEnv},
                        time_step::Union{Float64, ComplexF64};
                        nsite::Union{Int, String} = "dynamic",
                        kwargs...)::Nothing

Performs one TDVP sweep of an `MPS`, which applies ``e^{\\tau H}`` to the state, where
``\\tau`` is `time_step`. For real-time dynamics with step `dt`, `time_step` is therefore
`-im * dt`.

With the default `nsite = "dynamic"`, the first sweep of an engine performs a Global
Subspace Expansion, followed by a single-site sweep with `cutoff = 0`, unless
`extendat = -1`; see [`dynamic_fullsweep!`](@ref).

#### Arguments:
 - `engine::TDVPEngine`: The engine of an `MPS`. Modified.
 - `time_step::Union{Float64, ComplexF64}`: The step ``\\tau`` of ``e^{\\tau H}``.

#### Named arguments and their default values:
 - `nsite::Union{Int, String} = "dynamic"`: `2` for two-site sweeps, `1` for single-site
   sweeps, and `"dynamic"` for [`dynamic_fullsweep!`](@ref).
 - `normalize::Bool = true`: Whether to normalize after each update.
 - `maxdim::Int = typemax(Int)`: Maximum bond dimension after SVD truncation.
 - `mindim::Int = 1`: Minimum bond dimension after SVD truncation.
 - `cutoff::Float64 = Float64_threshold()`: Cutoff for SVD truncation.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.
 - `outputlevel::Int = 1`: `0` prints nothing, `1` prints after every sweep, and `2` after
   every update.
 - `dynamic_threshold::Float64 = cutoff`: Threshold for the choice between single-site and
   two-site updates. Only for `nsite = "dynamic"` (see [`dynamic_fullsweep!`](@ref), whose
   time step is that of a half sweep, `time_step / 2`).
 - `extendat::Union{Nothing, Int} = nothing`: If given, a Global Subspace Expansion is also
   performed at every `extendat`-th sweep, followed by a single-site sweep with
   `cutoff = 0`; `-1` turns off the expansion, also at the first sweep. Without `applyH` for
   the environment, a two-site sweep is performed instead. Only for `nsite = "dynamic"`;
   with `nsite = 1` or `2`, any value but `nothing` and `-1` raises an error.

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

#### Named arguments for Global Subspace Expansion and their default values:
Only for `nsite = "dynamic"` (see [`dynamic_fullsweep!`](@ref)).
 - `extension_krylovdim::Int = 3`: Number of Krylov vectors used for GSE.
 - `extension_applyH_cutoff::Float64 = Float64_threshold()`: Cutoff of `applyH` for the
   Krylov vectors.
 - `extension_applyH_maxdim::Int = maxlinkdim(psi) + 2`: Maximum bond dimension of the
   Krylov vectors.
 - `extension_applyH_oversample::Int = 10`: Oversampling in `applyH` for `CouplingModel`
   and `Vector{MPO}` (see [`applyH`](@ref applyH(H::CouplingModel, phi::MPS; kwargs...))).
   Not used for a single `MPO` or a user-defined environment.
 - `extension_applyH_sketch_cutoff::Float64 = Float64_threshold()`: `sketch_cutoff` of
   `applyH` for `CouplingModel` and `Vector{MPO}`, the cutoff of the SVDs that build its
   basis. Not used for a single `MPO` or a user-defined environment.
 - `extension_cutoff::Float64 = 1e-7`: Cutoff for the basis extension step in GSE: the
   largest total weight of the Krylov vectors that may be left out at each bond. It is
   at least the rounding level, `Float64_threshold()` times the number of candidate states.
 - `extension_maxdim::Int = typemax(Int)`: Largest number of states added to each bond by
   GSE; see [`krylov_extend!`](@ref krylov_extend!(::MPS, ::Any)).

#### Example:
    engine = TDVPEngine(psi0, H)
    tdvpsweep!(engine, -im * dt; nsite = 2, maxdim = 128, cutoff = 1e-12)   # real time
    tdvpsweep!(engine, -dbeta; nsite = 2, maxdim = 128, cutoff = 1e-12)     # imaginary time
    # single-site or two-site updates chosen at each bond, with GSE every 5 sweeps
    tdvpsweep!(engine, -im * dt; nsite = "dynamic", maxdim = 128, cutoff = 1e-12,
               extendat = 5)
"""
function tdvpsweep!(engine::TDVPEngine{<:ProjEnv},
                    time_step::Union{Float64, ComplexF64};
                    nsite::Union{Int, String} = "dynamic",
                    kwargs...)

    _check_options("tdvpsweep!", exp_solver, kwargs; pairing = false)
    _check_tdvp_options(kwargs)

    if nsite == "dynamic"
        # With a time step, the choice of the update does not use the spectra
        _reject_options("tdvpsweep!", kwargs, (:eigthreshold,),
                        "has no effect with a time step")
        dynamic_fullsweep!(engine.sysenv, exp_solver, engine.swdata;
                           time_step = 0.5 * time_step,
                           reverse_step = true,
                           kwargs...)
    elseif nsite == 2 || nsite == 1
        extendat = get(kwargs, :extendat, nothing)

        if !isnothing(extendat) && extendat != -1
            error("`tdvpsweep!()`: `extendat` must be `nothing` or `-1` for `nsite == 2` or " *
                  "`nsite == 1`. Call `krylov_extend!(engine)` for a Global Subspace " *
                  "Expansion !!")
        end
        _reject_options("tdvpsweep!", kwargs,
                        (:eigthreshold, :dynamic_threshold, _gse_options...),
                        "is an option of `nsite = \"dynamic\"` only")

        # `extendat` (`nothing` or `-1`) is not an option of `fullsweep!`
        fullsweep!(engine.sysenv, exp_solver, nsite, engine.swdata;
                   time_step = 0.5 * time_step,
                   reverse_step = true,
                   _without_options(kwargs, (:extendat,))...)
    else
        error("""`tdvpsweep!()`: `nsite` must be `"dynamic"`, `2`, or `1` !!""")
    end
    engine.abstime += abs(time_step)
    return nothing
end

#################################################################################

