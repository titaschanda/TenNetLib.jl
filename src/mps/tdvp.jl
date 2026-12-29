
#################################################################################

"""
    mutable struct TDVPEngine{T, S}
        sysenv::StateEnvs{T, S}
        swdata::SweepData
        abstime::Float64
    end

A TDVP time evolution in progress: the state with its environments, the data of the sweeps,
and the time evolved so far. The state is an `MPS` or a loop-free network.
 - `sysenv::StateEnvs`: The state `psi` and its environments `PH`.
 - `swdata::SweepData`: The data of each full sweep.
 - `abstime::Float64`: The time evolved so far.
"""
mutable struct TDVPEngine{T, S}
    sysenv::StateEnvs{T, S}
    swdata::SweepData
    abstime::Float64
end

#################################################################################

"""
    function Base.copy(engine::TDVPEngine)

Returns a shallow copy of the `TDVPEngine`.
"""
Base.copy(engine::TDVPEngine) = TDVPEngine(Base.copy(engine.sysenv),
                                           Base.copy(engine.swdata), engine.abstime)

#################################################################################

"""
    function TDVPEngine(psi::MPS, H::Union{MPO, Vector{MPO}, CouplingModel})

Returns a `TDVPEngine` that evolves a copy of the MPS `psi` in time with the Hamiltonian
`H`: an `MPO`, a `Vector{MPO}` (their sum) or a `CouplingModel`. `psi` itself is not
changed. Each call of
[`tdvpsweep!`](@ref tdvpsweep!(::TDVPEngine{<:ProjEnv}, ::Union{Float64, ComplexF64}))
makes one time step, and [`getpsi`](@ref getpsi(::TDVPEngine)) returns the state.

#### Example:
    engine = TDVPEngine(psi0, H)

    sz = Float64[]
    for step = 1 : 100
        tdvpsweep!(engine, -im * dt; nsite = 2, maxdim = 128, cutoff = 1e-12)

        psi = getpsi(engine)
        sz_mid = measure(Float64, psi, "Sz", N ÷ 2)
        push!(sz, sz_mid)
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

Returns a `TDVPEngine` that evolves the MPS of an existing `StateEnvs`, for example after
`dmrg!` or with a user-defined environment. The environments already computed are reused.

The engine works on `sysenv` itself, not on a copy, so `sysenv` changes with the time
evolution. Use `TDVPEngine(copy(sysenv))` to keep `sysenv` unchanged.
"""
TDVPEngine(sysenv::StateEnvs{<:ProjEnv}) = TDVPEngine(sysenv, SweepData(), 0.0)

#################################################################################

"""
    function TDVPEngine(psi::MPS, H::Union{MPO, Vector{MPO}, CouplingModel},
                        Ms::Vector{MPS}; weight::Real)

Returns a `TDVPEngine` as `TDVPEngine(psi, H)` does, with `weight` times the projector onto
each penalty state of `Ms` added to `H`.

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

Returns a shallow copy of the state of the engine, an `MPS` or a loop-free network. Measure
this copy rather than the state inside the engine: the measurements move the orthogonality
center of the state they are given.

#### Example:
    tdvpsweep!(engine, -im * dt; nsite = 2, maxdim = 128, cutoff = 1e-12)

    psi = getpsi(engine)
    sz = measure(Float64, psi, "Sz")
"""
function getpsi(engine::TDVPEngine)
    return Base.copy(engine.sysenv.psi)
end

#################################################################################

"""
    function sweepcount(engine::TDVPEngine)

Returns the number of sweeps performed so far.
"""
sweepcount(engine::TDVPEngine) = engine.swdata.sweepcount

#################################################################################

"""
    function getenergy(engine::TDVPEngine)

Returns the energy of the state after the last sweep.
"""
getenergy(engine::TDVPEngine) = engine.swdata.energy[end]

#################################################################################

"""
    function getentropy(engine::TDVPEngine{<:ProjEnv})

Returns the entanglement entropy of the middle bond of the MPS after the last sweep. For a
loop-free network, use `entanglement_entropy(getpsi(engine), link)` instead.
"""
getentropy(engine::TDVPEngine{<:ProjEnv}) = engine.swdata.entropy[end]

#################################################################################

"""
    function maxchi(engine::TDVPEngine)

Returns the largest bond dimension of the state after the last sweep.
"""
maxchi(engine::TDVPEngine) = engine.swdata.maxchi[end]

#################################################################################

"""
    function totalerror(engine::TDVPEngine)

Returns the sum of the largest truncation errors of all the sweeps performed so far.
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

Enlarges the bonds of the state of the engine, an `MPS` or a loop-free network, by Global
Subspace Expansion (GSE), as `krylov_extend!(engine.sysenv; kwargs...)` does. The state
itself does not change. With `nsite = 1` or `2`, `tdvpsweep!` never performs the expansion.
Call this function before the steps that need it, e.g., with single-site sweeps, which
cannot grow the bonds by themselves.

The environment must define `applyH`, as all the built-in environments do. All the
environments are recomputed afterwards. For an `MPS`, the `StateEnvs` is also set to
two-site updates (`nsite = 2`).

#### Named arguments and their default values:
 - `extension_krylovdim::Int = 3`: Number of Krylov vectors used for GSE.
 - `extension_applyH_cutoff::Float64 = Float64_threshold()`: Cutoff of `applyH` for the
   Krylov vectors.
 - `extension_applyH_maxdim::Int = maxlinkdim(psi) + 2`: Maximum bond dimension of the
   Krylov vectors.
 - `extension_applyH_oversample::Int = 10`: Only for an MPS: oversampling in `applyH` for
   `CouplingModel` and `Vector{MPO}` (see
   [`applyH`](@ref applyH(H::CouplingModel, phi::MPS; kwargs...))). Not used for a single
   `MPO` or a user-defined environment.
 - `extension_applyH_sketch_cutoff::Float64 = Float64_threshold()`: Only for an MPS:
   `sketch_cutoff` of `applyH` for `CouplingModel` and `Vector{MPO}`, the cutoff of the SVDs
   that build its basis. Not used for a single `MPO` or a user-defined environment.
 - `extension_applyH_operator_cutoff::Float64 = Float64_threshold()`: Only for a loop-free
   network with a `CouplingModel`: cutoff for the compression of the operator built from its
   terms (see [`applyH(H::CouplingModel, phi::AbstractLFTN; kwargs...)`](@ref)). For an
   MPS, it raises an error.
 - `extension_applyH_cache_operator::Bool = true`: Only for a loop-free network with a
   `CouplingModel`: whether the environment keeps that operator for the next expansions. For
   an MPS, it raises an error.
 - `extension_cutoff::Float64 = 1e-7`: The largest total weight of the Krylov vectors that
   may be left out at each bond. It is at least the rounding level, `Float64_threshold()`
   times the number of candidate states.
 - `extension_maxdim::Int = typemax(Int)`: Largest number of states added to each bond by
   GSE; see [`krylov_extend!(psi, H)`](@ref krylov_extend!(::MPS, ::Any)).
 - `outputlevel::Int = 1`: `0` prints nothing, `1` prints the options, the largest bond
   dimension after the expansion and its time.

#### Example:
    engine = TDVPEngine(psi0, H)

    # single-site sweeps, with an expansion before the steps 1, 11, 21, ...
    for step = 1 : 100
        step % 10 == 1 && krylov_extend!(engine; extension_maxdim = 16)
        tdvpsweep!(engine, -im * dt; nsite = 1, maxdim = 128, cutoff = 1e-12)
    end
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
    function updateH!(engine::TDVPEngine{<:ProjEnv},
                      H::Union{MPO, Vector{MPO}, CouplingModel})

Replaces the Hamiltonian of the engine by `H`, e.g., for a Hamiltonian that depends on time.
The state is kept, and all the environments are recalculated. `H` must be of the same kind
as the Hamiltonian that the engine was created with. The engine must have no penalty
states: an engine with penalty states needs the method with `Ms`.

#### Example:
    # hamiltonian(t): a function that returns the MPO of H(t)
    H0 = hamiltonian(0.0)
    engine = TDVPEngine(psi0, H0)

    # each step with the Hamiltonian at its middle
    for step = 1 : 100
        t = (step - 0.5) * dt
        Ht = hamiltonian(t)
        updateH!(engine, Ht)
        tdvpsweep!(engine, -im * dt; nsite = 2, maxdim = 128, cutoff = 1e-12)
    end
"""
updateH!(engine::TDVPEngine{<:ProjEnv},
         H::T) where T <: Union{MPO, Vector{MPO}, CouplingModel} =
    updateH!(engine.sysenv, H)

#################################################################################

"""
    function updateH!(engine::TDVPEngine{<:ProjEnv},
                      H::Union{MPO, Vector{MPO}, CouplingModel}, Ms::Vector{MPS};
                      weight::Real)

Replaces the Hamiltonian of the engine by `H` and its penalty states by `Ms`. The state is
kept, and all the environments are recalculated. `H` must be of the same kind as the
Hamiltonian that the engine was created with, and the engine must have penalty states.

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

Evolves the MPS of `engine` in place by one time step: one TDVP sweep applies
``e^{\\tau H}`` to the state, where ``\\tau`` is `time_step`. For real time with step `dt`,
`time_step` is `-im * dt`. For imaginary time with step `dbeta`, it is `-dbeta`. Each half
sweep uses half of the step, and [`abstime(engine)`](@ref abstime(engine::TDVPEngine))
grows by `abs(time_step)`.

With the default `nsite = "dynamic"`, the bonds that need to grow get two-site updates and
the others single-site updates. The first sweep of the engine also begins with a Global
Subspace Expansion (see `extendat`). With `nsite = 1`, the bonds cannot grow: call
[`krylov_extend!`](@ref krylov_extend!(engine::TDVPEngine; kwargs...)) to grow them.

#### Arguments:
 - `engine::TDVPEngine`: The engine of an `MPS`. Modified.
 - `time_step::Union{Float64, ComplexF64}`: The step ``\\tau`` of ``e^{\\tau H}``.

#### Named arguments and their default values:
 - `nsite::Union{Int, String} = "dynamic"`: `2` for two-site sweeps, `1` for single-site
   sweeps, and `"dynamic"` for [`dynamic_fullsweep!`](@ref).
 - `maxdim::Int = typemax(Int)`: Maximum bond dimension after SVD truncation.
 - `cutoff::Float64 = Float64_threshold()`: Cutoff for SVD truncation.
 - `extendat::Union{Nothing, Int} = nothing`: Only for `nsite = "dynamic"`: the sweeps that
   begin with a Global Subspace Expansion, followed by a single-site sweep with
   `cutoff = 0`. With `nothing`, the first sweep of the engine. With a positive integer, the
   first sweep and every `extendat`-th sweep. With `-1`, none. See
   [`dynamic_fullsweep!`](@ref). With `nsite = 1` or `2`, any value but `nothing` and `-1`
   raises an error.
 - `dynamic_threshold::Float64 = cutoff`: Only for `nsite = "dynamic"`: the threshold for
   the choice between single-site and two-site updates. In the criterion of
   [`dynamic_fullsweep!`](@ref), the time step is that of a half sweep, `time_step / 2`.
 - `outputlevel::Int = 1`: `0` prints nothing, `1` prints after every sweep, and `2` after
   every update.
 - `normalize::Bool = true`: Whether to normalize after each update.
 - `mindim::Int = 1`: Minimum bond dimension after SVD truncation.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.

#### Named arguments of the solver and their default values:
See [`exp_solver`](@ref).
 - `ishermitian::Bool = true`.
 - `solver_tol::Float64 = 1e-12`.
 - `solver_krylovdim::Int = 30`.
 - `solver_maxiter::Int = 100`.
 - `solver_outputlevel::Int = 0`: See `verbosity` in KrylovKit.jl.
 - `solver_eager::Bool = true`.
 - `solver_check_convergence::Bool = true`: Whether to raise an error if the solver has
   not converged.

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
 - `extension_cutoff::Float64 = 1e-7`: The largest total weight of the Krylov vectors that
   may be left out at each bond. It is at least the rounding level, `Float64_threshold()`
   times the number of candidate states.
 - `extension_maxdim::Int = typemax(Int)`: Largest number of states added to each bond by
   GSE; see [`krylov_extend!(psi, H)`](@ref krylov_extend!(::MPS, ::Any)).

#### Example:
    engine = TDVPEngine(psi0, H)

    # real time
    tdvpsweep!(engine, -im * dt; nsite = 2, maxdim = 128, cutoff = 1e-12)

    # imaginary time
    tdvpsweep!(engine, -dbeta; nsite = 2, maxdim = 128, cutoff = 1e-12)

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

