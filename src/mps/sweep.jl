
#################################################################################

"""
    mutable struct SweepData
        sweepcount::Int
        maxchi::Vector{Int}
        energy::Vector{Union{Float64, ComplexF64}}
        entropy::Vector{Float64}
        maxtruncerr::Vector{Float64}
        lasteigs::Vector{Vector{Float64}}
    end

The data recorded after each full sweep, used, e.g., to check convergence. `SweepData()`
returns an empty `SweepData`.
 - `sweepcount::Int`: Number of full sweeps performed.
 - `maxchi::Vector{Int}`: Largest bond dimension after each sweep.
 - `energy::Vector{Union{Float64, ComplexF64}}`: Energy after each sweep.
 - `entropy::Vector{Float64}`: Entanglement entropy of the middle bond after each sweep.
 - `maxtruncerr::Vector{Float64}`: Largest truncation error of each sweep.
 - `lasteigs::Vector{Vector{Float64}}`: The eigenvalues of the reduced density matrix that
   are kept at each bond, from the last half sweep.

The sweeps of a loop-free network fill only `sweepcount`, `maxchi`, `energy` and
`maxtruncerr`, since a network has no middle bond. In iDMRG, `energy` is the energy per site
and `entropy` that of the bond between two cells.
"""
mutable struct SweepData
    sweepcount::Int
    maxchi::Vector{Int}
    energy::Vector{Union{Float64, ComplexF64}}
    entropy::Vector{Float64}
    maxtruncerr::Vector{Float64}
    lasteigs::Vector{Vector{Float64}}
end

SweepData() = SweepData(0, Int[], Float64[], Float64[], Float64[], Float64[])

#################################################################################
"""
    function Base.copy(swdata::SweepData)

Returns a shallow copy of the `SweepData`.
"""
Base.copy(swdata::SweepData) = SweepData(swdata.sweepcount,
                                         Base.copy(swdata.maxchi),
                                         Base.copy(swdata.energy),
                                         Base.copy(swdata.entropy),
                                         Base.copy(swdata.maxtruncerr),
                                         Base.copy(swdata.lasteigs)
                                         )

#################################################################################

"""
    function fullsweep!(sysenv::StateEnvs{<:ProjEnv}, solver, nsite::Int,
                        swdata::SweepData;
                        kwargs...)

Performs a full sweep (left-to-right and right-to-left) of the MPS of `sysenv` with
`solver`, records it in `swdata`, and returns the changes of the energy and of the
entanglement entropy. It is the sweep of `dmrg!` (with `eig_solver`) and of `tdvpsweep!`
with `nsite = 1` or `2` (with `exp_solver`).

#### Arguments:
 - `sysenv::StateEnvs`: Holds the MPS and its environments. Modified.
 - `solver`: Solver for the updates: `eig_solver`, `exp_solver` (with `time_step`), or a
   user-defined solver with the same signature (see `eig_solver`).
 - `nsite::Int`: `1` for single-site updates, `2` for two-site updates.
 - `swdata::SweepData`: The data of the sweeps. Updated.

#### Named arguments and their default values:
 - `time_step::Union{Float64, ComplexF64, Nothing} = nothing`: Time step for TDVP. Each half
   sweep applies ``e^{\\tau H}`` with ``\\tau`` = `time_step`, so a full sweep applies
   ``e^{2\\tau H}``.
 - `normalize::Bool = true`: Whether to normalize after each update.
 - `maxdim::Int = typemax(Int)`: Maximum bond dimension after SVD truncation.
 - `mindim::Int = 1`: Minimum bond dimension after SVD truncation.
 - `cutoff::Float64 = Float64_threshold()`: Cutoff for SVD truncation.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.
 - `noise::Float64 = 0.0`: Strength of the noise, a perturbation of the reduced density
   matrix of each truncation. It cannot be combined with `reverse_step = true`.
 - `reverse_step::Bool = false` if `time_step = nothing`, `true` otherwise: Whether to evolve
   the new orthogonality center backward in time after each update, as TDVP needs. The new
   center is the bond tensor after a single-site update and a site tensor after a two-site
   update. The last update of each half sweep has no backward step.
 - `outputlevel::Int = 1`: `0` prints nothing, `1` prints after every sweep, and `2` after
   every update.

#### Named arguments of the solver and their default values:
See [`eig_solver`](@ref) and [`exp_solver`](@ref).
 - `ishermitian::Bool = true`.
 - `solver_tol::Float64 = 1e-12`.
 - `solver_krylovdim::Int = 5` if `eig_solver`, `30` if `exp_solver`.
 - `solver_maxiter::Int = 2` if `eig_solver`, `100` if `exp_solver`.
 - `solver_outputlevel::Int = 0`: See `verbosity` in KrylovKit.jl.
 - `solver_eager::Bool = false` if `eig_solver`, `true` if `exp_solver`.
 - `solver_check_convergence::Bool = false` if `eig_solver`, `true` if `exp_solver`: Whether
   to raise an error if the solver has not converged.
 - `solver_which_eigenvalue::Symbol = :SR`: Only for `eig_solver`. Which eigenvalue to find:
   `:SR` for the smallest real part, `:LR` for the largest.

#### Return values:
 - `::NamedTuple`: `(energy_change, entropy_change)`, which can be unpacked as
   `dE, dS = fullsweep!(...)`. `energy_change` is the change of the energy since the
   previous sweep, complex if `ishermitian == false`. `entropy_change` is the change of the
   entanglement entropy of the middle bond. Both are `NaN` for the first sweep recorded in
   `swdata`.

#### Example:
    # ten sweeps of two-site DMRG, as dmrg! does with DMRGParams
    sysenv = StateEnvs(psi0, H)
    swdata = SweepData()

    for sweep = 1 : 10
        dE, dS = fullsweep!(sysenv, eig_solver, 2, swdata; maxdim = 64, cutoff = 1e-12)
    end
"""
function fullsweep!(sysenv::StateEnvs{<:ProjEnv}, solver, nsite::Int, swdata::SweepData;
                    kwargs...)::NamedTuple{(:energy_change, :entropy_change)}

    _check_options("fullsweep!", solver, kwargs)
    _reject_options("fullsweep!", kwargs, _dynamic_options,
                    "is an option of the dynamic sweeps only")
    _reject_options("fullsweep!", kwargs, _gse_options,
                    "is an option of `krylov_extend!`, which `fullsweep!` does not call")
    length(sysenv) < 2 && error("`fullsweep!()`: The MPS must have at least two sites !!")

    outputlevel::Int = get(kwargs, :outputlevel, 1)
    noise = get(kwargs, :noise, 0.0)

    !_has_center(sysenv, 1) && move_center!(sysenv, 1)

    @assert isortho(sysenv.psi) && orthocenter(sysenv.psi) == 1

    energy = NaN
    maxtruncerr = 0.0
    # Counted in `swdata` only once the sweep has completed
    sweep = swdata.sweepcount + 1
    N = length(sysenv)
    lasteigs = Vector{Vector{Float64}}(undef, N-1)

    if outputlevel > 1
        println(_heavy_rule)
        flush(stdout)
    end

    sw_time = @elapsed begin
        for bond = 1 : N-1
            # Only the energy of the last update is needed, unless it is printed
            energy, err, _ = _update_position!(sysenv, solver, bond, nsite, "left";
                                               calc_energy = outputlevel > 1, kwargs...)
            maxtruncerr = max(err, maxtruncerr)
            if outputlevel > 1
                println("At left sweep $sweep bond $bond => E=$energy, ",
                        "Err=$(_sci(err))")
                flush(stdout)
            end
            if nsite == 1 && bond == N-1
                energy, _, _ = _update_position!(sysenv, solver, bond+1, nsite, "left";
                                                 calc_energy = outputlevel > 1, kwargs...)
            end
        end

        for bond = (N-1) : -1 : 1
            site = nsite == 1 ? bond+1 : bond
            calc_energy = outputlevel > 1 || (nsite == 2 && bond == 1)
            energy, err, eigs = _update_position!(sysenv, solver, site, nsite, "right";
                                                  calc_energy, kwargs...)
            # add right eigs
            lasteigs[bond] = eigs
            #
            maxtruncerr = max(err, maxtruncerr)
            if outputlevel > 1
                println("At right sweep $sweep bond $bond => E=$energy, ",
                        "Err=$(_sci(err))")
                flush(stdout)
            end
            if nsite == 1 && bond == 1
                # The last update of the sweep: its energy is recorded in `swdata`
                energy, _, _ = _update_position!(sysenv, solver, bond, nsite, "right";
                                                 calc_energy = true, kwargs...)
            end
        end
    end

    swdata.sweepcount = sweep
    push!(swdata.maxchi, maxlinkdim(sysenv.psi))
    push!(swdata.energy, energy)
    mideigs = lasteigs[N ÷ 2]
    push!(swdata.entropy, _entropy(mideigs / sum(mideigs)))
    push!(swdata.maxtruncerr, maxtruncerr)
    swdata.lasteigs = lasteigs

    if swdata.sweepcount > 1
        enerr = swdata.energy[end] - swdata.energy[end-1]
        enterr = swdata.entropy[end] - swdata.entropy[end-1]
    else
        enerr = NaN
        enterr = NaN
    end

    if outputlevel > 0
        println(_rule)
        println("At sweep $(swdata.sweepcount) => ",
                "E=$(swdata.energy[end]), ",
                "S=$(swdata.entropy[end]), ",
                "MaxLinkDim=$(swdata.maxchi[end]), ",
                "Noise=$(_sci(noise))")

        println("At sweep $(swdata.sweepcount) => ",
                "ΔE=$(enerr), ",
                "ΔS=$(enterr), ",
                "MaxErr=$(_sci(maxtruncerr)), ",
                "Time=$(round(sw_time, digits = 3))")

        println(_rule)
        flush(stdout)
    end


    if outputlevel > 1
        println(_heavy_rule)
        flush(stdout)
    end

    return (energy_change = enerr, entropy_change = enterr)
end

#################################################################################

"""
    function dynamic_fullsweep!(sysenv::StateEnvs{<:ProjEnv}, solver,
                                swdata::SweepData;
                                kwargs...)

Performs a full sweep (left-to-right and right-to-left) of the MPS of `sysenv` with
`solver`, choosing between single-site and two-site updates at each bond. Like `fullsweep!`,
it records the sweep in `swdata` and returns the changes of the energy and of the
entanglement entropy. It is the sweep of `tdvpsweep!` with `nsite = "dynamic"`.

The first sweep (`swdata.sweepcount == 0`) and every `extendat`-th sweep begin with Global
Subspace Expansion ([`krylov_extend!`](@ref krylov_extend!(::MPS, ::Any))). A single-site
sweep follows, with `cutoff = 0` but the given `maxdim`, so that the added states are not
truncated before they are used. The next sweep truncates them. If the environment does not
define `applyH`, a two-site sweep replaces the expansion and the single-site sweep.

In the other sweeps, the update at each bond is chosen as follows:
 - If the bond dimension has reached `maxdim`, the update is single-site.
 - With a `time_step` ``\\delta t``, the update is two-site if ``|\\delta t|^2 \\epsilon``
   is larger than `dynamic_threshold`. Here ``\\epsilon`` is the weight that a two-site
   update would add to new directions: the squared norm of the part of ``H|\\psi\\rangle``
   that a two-site update captures but a single-site update does not. In the right-to-left
   half sweep, a bond that had a two-site update in the left-to-right half sweep gets
   another one only if that update grew the bond by a weight larger than
   `dynamic_threshold`.
 - Without a `time_step` (e.g., with `eig_solver`), the update is single-site if the
   smallest eigenvalue of the reduced density matrix that the previous half sweep kept at
   the bond is below `eigthreshold`. Without a previous sweep, the whole sweep is two-site.

#### Arguments:
 - `sysenv::StateEnvs`: Holds the MPS and its environments. Modified.
 - `solver`: Solver for the updates: `eig_solver`, `exp_solver` (with `time_step`), or a
   user-defined solver with the same signature (see `eig_solver`).
 - `swdata::SweepData`: The data of the sweeps. Updated.

#### Named arguments and their default values:
 - `time_step::Union{Float64, ComplexF64, Nothing} = nothing`: Time step for TDVP. Each half
   sweep applies ``e^{\\tau H}`` with ``\\tau`` = `time_step`, so a full sweep applies
   ``e^{2\\tau H}``.
 - `normalize::Bool = true`: Whether to normalize after each update.
 - `maxdim::Int = typemax(Int)`: Maximum bond dimension after SVD truncation.
 - `mindim::Int = 1`: Minimum bond dimension after SVD truncation.
 - `cutoff::Float64 = Float64_threshold()`: Cutoff for SVD truncation.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.
 - `noise::Float64 = 0.0`: Strength of the noise, a perturbation of the reduced density
   matrix of each truncation. It cannot be combined with `reverse_step = true`.
 - `reverse_step::Bool = false` if `time_step = nothing`, `true` otherwise: Whether to evolve
   the new orthogonality center backward in time after each update, as TDVP needs. The new
   center is the bond tensor after a single-site update and a site tensor after a two-site
   update. The last update of each half sweep has no backward step.
 - `outputlevel::Int = 1`: `0` prints nothing, `1` prints after every sweep, and `2` after
   every update.
 - `dynamic_threshold::Float64 = cutoff`: Threshold for the choice between single-site and
   two-site updates when `time_step` is given.
 - `eigthreshold::Float64 = 1e-12`: Threshold for the choice between single-site and
   two-site updates when `time_step = nothing`.
 - `extendat::Union{Nothing, Int} = nothing`: When to perform Global Subspace Expansion.
   With `nothing`, only at the first sweep. With a positive integer, at the first sweep and
   at every `extendat`-th sweep. With `-1`, never. Any other value raises an error. The
   sweep after an expansion truncates only with `maxdim`, so its bond dimensions can be
   larger than with the given `cutoff`.

#### Named arguments of the solver and their default values:
See [`eig_solver`](@ref) and [`exp_solver`](@ref).
 - `ishermitian::Bool = true`.
 - `solver_tol::Float64 = 1e-12`.
 - `solver_krylovdim::Int = 5` if `eig_solver`, `30` if `exp_solver`.
 - `solver_maxiter::Int = 2` if `eig_solver`, `100` if `exp_solver`.
 - `solver_outputlevel::Int = 0`: See `verbosity` in KrylovKit.jl.
 - `solver_eager::Bool = false` if `eig_solver`, `true` if `exp_solver`.
 - `solver_check_convergence::Bool = false` if `eig_solver`, `true` if `exp_solver`: Whether
   to raise an error if the solver has not converged.
 - `solver_which_eigenvalue::Symbol = :SR`: Only for `eig_solver`. Which eigenvalue to find:
   `:SR` for the smallest real part, `:LR` for the largest.

#### Named arguments for Global Subspace Expansion and their default values:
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

#### Return values:
 - `::NamedTuple`: `(energy_change, entropy_change)`, which can be unpacked as
   `dE, dS = dynamic_fullsweep!(...)`. `energy_change` is the change of the energy since
   the previous sweep, complex if `ishermitian == false`. `entropy_change` is the change of
   the entanglement entropy of the middle bond. Both are `NaN` for the first sweep recorded
   in `swdata`.

#### Example:
    # real-time evolution by dt per sweep: half of the step in each direction, as
    # tdvpsweep!(engine, -im * dt; extendat = 5) does
    sysenv = StateEnvs(psi0, H)
    swdata = SweepData()

    for step = 1 : 100
        dynamic_fullsweep!(sysenv, exp_solver, swdata; time_step = -0.5im * dt,
                           maxdim = 128, cutoff = 1e-12, extendat = 5)
    end
"""
function dynamic_fullsweep!(sysenv::StateEnvs{<:ProjEnv}, solver, swdata::SweepData;
                            eigthreshold::Float64 = 1e-12,
                            extendat::Union{Nothing, Int} = nothing,
                            kwargs...)::NamedTuple{(:energy_change, :entropy_change)}

    _check_options("dynamic_fullsweep!", solver, kwargs)
    length(sysenv) < 2 &&
        error("`dynamic_fullsweep!()`: The MPS must have at least two sites !!")
    if !isnothing(extendat) && extendat != -1 && extendat < 1
        error("`dynamic_fullsweep!()`: `extendat` must be `nothing`, `-1` or positive !!")
    end

    time_step::Union{Float64, ComplexF64, Nothing} = get(kwargs, :time_step, nothing)
    cutoff::Float64 = get(kwargs, :cutoff, Float64_threshold())
    dynamic_threshold::Float64 = get(kwargs, :dynamic_threshold, cutoff)
    outputlevel::Int = get(kwargs, :outputlevel, 1)
    noise::Float64 = get(kwargs, :noise, 0.0)
    reverse_step::Bool = get(kwargs, :reverse_step, isnothing(time_step) ? false : true)

    # Any nonzero noise: a negative one would also skip the backward step
    if !_noiseless(noise) && reverse_step
        error("`dynamic_fullsweep!()`: `noise` must be zero with `reverse_step = true` !!")
    end

    # Global Subspace Expansion followed by a single-site sweep without cutoff
    if extendat != -1 && (swdata.sweepcount == 0 ||
                          (!isnothing(extendat) && (swdata.sweepcount+1) % extendat == 0))
        # The options of the sweep: without those of the dynamic sweeps and of the expansion
        sweepkwargs = _without_options(kwargs, (_dynamic_options..., _gse_options...))
        if _has_applyH(sysenv.PH)
            # Options of a user-defined solver are not options of `krylov_extend!`
            krylov_extend!(sysenv; filter(x -> first(x) in _mps_options, collect(kwargs))...)
            return fullsweep!(sysenv, solver, 1, swdata; sweepkwargs..., cutoff = 0.0,
                              noise = 0.0)
        else
            return fullsweep!(sysenv, solver, 2, swdata; sweepkwargs...)
        end
    end

    # Without a time step, the updates are chosen from the spectra of the previous sweep
    if isnothing(time_step) && length(swdata.lasteigs) != length(sysenv) - 1
        return fullsweep!(sysenv, solver, 2, swdata;
                          _without_options(kwargs, (_dynamic_options..., _gse_options...))...)
    end

    !_has_center(sysenv, 1) && move_center!(sysenv, 1)

    @assert isortho(sysenv.psi) && orthocenter(sysenv.psi) == 1

    energy = NaN
    maxtruncerr = 0.0
    # Counted in `swdata` only once the sweep has completed
    sweep = swdata.sweepcount + 1
    N = length(sysenv)

    # `grown[bond]` is `1` (`-1`) if the two-site update at `bond` in the left-to-right
    # half sweep has (has not) grown the bond, `0` otherwise
    grown = zeros(Int, N-1)

    if outputlevel > 1
        println(_heavy_rule)
        flush(stdout)
    end

    sw_time = @elapsed begin
        for ortho in ("left", "right")
            energy, err = _dynamic_halfsweep!(sysenv, solver, swdata, ortho, grown,
                                              eigthreshold, dynamic_threshold;
                                              kwargs...)
            maxtruncerr = max(err, maxtruncerr)
        end
    end

    swdata.sweepcount = sweep
    lasteigs = swdata.lasteigs
    push!(swdata.maxchi, maxlinkdim(sysenv.psi))
    push!(swdata.energy, energy)
    mideigs = lasteigs[N ÷ 2]
    push!(swdata.entropy, _entropy(mideigs / sum(mideigs)))
    push!(swdata.maxtruncerr, maxtruncerr)

    if swdata.sweepcount > 1
        enerr = swdata.energy[end] - swdata.energy[end-1]
        enterr = swdata.entropy[end] - swdata.entropy[end-1]
    else
        enerr = NaN
        enterr = NaN
    end

    if outputlevel > 0
        println(_rule)
        println("At sweep $(swdata.sweepcount) => ",
                "E=$(swdata.energy[end]), ",
                "S=$(swdata.entropy[end]), ",
                "MaxLinkDim=$(swdata.maxchi[end]), ",
                "Noise=$(_sci(noise))")
        println("At sweep $(swdata.sweepcount) => ",
                "ΔE=$(enerr), ",
                "ΔS=$(enterr), ",
                "MaxErr=$(_sci(maxtruncerr)), ",
                "Time=$(round(sw_time, digits = 3))")

        println(_rule)
        flush(stdout)
    end


    if outputlevel > 1
        println(_heavy_rule)
        flush(stdout)
    end

    return (energy_change = enerr, entropy_change = enterr)
end

#################################################################################

# One half sweep of `dynamic_fullsweep!`, left-to-right for `ortho = "left"`. Sets
# `swdata.lasteigs` and returns the last energy and the largest truncation error.
function _dynamic_halfsweep!(sysenv::StateEnvs{<:ProjEnv}, solver, swdata::SweepData,
                             ortho::String,
                             grown::Vector{Int},
                             eigthreshold::Float64,
                             dynamic_threshold::Float64;
                             kwargs...)::Tuple{Union{Float64, ComplexF64}, Float64}

    time_step::Union{Float64, ComplexF64, Nothing} = get(kwargs, :time_step, nothing)
    normalize::Bool = get(kwargs, :normalize, true)
    outputlevel::Int = get(kwargs, :outputlevel, 1)
    reverse_step::Bool = get(kwargs, :reverse_step, isnothing(time_step) ? false : true)

    N = length(sysenv)
    energy = NaN
    maxtruncerr = 0.0
    lasteigs = Vector{Vector{Float64}}(undef, N-1)
    bonds = ortho == "left" ? (1 : N-1) : ((N-1) : -1 : 1)

    # `true` if the reverse step of the previous two-site update has not been done yet
    pending = false

    for bond in bonds
        nsite = _dynamic_nsite(sysenv, swdata, bond, ortho, grown,
                               eigthreshold, dynamic_threshold; kwargs...)

        # The reverse step at the site shared with the previous two-site update, followed
        # by a single-site update at that site, gives back the same tensor: skip both
        evolve = true
        if pending
            shared = ortho == "left" ? bond : bond + 1
            if nsite == 2
                _backward_site!(sysenv, solver, shared, time_step, normalize;
                                calc_energy = false, kwargs...)
            else
                evolve = false
            end
            pending = false
        end

        # Only the energy of the last update is needed, unless it is printed
        calc_energy = (outputlevel > 1 ||
                       (ortho == "right" && nsite == 2 && bond == bonds[end]))
        if nsite == 2
            olddim = dim(commonind(sysenv.psi[bond], sysenv.psi[bond+1]))
            if reverse_step && bond != bonds[end]
                energy, err, eigs = _update_position!(sysenv, solver, bond, nsite, ortho;
                                                      calc_energy, kwargs...,
                                                      reverse_step = false)
                pending = true
            else
                energy, err, eigs = _update_position!(sysenv, solver, bond, nsite, ortho;
                                                      calc_energy, kwargs...)
            end
            ortho == "left" &&
                (grown[bond] = _has_grown(eigs, olddim, dynamic_threshold) ? 1 : -1)
        else
            site = ortho == "left" ? bond : bond + 1
            energy, err, eigs = _update_position!(sysenv, solver, site, nsite, ortho;
                                                  evolve, calc_energy, kwargs...)
        end

        lasteigs[bond] = eigs
        maxtruncerr = max(err, maxtruncerr)
        if outputlevel > 1
            # The sweep is counted in `swdata` only when it completes
            println("At $ortho sweep $(swdata.sweepcount + 1) bond $bond => E=$energy, ",
                    "Err=$(_sci(err)), nsite=$nsite")
            flush(stdout)
        end

        if nsite == 1 && bond == bonds[end]
            site = ortho == "left" ? N : 1
            energy, _, _ = _update_position!(sysenv, solver, site, nsite, ortho;
                                             calc_energy = outputlevel > 1 || ortho == "right",
                                             kwargs...)
        end
    end
    swdata.lasteigs = lasteigs

    return energy, maxtruncerr
end

#################################################################################

# Chooses between single-site (`1`) and two-site (`2`) update at `bond` in
# `dynamic_fullsweep!`.
function _dynamic_nsite(sysenv::StateEnvs{<:ProjEnv}, swdata::SweepData, bond::Int,
                        ortho::String,
                        grown::Vector{Int},
                        eigthreshold::Float64,
                        dynamic_threshold::Float64;
                        kwargs...)::Int

    time_step::Union{Float64, ComplexF64, Nothing} = get(kwargs, :time_step, nothing)
    maxdim::Int = get(kwargs, :maxdim, typemax(Int))

    dim(commonind(sysenv.psi[bond], sysenv.psi[bond+1])) >= maxdim && return 1

    # Without a time step (e.g., `eig_solver`)
    isnothing(time_step) && return swdata.lasteigs[bond][end] < eigthreshold ? 1 : 2

    # The two-site update at this bond in the left-to-right half sweep tells whether
    # the bond still grows
    ortho == "right" && grown[bond] != 0 && return grown[bond] > 0 ? 2 : 1

    err = _projection_error(sysenv, bond, ortho)
    return abs2(time_step) * err > dynamic_threshold ? 2 : 1
end

#################################################################################

# Whether the weight of the Schmidt values beyond `olddim` is larger than `threshold`.
function _has_grown(eigs::Vector{Float64}, olddim::Int, threshold::Float64)::Bool
    length(eigs) <= olddim && return false
    return sum(sort(eigs)[1 : length(eigs) - olddim]) > threshold
end

#################################################################################

"""
    function krylov_extend!(psi::MPS, H; kwargs...)

Enlarges the bonds of the MPS `psi` in place by Global Subspace Expansion (GSE), without
changing the state. The basis of every bond gets the states that carry the largest weight of
the Krylov vectors ``H|\\psi\\rangle, H^2|\\psi\\rangle, \\ldots`` outside the present basis.

Use it before sweeps that cannot grow the bonds by themselves, such as single-site TDVP, or
to leave a local minimum of DMRG. The main options are `extension_applyH_maxdim`, the bond
dimension of the Krylov vectors, and `extension_maxdim`, the largest number of states added
to each bond.

With QNs, measure a copy of `psi` right after the expansion. Moving the orthogonality center
of `psi`, as `measure` does, drops the added states in the symmetry sectors that have no
weight yet.

#### Arguments:
 - `psi::MPS`: The state. Modified.
 - `H`: The Hamiltonian: an `MPO`, a `Vector{MPO}`, a `CouplingModel`, or any environment
   that defines `applyH`.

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
 - `extension_cutoff::Float64 = 1e-7`: The largest total weight of the Krylov vectors that
   may be left out at each bond. It is at least the rounding level, `Float64_threshold()`
   times the number of candidate states.
 - `extension_maxdim::Int = typemax(Int)`: Largest number of states added to each bond. The
   states with the largest weights are kept, whatever their symmetry sector. With QNs, a
   group of (nearly) degenerate states is never split: if the cut falls inside it, the whole
   group is left out. If that would leave out every state, the whole group is added instead,
   a few states more than `extension_maxdim`.

#### Example:
    # a product state, whose bonds GSE enlarges
    neel = [isodd(n) ? "Up" : "Dn" for n = 1 : N]
    psi = MPS(sites, neel)

    krylov_extend!(psi, H; extension_applyH_maxdim = 32, extension_maxdim = 16)
"""
function krylov_extend!(psi::MPS, H; kwargs...)

    _check_options("krylov_extend!", exp_solver, kwargs; pairing = false)

    extension_krylovdim::Int = get(kwargs, :extension_krylovdim, 3)
    extension_applyH_cutoff::Float64 = get(kwargs, :extension_applyH_cutoff,
                                           Float64_threshold())
    extension_applyH_maxdim::Int = get(kwargs, :extension_applyH_maxdim,
                                       maxlinkdim(psi) + 2)
    extension_applyH_oversample::Int = get(kwargs, :extension_applyH_oversample, 10)
    extension_applyH_sketch_cutoff::Float64 = get(kwargs, :extension_applyH_sketch_cutoff,
                                                  Float64_threshold())
    extension_cutoff::Float64 = get(kwargs, :extension_cutoff,
                                    1e-7)
    extension_maxdim::Int = get(kwargs, :extension_maxdim, typemax(Int))

    if extension_maxdim < 0
        error("`krylov_extend!()`: `extension_maxdim` cannot be negative !!")
    end

    _check_krylov_qns(psi, H)
    P = _projenv(H)
    _has_applyH(P) || error("`krylov_extend!()`: The environment does not define `applyH` !!")
    phis = MPS[]

    for ii = 1 : extension_krylovdim
        prev = ii == 1 ? psi : phis[ii - 1]
        phi = _applyH(P, prev;
                      maxdim = extension_applyH_maxdim,
                      cutoff = extension_applyH_cutoff,
                      oversample = extension_applyH_oversample,
                      sketch_cutoff = extension_applyH_sketch_cutoff)
        # An environment of the user is not checked, but the vectors it returns are
        _check_qns("krylov_extend!", hasqns(psi), hasqns(phi),
                   "the MPS and the result of `applyH`")
        norm(phi) == 0.0 && break
        push!(phis, normalize!(phi))
    end
    length(phis) == 0 && return nothing
    _krylov_addbasis!(psi, phis, extension_cutoff, extension_maxdim)
    return nothing
end

#################################################################################

"""
    function krylov_extend!(sysenv::StateEnvs{<:ProjEnv}; kwargs...)

Enlarges the bonds of the MPS of `sysenv` by Global Subspace Expansion (GSE), without
changing the state, as [`krylov_extend!(psi, H)`](@ref krylov_extend!(::MPS, ::Any)) does.
The Hamiltonian is that of the environment, which must define `applyH`, as all the built-in
environments do. All the environments are recomputed at the next update, and `sysenv` is
set to two-site updates (`nsite = 2`).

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
 - `extension_cutoff::Float64 = 1e-7`: The largest total weight of the Krylov vectors that
   may be left out at each bond. It is at least the rounding level, `Float64_threshold()`
   times the number of candidate states.
 - `extension_maxdim::Int = typemax(Int)`: Largest number of states added to each bond by
   GSE; see [`krylov_extend!(psi, H)`](@ref krylov_extend!(::MPS, ::Any)).
 - `outputlevel::Int = 1`: `0` prints nothing, `1` prints the options, the largest bond
   dimension after the expansion and its time.

#### Example:
    sysenv = StateEnvs(psi0, H)

    # DMRG up to a small bond dimension
    params_small = DMRGParams(; maxdim = [16, 32], nsweeps = [4, 4], cutoff = 1e-12)
    dmrg!(sysenv, params_small, 2)

    # expansion, to leave a local minimum: up to 32 more states on each bond
    krylov_extend!(sysenv; extension_applyH_maxdim = 64, extension_maxdim = 32)

    # DMRG with the final bond dimension
    params_final = DMRGParams(; maxdim = [64, 128], nsweeps = [4, 4], cutoff = 1e-12)
    dmrg!(sysenv, params_final, 2)
"""
function krylov_extend!(sysenv::StateEnvs{<:ProjEnv}; kwargs...)::Nothing

    _check_options("krylov_extend!", exp_solver, kwargs; pairing = false)
    _has_applyH(sysenv.PH) ||
        error("`krylov_extend!()`: The environment does not define `applyH` !!")

    extension_krylovdim::Int = get(kwargs, :extension_krylovdim, 3)
    extension_applyH_cutoff::Float64 = get(kwargs, :extension_applyH_cutoff,
                                           Float64_threshold())
    extension_applyH_maxdim::Int = get(kwargs, :extension_applyH_maxdim,
                                       maxlinkdim(sysenv.psi) + 2)
    extension_cutoff::Float64 = get(kwargs, :extension_cutoff,
                                    1e-7)
    extension_maxdim::Int = get(kwargs, :extension_maxdim, typemax(Int))

    kr_time = @elapsed begin

        krylov_extend!(sysenv.psi, sysenv.PH; kwargs...)
        invalidate_env!(sysenv.PH, 1, length(sysenv))
        set_nsite!(sysenv, 2)
    end

    outputlevel::Int = get(kwargs, :outputlevel, 1)
    if outputlevel > 0
        println(_rule)
        println("Global Subspace Expansion: KrylovDim=$extension_krylovdim, ",
                "applyH Cutoff=$(_sci(extension_applyH_cutoff)), ",
                "applyH MaxDim=$extension_applyH_maxdim")

        println("Global Subspace Expansion: Cutoff=$(_sci(extension_cutoff)), ",
                "MaxAdded=$(extension_maxdim == typemax(Int) ? "none" : extension_maxdim), ",
                "MaxLinkDim=$(maxlinkdim(sysenv.psi)), Time=$(round(kr_time, digits = 3))")
        println(_rule)
        flush(stdout)
    end

    return nothing
end

#################################################################################

# Adds the basis of the Krylov vectors `phis` to `psi` (adapted from
# https://github.com/ITensor/ITensorTDVP.jl/pull/24). At each bond, at most `extension_maxdim`
# states are added: the eigenvectors of the projected density matrix of the Krylov vectors
# with the largest eigenvalues, taken over all the symmetry sectors together. The density
# matrix has trace one, so its eigenvalues are absolute weights, and `extension_cutoff` bounds
# the total weight that is left out.
function _krylov_addbasis!(psi::MPS, phis::Vector{MPS}, extension_cutoff::Float64,
                           extension_maxdim::Int = typemax(Int))::MPS
    N = length(psi)

    orthogonalize!(psi, N)
    for phi in phis
        orthogonalize!(phi, N)
    end

    s = siteinds(psi)

    for j = N : -1 : 2
        # SVD psi[j] to compute B
        linds = (linkind(psi, j - 1),)
        _, S, B = svd(psi[j], linds...; righttags = "Link,l=$(j-1)")
        rinds = uniqueinds(B, S)
        # Weights below the rounding errors of the projection are left out
        cutoff = _gse_cutoff(extension_cutoff, prod(dim, rinds))

        # Make projector
        Id = ITensor(1.0)
        for r in rinds
            Id *= denseblocks(delta(r', dag(r)))
        end
        P = Id - prime(B, rinds) * dag(B)

        # Sum phi density matrices
        rho = ITensor()
        for phi in phis
            rho += prime(phi[j], rinds) * dag(phi[j])
        end
        rho /= tr(rho)

        # Apply projector
        PrhoP = apply(apply(P, rho), P)

        # Weight of the Krylov vectors outside the right basis of psi
        if extension_maxdim > 0 && real(tr(PrhoP)) > cutoff
            # Diagonalize projected density matrix PrhoP
            # to compute Bphi, which spans part of right basis
            # of phis which is orthogonal to right basis of psi.
            # The eigenvalues of all the QN blocks are sorted together; with QNs, ITensors
            # drops a (nearly) degenerate pair at the cut together.
            D, Bphi = eigen(PrhoP;
                            cutoff = cutoff,
                            maxdim = extension_maxdim,
                            use_relative_cutoff = false,
                            ishermitian = true,
                            righttags = "bϕ_$j,Link")
            bϕ = commonind(Bphi, D)

            # Every state was left out (with QNs, the cut went through a group of degenerate
            # weights at the top): the cut at `extension_maxdim` and the cutoff, by hand, then
            # moved to the end of the degenerate group, a few states more than
            # `extension_maxdim`
            if isnothing(bϕ) || dim(bϕ) == 0
                _, _, spec = eigen(PrhoP; ishermitian = true)
                eigs = sort(abs.(spec.eigs); rev = true)
                n = min(extension_maxdim, length(eigs))
                truncerr = sum(eigs[n + 1 : end]; init = 0.0)
                while n > 1 && truncerr + eigs[n] <= cutoff
                    truncerr += eigs[n]
                    n -= 1
                end
                n = _degenerate_group_end(eigs, n)
                D, Bphi = eigen(PrhoP;
                                maxdim = n,
                                ishermitian = true,
                                righttags = "bϕ_$j,Link")
                bϕ = commonind(Bphi, D)
            end

            # Form direct sum of B and Bphi over left index
            bψ = commonind(B, S)
            Bx, _ = directsum(B => bψ, Bphi => bϕ; tags = "Link,l=$(j-1)")
        else
            Bx = B
        end

        # Shift orthogonality center one site left using dag(Bx)
        # and replace tensor at site j with Bx
        psi[j - 1] = psi[j - 1] * (psi[j] * dag(Bx))
        psi[j] = Bx
        for phi in phis
            phi[j - 1] = phi[j - 1] * (phi[j] * dag(Bx))
            phi[j] = Bx
        end
    end
    orthogonalize!(psi, 1)
    return psi
end

#################################################################################

#################################################################################

# The Hamiltonian of `krylov_extend!` must have QNs if and only if the MPS has (an environment
# given by the user is not checked)
_check_krylov_qns(psi::MPS, H::MPO)::Nothing =
    _check_qns("krylov_extend!", hasqns(psi), hasqns(H), "the MPS and the `MPO`")

_check_krylov_qns(psi::MPS, Hs::Vector{MPO})::Nothing =
    foreach(H -> _check_krylov_qns(psi, H), Hs)

_check_krylov_qns(psi::MPS, H::CouplingModel)::Nothing =
    _check_qns("krylov_extend!", hasqns(psi), hasqns(siteinds(H)),
               "the MPS and the `CouplingModel`")

_check_krylov_qns(psi::MPS, P::ProjEnv)::Nothing = _check_env_qns("krylov_extend!", P, psi)
