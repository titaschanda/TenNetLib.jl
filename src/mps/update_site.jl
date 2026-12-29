
#################################################################################

"""
    function halfsweep_done(N::Int, pos::Int, nsite::Int, ortho::String)::Bool

Returns whether the update at `pos` is the last one of its half sweep (left-to-right or
right-to-left).

#### Arguments:
 - `N::Int`: Length of the MPS.
 - `pos::Int`: Current position.
 - `nsite::Int`: `1` for a single-site update and `2` for a two-site update.
 - `ortho::String`: Direction of the sweep: `"left"` for left-to-right, `"right"` for
   right-to-left.
"""
function halfsweep_done(N::Int, pos::Int, nsite::Int, ortho::String)::Bool
    if pos == 1 && ortho == "right"
        return true
    elseif pos == N && ortho == "left" && nsite == 1
        return true
    elseif pos == N-1 && ortho == "left" && nsite == 2
        return true
    else
        return false
    end
end

#################################################################################

function _update_two_site!(sysenv::StateEnvs{<:ProjEnv}, solver, pos::Int, ortho::String,
                           time_step::Union{Float64, ComplexF64, Nothing},
                           normalize::Bool,
                           maxdim::Int,
                           mindim::Int,
                           cutoff::Float64,
                           svd_alg::String,
                           noise::Float64,
                           reverse_step::Bool;
                           calc_energy::Bool = true,
                           kwargs...)::Tuple{Union{Float64, ComplexF64},
                                             Float64, Vector{Float64}}
    # Sanity check
    @assert pos > 0 && pos < length(sysenv)
    @assert (orthocenter(sysenv.psi) == pos && ortho == "left") ||
        (orthocenter(sysenv.psi) == pos+1 && ortho == "right")

    ishermitian = get(kwargs, :ishermitian, true)
    nsite = 2
    set_nsite!(sysenv, nsite)
    phi = sysenv.psi[pos] * sysenv.psi[pos+1]
    position!(sysenv, pos)
    energy, phi = solver(sysenv, phi, time_step; kwargs...)
    normalize && (phi = phi / norm(phi))

    # The energy is computed only if it is asked for (`calc_energy`); when a reverse step
    # follows, it is computed there instead, after the backward evolution
    backward = reverse_step && !halfsweep_done(length(sysenv), pos, nsite, ortho)
    isnan(energy) && calc_energy && !backward && (energy = _energy(sysenv, phi, ishermitian))

    drho = nothing
    if !_noiseless(noise)
        drho = noise * noiseterm(sysenv.PH, phi, ortho)
    end

    spec = replacebond!(
        sysenv.psi,
        pos,
        phi;
        maxdim = maxdim,
        mindim = mindim,
        cutoff = cutoff,
        eigen_perturbation = drho,
        ortho = ortho,
        normalize = normalize,
        which_decomp = nothing,
        svd_alg = svd_alg
    )

    if backward
        pos1 = ortho == "left" ? pos+1 : pos
        energy = _backward_site!(sysenv, solver, pos1, time_step, normalize;
                                 calc_energy, kwargs...)
    end

    return energy, spec.truncerr, spec.eigs
end

#################################################################################

# Backward evolution of the orthogonality center at site `pos1`, done after a two-site
# update in TDVP. Returns the energy (`NaN` if `calc_energy = false` and the solver does
# not give it).
function _backward_site!(sysenv::StateEnvs{<:ProjEnv}, solver, pos1::Int,
                         time_step::Union{Float64, ComplexF64, Nothing},
                         normalize::Bool;
                         calc_energy::Bool = true,
                         kwargs...)::Union{Float64, ComplexF64}
    ishermitian = get(kwargs, :ishermitian, true)
    phi0 = sysenv.psi[pos1]
    set_nsite!(sysenv, 1)
    position!(sysenv, pos1)
    energy, phi0 = solver(sysenv, phi0, -time_step; kwargs...)
    normalize && (phi0 = phi0 / norm(phi0))
    isnan(energy) && calc_energy && (energy = _energy(sysenv, phi0, ishermitian))
    sysenv.psi[pos1] = phi0
    return energy
end

#################################################################################

# Energy `<phi|H|phi> / <phi|phi>` of the local tensor `phi` with the current environment
function _energy(sysenv::StateEnvs{<:ProjEnv}, phi::ITensor,
                 ishermitian::Bool)::Union{Float64, ComplexF64}
    en = scalar(dag(phi) * sysenv.PH(phi)) / real(scalar(dag(phi) * phi))
    return ishermitian ? real(en) : ComplexF64(en)
end

#################################################################################

# Squared norm of the part of `H|ψ⟩` that a two-site update at bond `pos` captures but a
# single-site update does not:
# ϵ = ‖(1 - P_L) H θ (1 - P_R)‖², with θ = ψ[pos] ψ[pos+1], P_L the projector onto the
# left basis of the bond, and P_R the projector onto its right basis.
function _projection_error(sysenv::StateEnvs{<:ProjEnv}, pos::Int, ortho::String)::Float64
    center = ortho == "left" ? pos : pos + 1
    !_has_center(sysenv, center) && move_center!(sysenv, center)

    set_nsite!(sysenv, 2)
    position!(sysenv, pos)

    A = sysenv.psi[pos]
    B = sysenv.psi[pos+1]
    eta = product(sysenv.PH, A * B)

    # The orthogonality center is turned into an isometry
    if ortho == "left"
        A, _ = qr(A, uniqueinds(A, B))
    else
        B, _ = qr(B, uniqueinds(B, A))
    end

    eta -= A * (dag(A) * eta)
    eta -= (eta * dag(B)) * B
    return norm(eta)^2
end

#################################################################################

function _update_one_site!(sysenv::StateEnvs{<:ProjEnv}, solver, pos::Int, ortho::String,
                           time_step::Union{Float64, ComplexF64, Nothing},
                           normalize::Bool,
                           maxdim::Int,
                           mindim::Int,
                           cutoff::Float64,
                           svd_alg::String,
                           noise::Float64,
                           reverse_step::Bool;
                           evolve::Bool = true,
                           calc_energy::Bool = true,
                           kwargs...)::Tuple{Union{Float64, ComplexF64},
                                             Float64, Vector{Float64}}

    # Sanity check
    @assert pos > 0 && pos <= length(sysenv)
    @assert orthocenter(sysenv.psi) == pos

    ishermitian = get(kwargs, :ishermitian, true)
    nsite = 1
    set_nsite!(sysenv, nsite)
    phi = sysenv.psi[pos]
    position!(sysenv, pos)
    # `evolve = false` skips the update of the site tensor; the SVD and the reverse step
    # are still done
    energy = NaN
    evolve && ((energy, phi) = solver(sysenv, phi, time_step; kwargs...))
    # A new tensor: with `evolve = false`, `phi` is still the tensor of the MPS, which its
    # copies share
    normalize && (phi = phi / norm(phi))

    # The energy is computed only if it is asked for (`calc_energy`); when a reverse step
    # follows, it is computed there instead, after the backward evolution
    backward = (reverse_step && !halfsweep_done(length(sysenv), pos, nsite, ortho)
               && _noiseless(noise))
    isnan(energy) && calc_energy && !backward && (energy = _energy(sysenv, phi, ishermitian))

    truncerr = 0.0
    eigs::Vector{Float64} = Float64[]

    if halfsweep_done(length(sysenv), pos, nsite, ortho)
        sysenv.psi[pos] = phi
    else
        posnext = ortho == "left" ? pos+1 : pos-1
        pos0 = ortho == "left" ? pos : pos-1

        if !_noiseless(noise)
            phi *= sysenv.psi[posnext]
            set_nsite!(sysenv, nsite+1)
            position!(sysenv, pos0)
            drho = noise * noiseterm(sysenv.PH, phi, ortho)

            spec = replacebond!(
                sysenv.psi,
                pos0,
                phi;
                maxdim = maxdim,
                mindim = mindim,
                cutoff = cutoff,
                eigen_perturbation = drho,
                ortho = ortho,
                normalize = normalize,
                which_decomp = nothing,
                svd_alg = svd_alg
            )
            truncerr = spec.truncerr
            eigs = spec.eigs
            set_nsite!(sysenv, nsite)

        else
            uinds = uniqueinds(phi, sysenv.psi[posnext])
            origtag = tags(commonind(sysenv.psi[pos], sysenv.psi[posnext]))

            U, S, V, spec = svd(
                phi, uinds;
                maxdim = maxdim,
                mindim = mindim,
                cutoff = cutoff,
                alg = svd_alg,
                lefttags = origtag)

            normalize && normalize!(S)
            sysenv.psi[pos] = U
            phi0 = S*V
            ortho == "left" && setleftlim!(sysenv.psi, pos)
            ortho == "right" && setrightlim!(sysenv.psi, pos)
            truncerr = spec.truncerr
            eigs = spec.eigs

            if backward
                pos1 = ortho == "left" ? pos + 1 : pos
                set_nsite!(sysenv, nsite - 1)
                position!(sysenv, pos1)
                energy, phi0 = solver(sysenv, phi0, -time_step; kwargs...)
                normalize && (phi0 = phi0 / norm(phi0))
                isnan(energy) && calc_energy && (energy = _energy(sysenv, phi0, ishermitian))
            end
            sysenv.psi[posnext] = phi0 * sysenv.psi[posnext]
        end
    end
    return energy, truncerr, eigs
end

#################################################################################

"""
    function update_position!(sysenv::StateEnvs{<:ProjEnv}, solver, pos::Int,
                              nsite::Int, ortho::String; kwargs...)

Updates one site (`nsite = 1`) or one bond (`nsite = 2`) of the MPS of `sysenv` with
`solver`, as one step of a sweep in the direction `ortho`. Returns the energy, the
truncation error and the spectrum at the bond. If the orthogonality center is not at the
updated sites, it is moved there first.

#### Arguments:
 - `sysenv::StateEnvs`: Holds the MPS and its environments. Modified.
 - `solver`: Solver for the update: `eig_solver`, `exp_solver` (with `time_step`), or a
   user-defined solver with the same signature (see `eig_solver`).
 - `pos::Int`: Position of the site (`nsite = 1`), or of the first site of the bond
   (`nsite = 2`).
 - `nsite::Int`: `1` for a single-site update, `2` for a two-site update.
 - `ortho::String`: Direction of the sweep: `"left"` for left-to-right, `"right"` for
   right-to-left.

#### Named arguments and their default values:
 - `time_step::Union{Float64, ComplexF64, Nothing} = nothing`: Time step for TDVP, passed to
   the solver: `exp_solver` applies ``e^{\\tau H_{\\mathrm{eff}}}`` with ``\\tau`` =
   `time_step`.
 - `normalize::Bool = true`: Whether to normalize after the update.
 - `maxdim::Int = typemax(Int)`: Maximum bond dimension after SVD truncation.
 - `mindim::Int = 1`: Minimum bond dimension after SVD truncation.
 - `cutoff::Float64 = Float64_threshold()`: Cutoff for SVD truncation.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.
 - `noise::Float64 = 0.0`: Strength of the noise, a perturbation of the reduced density
   matrix of the truncation. It cannot be combined with `reverse_step = true`.
 - `reverse_step::Bool = false` if `time_step = nothing`, `true` otherwise: Whether to evolve
   the new orthogonality center backward in time after the update, as TDVP needs. The new
   center is the bond tensor after a single-site update and a site tensor after a two-site
   update. The last update of a half sweep has no backward step.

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
 - `::Union{Float64, ComplexF64}`: The energy, computed also with `exp_solver`. It is
   complex if `ishermitian == false`.
 - `::Float64`: The truncation error.
 - `::Vector{Float64}`: The eigenvalues of the reduced density matrix that are kept at the
   bond, i.e., the squared singular values. With `noise`, they are those of the perturbed
   density matrix. The vector is empty after a single-site update at the end of a half
   sweep: that update truncates no bond, and its truncation error is `0`.

#### Example:
    # a two-site sweep, from left to right and back, as fullsweep! does
    sysenv = StateEnvs(psi0, H)

    for j = 1 : N - 1
        update_position!(sysenv, eig_solver, j, 2, "left"; maxdim = 64, cutoff = 1e-12)
    end

    for j = N - 1 : -1 : 1
        update_position!(sysenv, eig_solver, j, 2, "right"; maxdim = 64, cutoff = 1e-12)
    end
"""
update_position!(sysenv::StateEnvs{<:ProjEnv}, solver,
                 pos::Int, nsite::Int, ortho::String;
                 kwargs...)::Tuple{Union{Float64, ComplexF64}, Float64, Vector{Float64}} =
                     _update_position!(sysenv, solver, pos, nsite, ortho; kwargs...)

#################################################################################

# `evolve = false` skips the update of the site tensor in a single-site update (used by
# `dynamic_fullsweep!` when the update would undo the reverse step just before it).
# `calc_energy = false` skips the computation of the energy when the solver does not give
# it (e.g., `exp_solver`). The returned energy is then `NaN`.
function _update_position!(sysenv::StateEnvs{<:ProjEnv}, solver,
                           pos::Int, nsite::Int, ortho::String;
                           evolve::Bool = true,
                           calc_energy::Bool = true,
                           kwargs...)::Tuple{Union{Float64, ComplexF64},
                                             Float64, Vector{Float64}}

    _check_options("update_position!", solver, kwargs)

    time_step::Union{Float64, ComplexF64, Nothing} = get(kwargs, :time_step, nothing)
    normalize::Bool = get(kwargs, :normalize, true)

    # SVD/Decomp Algs
    maxdim::Int = get(kwargs, :maxdim, typemax(Int))
    mindim::Int = get(kwargs, :mindim, 1)
    cutoff::Float64 = get(kwargs, :cutoff, Float64_threshold())
    svd_alg::String = get(kwargs, :svd_alg, "divide_and_conquer")

    noise::Float64 = get(kwargs, :noise, 0.0)
    reverse_step::Bool = get(kwargs, :reverse_step, isnothing(time_step) ? false : true)

    # Any nonzero noise: a negative one would also skip the backward step
    if !_noiseless(noise) && reverse_step
        error("`update_position!()`: `noise` must be zero with `reverse_step = true` !!")
    end

    # Make sure that the orthogonality center is where the update needs it
    if (nsite == 1 || nsite == 2) && 1 <= pos <= length(sysenv) - nsite + 1
        center = (nsite == 2 && ortho == "right") ? pos + 1 : pos
        !_has_center(sysenv, center) && move_center!(sysenv, center)
    end

    if nsite == 2
        return _update_two_site!(sysenv, solver, pos, ortho,
                                 time_step,
                                 normalize,
                                 maxdim,
                                 mindim,
                                 cutoff,
                                 svd_alg,
                                 noise,
                                 reverse_step;
                                 calc_energy,
                                 kwargs...)
    elseif nsite == 1
        return _update_one_site!(sysenv, solver, pos, ortho,
                                 time_step,
                                 normalize,
                                 maxdim,
                                 mindim,
                                 cutoff,
                                 svd_alg,
                                 noise,
                                 reverse_step;
                                 evolve,
                                 calc_energy,
                                 kwargs...)
    else
        error("`update_position!()`: `nsite=$nsite` is not implemented !!")
    end
end

#################################################################################
