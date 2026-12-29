#################################################################################
#
# Environments of a unit-cell MPS with a unit-cell MPO (fixed points of the transfer matrix).
#
# `GL[i]` is the left environment on the bond right of site `i`: the contraction of all the
# sites up to `i` with `AL`, `W`, `dag(AL)'`. Its indices are the link of `AL` (ket), its
# primed dual (bra) and the link of `W`. `GR[i]` is the right environment on the same bond,
# from all the sites after `i` with `AR`. Channel by channel:
#  - left: identity channel = identity matrix (`AL` is left-canonical); channels of the parts
#    iterated to their fixed point (exact after a finite number of cell transfers for an MPO
#    compressed without loss: a part never returns to itself); complete channel from a linear
#    solve, with the energy per cell subtracted;
#  - right: the same with the complete channel = identity and the linear solve on the identity
#    channel.
# At every bond, the fixed-point part of the solved channel (its overlap with `C C'` or
# `C' C`) is removed: it would only shift the effective Hamiltonians by a constant, which the
# Galerkin error does not see.
#
#################################################################################

"""
    mutable struct UnitCellEnvs{I <: Index}
        psi::UnitCellMPS{I}
        H::UnitCellMPO{I}
        GL::CellVector
        GR::CellVector
        energy::Float64
        ageL::Vector{Int}
        ageR::Vector{Int}
        midsweep::Bool
    end

A unit-cell MPS together with the environments of a unit-cell MPO on every bond of the cell.
VUMPS and iDMRG update it in place, as the sweeps of DMRG update a `StateEnvs` for a finite
MPS.

 - `psi::UnitCellMPS{I}`: The state.
 - `H::UnitCellMPO{I}`: The Hamiltonian.
 - `GL::CellVector`, `GR::CellVector`: The left and right environments on the bond right of
   each site.
 - `energy::Float64`: The energy per cell, from the left environments computed as fixed
   points. iDMRG sweeps by hand (`fullsweep!`, `update_position!`) do not update it.
 - `ageL::Vector{Int}`, `ageR::Vector{Int}`: For each bond, the number of sites the iDMRG
   sweeps have added to its left and right environments since they were last computed as
   fixed points (`0` for fixed points).
 - `midsweep::Bool`: Whether an iDMRG sweep (`update_position!`) has started and not ended.
"""
mutable struct UnitCellEnvs{I <: Index}
    psi::UnitCellMPS{I}
    H::UnitCellMPO{I}
    GL::CellVector
    GR::CellVector
    energy::Float64
    ageL::Vector{Int}
    ageR::Vector{Int}
    midsweep::Bool
end

#################################################################################

"""
    function UnitCellEnvs(psi::UnitCellMPS{I}, H::UnitCellMPO{I};
                          kwargs...) where I <: Index

Returns the `UnitCellEnvs` of an infinite MPS: a copy of the state `psi` together with the
environments of the Hamiltonian `H`, computed as fixed points of the transfer matrix.

#### Arguments:
 - `psi::UnitCellMPS{I}`: The state, of which a copy is stored.
 - `H::UnitCellMPO{I}`: The Hamiltonian, with the same site indices.

#### Named arguments and their default values:
 - `envs_tol::Float64 = 1e-12`: Tolerance of the linear solve of the environments, relative
   to the norm of its right-hand side.

#### Example:
    sysenv = UnitCellEnvs(psi, H)
    energy = sysenv.energy / length(psi)  # energy per site
"""
function UnitCellEnvs(psi::UnitCellMPS{I}, H::UnitCellMPO{I};
                      kwargs...)::UnitCellEnvs{I} where I <: Index
    _check_known_options("UnitCellEnvs", kwargs, (:envs_tol,))
    envs_tol::Float64 = get(kwargs, :envs_tol, _default_envs_tol)
    psi.sites == H.sites || error("`UnitCellEnvs()`: `psi` and `H` have different sites !!")
    GL, eL = _left_environments(psi, H, nothing; tol = envs_tol)
    GR, _ = _right_environments(psi, H, nothing; tol = envs_tol)
    L = length(psi)
    # a copy: the iDMRG sweeps change the tensors of the state in place
    return UnitCellEnvs(copy(psi), H, GL, GR, eL, zeros(Int, L), zeros(Int, L), false)
end

#################################################################################

# The state of `sysenv` replaced by `psi`, with its environments. The linear solves start from
# the environments of `sysenv` where the links are the same.
function _set_state!(sysenv::UnitCellEnvs, psi::UnitCellMPS; envs_tol::Float64)::Nothing
    L = length(psi)
    GL, e = _left_environments(psi, sysenv.H, sysenv.GL[L]; tol = envs_tol)
    GR, _ = _right_environments(psi, sysenv.H, sysenv.GR[L]; tol = envs_tol)
    sysenv.psi = psi
    sysenv.GL = GL
    sysenv.GR = GR
    sysenv.energy = e
    fill!(sysenv.ageL, 0)
    fill!(sysenv.ageR, 0)
    sysenv.midsweep = false
    return nothing
end

#################################################################################

# Whether the state is in the mixed canonical form with the fixed-point environments. It is
# not after iDMRG sweeps (`fullsweep!` without `idmrg!`): they grow the environments and leave
# the state in the form of the sweeps, which serves only further sweeps.
_settled(sysenv::UnitCellEnvs)::Bool = all(iszero, sysenv.ageL) && all(iszero, sysenv.ageR)

function _check_settled(fname::String, sysenv::UnitCellEnvs)::Nothing
    _settled(sysenv) ||
        error("`$fname()`: The state is in the middle of iDMRG sweeps; see `getpsi` !!")
    return nothing
end

#################################################################################

# Between iDMRG sweeps, not in the middle of one
function _check_between_sweeps(fname::String, sysenv::UnitCellEnvs)::Nothing
    sysenv.midsweep && error("`$fname()`: The state is in the middle of an iDMRG sweep !!")
    return nothing
end

#################################################################################

# The state after whole iDMRG sweeps, in the mixed canonical form, from the right-canonical
# tensors of the last sweep. In the sweeps, the last of them is `C[L-1]^-1 AL[L] C[L]`, far
# from an isometry when the sweeps have not converged and `C[L-1]` has small singular values.
# With `regauge_alg = "qr"` or `"polar"`, it is replaced by the right isometry from
# `AL[L] C[L]` and `C[L-1]` (the regauge of VUMPS). With `"inverse"` (default), it is kept.
function _swept_state(fname::String, sysenv::UnitCellEnvs;
                      regauge_alg::String = "inverse")::UnitCellMPS
    _check_between_sweeps(fname, sysenv)
    psi = sysenv.psi
    L = length(psi)
    AR = CellVector([psi.AR[ii] for ii = 1 : L])
    regauge_alg == "inverse" ||
        (AR[L] = _regauge_right(psi.C[L - 1], psi.AL[L] * psi.C[L], regauge_alg))
    return _mixed_gauge(fname, AR, psi.sites; check_injective = false)
end

#################################################################################

"""
    function getpsi(sysenv::UnitCellEnvs)

Returns a copy of the state of `sysenv` in the mixed canonical form, as `getpsi` does for a
finite MPS. `sysenv` is not changed.

After iDMRG sweeps by hand (`fullsweep!` without `idmrg!`), the state is first brought to that
form from the right-canonical tensors of the last sweep, as at the end of `idmrg!`. Since
`sysenv` is not changed, this is done at every call. In the middle of a sweep, it raises an
error.

The last tensor of the cell is then the one made in the sweeps, with the inverse of the bond
tensor on its left, as with the default `regauge_alg = "inverse"` of `idmrg!`. The gauge
fixing has the default tolerance of `mixed_gauge!`, `10 * Float64_threshold()`.

#### Arguments:
 - `sysenv::UnitCellEnvs`: Holds the state and its environments. Not changed.

#### Return values:
 - `::UnitCellMPS`: A copy of the state, in the mixed canonical form.

#### Example:
    data = vumps!(sysenv, params)
    psi = getpsi(sysenv)
"""
getpsi(sysenv::UnitCellEnvs)::UnitCellMPS =
    _settled(sysenv) ? copy(sysenv.psi) : _swept_state("getpsi", sysenv)

#################################################################################

"""
    function ITensorMPS.truncate!(sysenv::UnitCellEnvs; kwargs...)

Truncates every bond of the state of `sysenv` as `truncate!(psi)` does, with the same
tolerance of the gauge fixing, and returns the largest discarded weight. If states were
removed, it then recomputes the environments. Use it to continue with `vumps!` at a smaller
bond dimension.

#### Arguments:
 - `sysenv::UnitCellEnvs`: Holds the state and its environments. Modified.

#### Named arguments and their default values:
 - `cutoff::Float64 = Float64_threshold()`: On each bond, the discarded singular values
   ``\\sigma_k`` satisfy ``\\sum_{\\mathrm{discarded}} \\sigma_k^2 \\le \\mathrm{cutoff}``.
 - `maxdim::Int = typemax(Int)`: Maximum bond dimension.
 - `envs_tol::Float64 = 1e-12`: Tolerance of the linear solve of the environments.

#### Return values:
 - `::Float64`: The largest discarded weight over the bonds.

#### Example:
    params64 = VUMPSParams(; maxdim = 64, niter = 100, galerkin_tol = 1e-6)
    vumps!(sysenv, params64)

    truncate!(sysenv; maxdim = 32)

    params32 = VUMPSParams(; maxdim = 32, niter = 40, galerkin_tol = 1e-6)
    vumps!(sysenv, params32)
"""
function ITensorMPS.truncate!(sysenv::UnitCellEnvs; kwargs...)::Float64
    fname = "truncate!"
    _check_known_options(fname, kwargs, (:cutoff, :maxdim, :envs_tol))
    _check_settled(fname, sysenv)
    cutoff::Float64 = get(kwargs, :cutoff, Float64_threshold())
    maxdim::Int = get(kwargs, :maxdim, typemax(Int))
    envs_tol::Float64 = get(kwargs, :envs_tol, _default_envs_tol)
    truncerr, _ = _truncate!(fname, sysenv, cutoff, maxdim; envs_tol = envs_tol,
                             gauge_tol = _default_gauge_tol(),
                             gauge_maxiter = _default_gauge_maxiter)
    return truncerr
end

#################################################################################

# Truncates every bond of the state of `sysenv` with `cutoff` (discarded weight) and `maxdim`
# (`_truncated`) and recomputes the environments. Returns the largest discarded weight and,
# for the bond right of each site, whether states were removed there.
function _truncate!(fname::String, sysenv::UnitCellEnvs, cutoff::Float64, maxdim::Int;
                    envs_tol::Float64, gauge_tol::Float64,
                    gauge_maxiter::Int)::Tuple{Float64, Vector{Bool}}
    new, truncerr, removed = _truncated(fname, sysenv.psi, cutoff, maxdim;
                                        gauge_tol = gauge_tol, gauge_maxiter = gauge_maxiter)
    any(removed) && _set_state!(sysenv, new; envs_tol = envs_tol)
    return truncerr, removed
end

#################################################################################

# The environment `G` moved across one site with the tensor `A` of the state and `W` of the
# MPO: a left environment with `AL`, from bond i - 1 to i, or a right one with `AR`, from
# bond i to i - 1
_env_site(G::ITensor, A::ITensor, W::ITensor)::ITensor = ((G * A) * W) * prime(dag(A))

#################################################################################

# One cell of the transfer matrix applied to `x` on the bond at the cell edge, in cell 1. With
# `left`, it uses `AL`, from the edge of cell 0 to that of cell 1. Otherwise it uses `AR`, from
# the edge of cell 1 to that of cell 0, and the result is moved to cell 1. With the MPO `W`,
# `x` is an environment. With `W = nothing`, `x` is a matrix on the ket and primed bra links
# (identity on the sites), and the bra has the tensors `B` of the same sites (by default `A`:
# one state).
function _transfer_cell(x::ITensor, A::CellVector, W::Union{Nothing, CellVector},
                        sites::Vector{<:Index}, left::Bool, B::CellVector = A)::ITensor
    L = length(A)
    left && (x = _translate_cell(x, -1))
    for ii in (left ? (1 : L) : (L : -1 : 1))
        Aii = A[ii]
        x = isnothing(W) ? (x * Aii) * prime(dag(B[ii]), uniqueinds(B[ii], (sites[ii],))) :
                           _env_site(x, Aii, W[ii])
    end
    return left ? x : _translate_cell(x, 1)
end

#################################################################################

# The identity matrix on the bond link `l` of an environment (`l` as the ket tensor holds it)
_env_identity(l::Index)::ITensor = denseblocks(delta(l, dag(l)'))

#################################################################################

# The warning of a linear solve of the environments that has not converged
function _warn_unconverged(fname::String, info)::Nothing
    info.converged < 1 &&
        @warn "`$fname()`: Environment not converged (residual " *
              "$(round(info.normres, sigdigits = 2))); may be harmless."
    return nothing
end

#################################################################################

# The part channels of an environment at the cell edge. Returns the fixed point `G` of
# `G = G0 + project(transfer(G))` and its transfer `transfer(G)`, from which the caller takes
# the solved channel. `G0` holds the fixed channel, and `project` keeps only the part
# channels. For an MPO compressed without loss, the parts never return to themselves, so at
# most `nexact` transfers give them exactly. The transfer that leaves `G` unchanged is that of
# the fixed point, and is not computed again. An MPO compressed with a cutoff has a geometric
# tail. Then the fixed point comes from a linear solve, started from the transfers.
function _iterate_parts(fname::String, G0::ITensor, transfer, project, nexact::Int,
                        tol::Float64)::Tuple{ITensor, ITensor}
    G = G0
    change = Inf
    for _ = 1 : nexact
        TG = transfer(G)
        Gnew = G0 + project(TG)
        change = norm(Gnew - G)
        change == 0 && return G, TG
        G = Gnew
    end
    change <= tol * max(norm(G), 1.0) && return G, transfer(G)
    G, info = linsolve(x -> x - project(transfer(x)), G0, G; rtol = tol,
                       atol = Float64_threshold(), krylovdim = _krylov_dim,
                       maxiter = _krylov_maxiter, ishermitian = false)
    _warn_unconverged(fname, info)
    return G, transfer(G)
end

#################################################################################

# The effective Hamiltonian of `AC` of site `pos` (environments of the bonds on both sides)
function _heff_ac(sysenv::UnitCellEnvs, pos::Int)
    GL, GR, W = sysenv.GL[pos - 1], sysenv.GR[pos], sysenv.H.W[pos]
    return x::ITensor -> noprime(((GL * x) * W) * GR)
end

# The effective Hamiltonian of `C` of the bond right of site `pos`
function _heff_c(sysenv::UnitCellEnvs, pos::Int)
    GL, GR = sysenv.GL[pos], sysenv.GR[pos]
    return x::ITensor -> noprime((GL * x) * GR)
end

# The effective Hamiltonian of the two sites `b`, `b + 1` (two-site iDMRG, and the growth of
# the bond right of site `b`)
function _heff_twosite(sysenv::UnitCellEnvs, b::Int)
    GL, GR = sysenv.GL[b - 1], sysenv.GR[b + 1]
    W1, W2 = sysenv.H.W[b], sysenv.H.W[b + 1]
    return x::ITensor -> noprime((((GL * x) * W1) * W2) * GR)
end

#################################################################################

# The left environments of all the bonds of the cell and the energy per cell. `GLguess`: the
# left environment of bond L from earlier, the start of the linear solve.
function _left_environments(psi::UnitCellMPS, H::UnitCellMPO,
                            GLguess::Union{Nothing, ITensor};
                            tol::Float64)::Tuple{CellVector, Float64}
    fname = "_left_environments"
    L = length(psi)
    AL, W = psi.AL, H.W
    l = _bond_link(fname, AL, L)
    w = _bond_link(fname, W, L)
    Id = _env_identity(l)
    channel(G, k) = G * onehot(dag(w) => k)
    embed(X, k) = X * onehot(w => k)
    transfer(G) = _transfer_cell(G, AL, W, psi.sites, true)

    # Identity channel (exact) and part channels (iterated)
    G0 = embed(Id, H.idpos[L])
    project(Y) = Y - embed(channel(Y, H.idpos[L]), H.idpos[L]) -
                 embed(channel(Y, H.cpos[L]), H.cpos[L])
    G, TG = _iterate_parts(fname, G0, transfer, project, cld(H.maxrange - 1, L) + 1, tol)

    # Complete channel: x - T(x) + (x . rho) Id = Y - e Id, with rho = C C' the right fixed
    # point of the transfer matrix of AL
    Yc = channel(TG, H.cpos[L])
    rho = _bond_rho(psi.C[L], l)
    e = _real_energy(fname, scalar(Yc * rho))
    Tc(x::ITensor) = _transfer_cell(x, AL, nothing, psi.sites, true)
    b = Yc - e * Id
    x0 = (isnothing(GLguess) || !hasinds(GLguess, l, w)) ? b : channel(GLguess, H.cpos[L])
    x, info = linsolve(y -> y - Tc(y) + scalar(y * rho) * Id, b, x0;
                       rtol = tol, atol = Float64_threshold(), krylovdim = _krylov_dim,
                       maxiter = _krylov_maxiter, ishermitian = false)
    _warn_unconverged(fname, info)
    x -= scalar(x * rho) * Id
    G += embed(x, H.cpos[L])

    # The other bonds of the cell
    GL = CellVector(Vector{ITensor}(undef, L))
    GL[L] = G
    for ii = 1 : L - 1
        G = _env_site(GL[ii - 1], AL[ii], W[ii])
        li = _bond_link(fname, AL, ii)
        wi = _bond_link(fname, W, ii)
        rhoi = _bond_rho(psi.C[ii], li)
        Gc = G * onehot(dag(wi) => H.cpos[ii])
        GL[ii] = G - scalar(Gc * rhoi) * _env_identity(li) * onehot(wi => H.cpos[ii])
    end
    return GL, e
end

#################################################################################

# The right environments of all the bonds of the cell and the energy per cell (see
# `_left_environments`)
function _right_environments(psi::UnitCellMPS, H::UnitCellMPO,
                             GRguess::Union{Nothing, ITensor};
                             tol::Float64)::Tuple{CellVector, Float64}
    fname = "_right_environments"
    L = length(psi)
    AR, W = psi.AR, H.W
    r = dag(_bond_link(fname, AR, L))
    w = _bond_link(fname, W, L)
    Id = _env_identity(r)
    channel(G, k) = G * onehot(w => k)
    embed(X, k) = X * onehot(dag(w) => k)
    transfer(G) = _transfer_cell(G, AR, W, psi.sites, false)

    # Complete channel (exact) and part channels (iterated)
    G0 = embed(Id, H.cpos[L])
    project(Y) = Y - embed(channel(Y, H.idpos[L]), H.idpos[L]) -
                 embed(channel(Y, H.cpos[L]), H.cpos[L])
    G, TG = _iterate_parts(fname, G0, transfer, project, cld(H.maxrange - 1, L) + 1, tol)

    # Identity channel, with rho = C' C the left fixed point of the transfer matrix of AR
    Yid = channel(TG, H.idpos[L])
    rho = _bond_rho(psi.C[L], r)
    e = _real_energy(fname, scalar(Yid * rho))
    Tid(x::ITensor) = _transfer_cell(x, AR, nothing, psi.sites, false)
    b = Yid - e * Id
    x0 = (isnothing(GRguess) || !hasinds(GRguess, r, w)) ? b : channel(GRguess, H.idpos[L])
    x, info = linsolve(y -> y - Tid(y) + scalar(y * rho) * Id, b, x0;
                       rtol = tol, atol = Float64_threshold(), krylovdim = _krylov_dim,
                       maxiter = _krylov_maxiter, ishermitian = false)
    _warn_unconverged(fname, info)
    x -= scalar(x * rho) * Id
    G += embed(x, H.idpos[L])

    GR = CellVector(Vector{ITensor}(undef, L))
    GR[L] = G
    for ii = L - 1 : -1 : 1
        G = _env_site(GR[ii + 1], AR[ii + 1], W[ii + 1])
        ri = dag(_bond_link(fname, AR, ii))
        wi = _bond_link(fname, W, ii)
        rhoi = _bond_rho(psi.C[ii], ri)
        Gid = G * onehot(wi => H.idpos[ii])
        GR[ii] = G - scalar(Gid * rhoi) * _env_identity(ri) * onehot(dag(wi) => H.idpos[ii])
    end
    return GR, e
end

#################################################################################

# The energy per cell, real for a Hermitian Hamiltonian
function _real_energy(fname::String, e::Number)::Float64
    abs(imag(e)) > 1e-10 * max(abs(e), 1.0) &&
        @warn "`$fname()`: Complex energy $e (Hamiltonian not Hermitian?)."
    return real(e)
end

#################################################################################
