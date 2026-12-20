#################################################################################
#
# MERGE NOTES (for the merging agent; delete this block when merging)
#
# Target: src/mps/sweep.jl. Replace `krylov_extend!(psi::MPS, H; kwargs...)` (with its
# docstring) and `_krylov_addbasis!` by the versions below.
#
# Also:
#  - src/base/solver.jl: add `:extension_maxdim` to `_mps_options`.
#  - Add this line after `extension_cutoff` in the GSE option lists of the docstrings of
#    `krylov_extend!(sysenv::StateEnvs{<:ProjEnv})`, `krylov_extend!(engine::TDVPEngine)`,
#    `tdvpsweep!` and `dynamic_fullsweep!`:
#      - `extension_maxdim::Int = typemax(Int)`: Largest number of states added to each bond
#        by GSE.
#  - docs: mention `extension_maxdim` wherever the GSE options are listed (docs/src/mps/,
#    the how-to on parameters).
#
# Changes in behaviour (besides the new option):
#  - `extension_cutoff` is now the absolute weight of the Krylov vectors that may be
#    discarded at a bond (`use_relative_cutoff = false`). Before, it was relative to the
#    weight outside the current basis, which is tiny once the basis is nearly complete, so
#    GSE kept adding directions of negligible weight.
#  - A bond is not extended if the weight outside its basis is at most `extension_cutoff`
#    (before: if the norm of the projected density matrix was at most 1E-14).
#
#################################################################################

"""
    function krylov_extend!(psi::MPS, H; kwargs...)

Performs Global Subspace Expansion. `H` can be `MPO`, `Vector{MPO}`, `CouplingModel`, or
any environment that defines `applyH`.

#### Named arguments and their default values:
 - `extension_krylovdim::Int = 3`: Number of Krylov vectors used for GSE.
 - `extension_applyH_cutoff::Float64 = Float64_threshold()`: Cutoff for the application of
   the MPO to the MPS.
 - `extension_applyH_maxdim::Int = maxlinkdim(psi) + 2`: Maximum bond/link
   dimension of the resulting MPS after the application of the MPO to the MPS.
 - `extension_applyH_oversample::Int = 10`: Oversampling in `applyH` for `CouplingModel`
   and `Vector{MPO}` (see [`applyH`](@ref applyH(H::CouplingModel, phi::MPS; kwargs...))).
   Not used for a single `MPO` or a user-defined environment.
 - `extension_cutoff::Float64 = 1E-7`: Cutoff for the basis extension step in GSE: the
   largest total weight of the Krylov vectors that may be left out at each bond.
 - `extension_maxdim::Int = typemax(Int)`: Largest number of states added to each bond. The
   states with the largest weights are kept, whatever their QN sector. With QNs, states
   (nearly) degenerate with the last one kept are left out together with it, so that a
   multiplet is never split.

#### Example:
    psi = MPS(sites, [isodd(n) ? "Up" : "Dn" for n = 1 : N])   # a product state
    krylov_extend!(psi, H; extension_applyH_maxdim = 32, extension_maxdim = 16)
"""
function krylov_extend!(psi::MPS, H; kwargs...)

    _check_options("krylov_extend!", exp_solver, kwargs)

    extension_krylovdim::Int = get(kwargs, :extension_krylovdim, 3)
    extension_applyH_cutoff::Float64 = get(kwargs, :extension_applyH_cutoff,
                                           Float64_threshold())
    extension_applyH_maxdim::Int = get(kwargs, :extension_applyH_maxdim,
                                       maxlinkdim(psi) + 2)
    extension_applyH_oversample::Int = get(kwargs, :extension_applyH_oversample, 10)
    extension_cutoff::Float64 = get(kwargs, :extension_cutoff,
                                    1E-7)
    extension_maxdim::Int = get(kwargs, :extension_maxdim, typemax(Int))

    if extension_maxdim < 0
        error("`krylov_extend!()`: `extension_maxdim` cannot be negative !!")
    end

    P = _projenv(H)
    phis = MPS[]

    for k in 1 : extension_krylovdim
        prev = k == 1 ? psi : phis[k - 1]
        phi = _applyH(P, prev;
                      maxdim = extension_applyH_maxdim,
                      cutoff = extension_applyH_cutoff,
                      oversample = extension_applyH_oversample)
        norm(phi) == 0.0 && break
        push!(phis, normalize!(phi))
    end
    length(phis) == 0 && return nothing
    _krylov_addbasis!(psi, phis, extension_cutoff, extension_maxdim)
    return nothing
end

#################################################################################
"""
Copied from https://github.com/ITensor/ITensorTDVP.jl/pull/24/files#diff-d7e5dafa1fb67b61b1e780001c8066ef3f01409e70877cd8647d62ab692c1169.

At each bond, at most `extension_maxdim` states are added: the eigenvectors of the projected
density matrix of the Krylov vectors with the largest eigenvalues, taken over all the QN
sectors together. The density matrix has trace one, so its eigenvalues are absolute weights,
and `extension_cutoff` bounds the total weight that is left out.
"""
function _krylov_addbasis!(psi::MPS, phis::Vector{MPS}, extension_cutoff::Float64,
                           extension_maxdim::Int = typemax(Int))::MPS
    N = length(psi)

    orthogonalize!(psi, N)
    for phi in phis
        orthogonalize!(phi, N)
    end

    s = siteinds(psi)

    for j in reverse(2:N)
        # SVD psi[j] to compute B
        linds = (linkind(psi, j - 1),)
        _, S, B = svd(psi[j], linds...; righttags="Link,l=$(j-1)")
        rinds = uniqueinds(B, S)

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
        if extension_maxdim > 0 && real(tr(PrhoP)) > extension_cutoff
            # Diagonalize projected density matrix PrhoP
            # to compute Bphi, which spans part of right basis
            # of phis which is orthogonal to right basis of psi.
            # The eigenvalues of all the QN blocks are sorted together; with QNs, ITensors
            # drops a (nearly) degenerate pair at the cut together.
            D, Bphi = eigen(PrhoP;
                            cutoff = extension_cutoff,
                            maxdim = extension_maxdim,
                            use_relative_cutoff = false,
                            ishermitian = true,
                            righttags = "bϕ_$j,Link")

            # Form direct sum of B and Bphi over left index
            bψ = commonind(B, S)
            bϕ = commonind(Bphi, D)
            Bx, _ = directsum(B => bψ, Bphi => bϕ; tags = "Link,l=$(j-1)")
        else
            Bx = B
        end

        # Shift ortho center one site left using dag(Bx)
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
