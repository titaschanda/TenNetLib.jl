#################################################################################

"""
    function krylov_extend!(psi::AbstractLFTN, H; kwargs...)

Performs Global Subspace Expansion (GSE) of the loop-free tensor network `psi`: enlarges the
basis of every link with the states that carry the largest weight of the Krylov vectors
``H|\\psi\\rangle, H^2|\\psi\\rangle, \\ldots`` outside the present basis. The state does
not change; its orthogonality center ends at the first node of `default_sweeppath(psi)`. `H`
can be a `CouplingModel`, an `LFTNO` or `BTTNO`, or any environment that defines `applyH`.

!!! warning "Bond dimension"
    Without `extension_maxdim`, a link can grow by up to about
    `extension_krylovdim * extension_applyH_maxdim` states. The cost of an update grows as
    ``m^{k+1}`` at a node with ``k`` links of dimension ``m`` (``m^4`` in a binary tree), so
    the sweeps that follow can become far slower or run out of memory. Sweeps without noise
    do not reduce a bond dimension unless it is larger than their `maxdim`.

#### Named arguments and their default values:
 - `extension_krylovdim::Int = 3`: Number of Krylov vectors.
 - `extension_applyH_maxdim::Int = maxlinkdim(psi) + 2`: Maximum bond dimension of the Krylov
   vectors.
 - `extension_applyH_cutoff::Float64 = Float64_threshold()`: Cutoff for the Krylov vectors.
 - `extension_applyH_operator_cutoff::Float64 = Float64_threshold()`: Only for a
   `CouplingModel`: cutoff for the compression of the operator built from its terms (see
   [`applyH(H::CouplingModel, phi::AbstractLFTN; kwargs...)`](@ref)).
 - `extension_applyH_cache_operator::Bool = true`: Only for the environment of a
   `CouplingModel`: whether the environment keeps that operator for the next expansions.
 - `extension_applyH_oversample::Int = 10`: Not used; accepted for compatibility with MPS.
 - `extension_cutoff::Float64 = 1E-7`: The largest total weight of the Krylov vectors that may
   be left out at each link.
 - `extension_maxdim::Int = typemax(Int)`: The largest number of states added to each link,
   whatever their QN sector. With QNs, a group of (nearly) degenerate states is never split,
   so a few more states can be added.

#### Example:
    # psi: a network of small bond dimension; H: its Hamiltonian
    krylov_extend!(psi, H; extension_applyH_maxdim = 32, extension_maxdim = 16)
"""
function krylov_extend!(psi::AbstractLFTN, H; kwargs...)

    _check_options("krylov_extend!", exp_solver, kwargs, _lftn_options)

    extension_krylovdim::Int = get(kwargs, :extension_krylovdim, 3)
    extension_applyH_cutoff::Float64 = get(kwargs, :extension_applyH_cutoff,
                                           Float64_threshold())
    extension_applyH_maxdim::Int = get(kwargs, :extension_applyH_maxdim,
                                       maxlinkdim(psi) + 2)
    extension_applyH_operator_cutoff::Float64 = get(kwargs, :extension_applyH_operator_cutoff,
                                                    Float64_threshold())
    extension_applyH_cache_operator::Bool = get(kwargs, :extension_applyH_cache_operator, true)
    extension_cutoff::Float64 = get(kwargs, :extension_cutoff,
                                    1E-7)
    extension_maxdim::Int = get(kwargs, :extension_maxdim, typemax(Int))

    if extension_maxdim < 0
        error("`krylov_extend!()`: `extension_maxdim` cannot be negative !!")
    end

    op = _gse_operator(psi, H, extension_applyH_operator_cutoff,
                       extension_applyH_cache_operator)
    phis = AbstractLFTN[]

    for k in 1 : extension_krylovdim
        prev = k == 1 ? psi : phis[k - 1]
        phi = _gse_apply(op, prev;
                         maxdim = extension_applyH_maxdim,
                         cutoff = extension_applyH_cutoff,
                         operator_cutoff = extension_applyH_operator_cutoff)
        norm(phi) == 0.0 && break
        push!(phis, normalize!(phi))
    end
    length(phis) == 0 && return nothing
    _krylov_addbasis!(psi, phis, extension_cutoff, extension_maxdim)
    return nothing
end

#################################################################################

"""
    function krylov_extend!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}; kwargs...)

Performs Global Subspace Expansion of the network in `sysenv`, as
[`krylov_extend!(psi::AbstractLFTN, H; kwargs...)`](@ref), with the Hamiltonian of the
environment, which must define `applyH` (all the inbuilt ones do), and recomputes all the
environments. Always give `extension_maxdim`: see the warning there.

#### Named arguments and their default values:
The options of [`krylov_extend!(psi::AbstractLFTN, H; kwargs...)`](@ref), and
 - `outputlevel::Int = 1`: `0` prints nothing, `1` prints a summary.

#### Example:
    sysenv = StateEnvs(psi0, H)
    dmrg!(sysenv, DMRGParams(; maxdim = [16, 32], nsweeps = [4, 4], cutoff = 1e-12,
                             noise = [1e-3, 1e-5], disable_noise_after = [3, 3]))
    # at most 16 more states on each link
    krylov_extend!(sysenv; extension_applyH_maxdim = 32, extension_maxdim = 16)
    dmrg!(sysenv, DMRGParams(; maxdim = [64], nsweeps = [4], cutoff = 1e-12,
                             noise = [1e-5], disable_noise_after = [2]))
"""
function krylov_extend!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}; kwargs...)::Nothing

    _check_options("krylov_extend!", exp_solver, kwargs, _lftn_options)
    _has_applyH(sysenv.PH) ||
        error("`krylov_extend!()`: The environment does not define `applyH` !!")

    extension_krylovdim::Int = get(kwargs, :extension_krylovdim, 3)
    extension_applyH_cutoff::Float64 = get(kwargs, :extension_applyH_cutoff,
                                           Float64_threshold())
    extension_applyH_maxdim::Int = get(kwargs, :extension_applyH_maxdim,
                                       maxlinkdim(sysenv.psi) + 2)
    extension_cutoff::Float64 = get(kwargs, :extension_cutoff,
                                    1E-7)
    extension_maxdim::Int = get(kwargs, :extension_maxdim, typemax(Int))

    kr_time = @elapsed begin
        krylov_extend!(sysenv.psi, sysenv.PH;
                       filter(x -> first(x) != :outputlevel, collect(kwargs))...)
        # Every tensor has changed
        invalidate_env!(sysenv.PH)
        position!(sysenv.PH, sysenv.psi, orthocenter(sysenv.psi))
    end

    outputlevel::Int = get(kwargs, :outputlevel, 1)
    if (outputlevel > 0)
        println("-----------------------------------------------------------------------------------")
        println("Global Subspace Expansion: KrylovDim=$extension_krylovdim, ",
                "applyH Cutoff=$(round(extension_applyH_cutoff, sigdigits=2)), ",
                "applyH MaxDim=$extension_applyH_maxdim")

        println("Global Subspace Expansion: Cutoff=$(round(extension_cutoff, sigdigits=2)), ",
                "MaxAdded=$(extension_maxdim == typemax(Int) ? "none" : extension_maxdim), ",
                "MaxLinkDim=$(maxlinkdim(sysenv.psi)), Time=$(round(kr_time, digits=3))")
        println("-----------------------------------------------------------------------------------")
        flush(stdout)
    end

    return nothing
end

#################################################################################

# The operator that GSE applies, built once per call: an `AbstractLFTNO` when there is one
# (from a `CouplingModel`, kept by its environment if `cache`), the inner operator and the
# penalty states for `LFTNProjPenalty`, otherwise the environment itself, applied with
# `applyH`
_gse_operator(psi::AbstractLFTN, H::CouplingModel, operator_cutoff::Float64, cache::Bool) =
    _operator_of("krylov_extend!", psi, H, operator_cutoff)

_gse_operator(psi::AbstractLFTN, P::LFTNProjCouplingModel, operator_cutoff::Float64,
              cache::Bool) =
                  _operator_of("krylov_extend!", psi, P, operator_cutoff; cache_operator = cache)

_gse_operator(psi::AbstractLFTN, H::AbstractLFTNO, operator_cutoff::Float64, cache::Bool) = H

_gse_operator(psi::AbstractLFTN, P::ProjLFTNO, operator_cutoff::Float64, cache::Bool) =
    P.tensors.H

function _gse_operator(psi::AbstractLFTN, P::LFTNProjPenalty, operator_cutoff::Float64,
                       cache::Bool)
    _has_applyH(P) ||
        error("`krylov_extend!()`: The environment does not define `applyH` !!")
    return (inner = _gse_operator(psi, P.PH, operator_cutoff, cache), penalty = P)
end

function _gse_operator(psi::AbstractLFTN, P::AbstractLFTNProjEnv, operator_cutoff::Float64,
                       cache::Bool)
    _has_applyH(P) ||
        error("`krylov_extend!()`: The environment does not define `applyH` !!")
    return P
end

_gse_apply(H::AbstractLFTNO, phi::AbstractLFTN; kwargs...)::AbstractLFTN =
    apply(H, phi; maxdim = kwargs[:maxdim], cutoff = kwargs[:cutoff])

_gse_apply(P::AbstractLFTNProjEnv, phi::AbstractLFTN; kwargs...)::AbstractLFTN =
    _applyH(P, phi; kwargs...)

# Penalty: the inner operator, plus `weight * <M|phi> |M>` for each penalty state, as
# `applyH(P::LFTNProjPenalty, phi)`
function _gse_apply(op::NamedTuple{(:inner, :penalty)}, phi::AbstractLFTN;
                    kwargs...)::AbstractLFTN
    P = op.penalty
    states = AbstractLFTN[_gse_apply(op.inner, phi; kwargs...)]
    for proj in P.projs
        overlap = inner(proj.M, phi)
        abs(overlap) > Float64_threshold() && push!(states, (P.weight * overlap) * proj.M)
    end
    return length(states) == 1 ? states[1] :
        +(states...; maxdim = kwargs[:maxdim], cutoff = kwargs[:cutoff])
end

#################################################################################

# The end of the group of (nearly) degenerate weights that contains the `n`-th largest of
# `eigs` (sorted, largest first), with the criterion of the truncation of NDTensors (relative
# difference below 1e-3)
function _degenerate_group_end(eigs::Vector{Float64}, n::Int)::Int
    n = min(n, length(eigs))
    while n >= 1 && n < length(eigs) && abs(eigs[n] - eigs[n + 1]) < 1e-3 * eigs[n]
        n += 1
    end
    return n
end

#################################################################################

# The new states of a link: the leading left singular vectors of `A` on `rinds`, at most
# `extension_maxdim` of them, leaving out a total weight of at most `extension_cutoff`.
# Returns the tensor and its new index. With QNs, a cut through a group of (nearly)
# degenerate weights leaves out the whole group; if that would leave out every state (the
# largest weights are degenerate and more than `extension_maxdim`), the whole group is kept
# instead, a few states more than `extension_maxdim`.
function _gse_new_states(A::ITensor, rinds, extension_cutoff::Float64,
                         extension_maxdim::Int, ltags)::Tuple{ITensor, Index}
    U, S, _ = svd(A, rinds;
                  cutoff = extension_cutoff,
                  maxdim = extension_maxdim,
                  use_relative_cutoff = false,
                  lefttags = ltags)
    u = commonind(U, S)
    !isnothing(u) && dim(u) > 0 && return U, u

    # Every state was left out: the cut at `extension_maxdim` and the cutoff, by hand, then
    # moved to the end of the degenerate group
    _, _, _, spec = svd(A, rinds)
    eigs = sort(spec.eigs; rev = true)
    n = min(extension_maxdim, length(eigs))
    truncerr = sum(eigs[n + 1 : end]; init = 0.0)
    while n > 1 && truncerr + eigs[n] <= extension_cutoff
        truncerr += eigs[n]
        n -= 1
    end
    n = _degenerate_group_end(eigs, n)
    U, S, _ = svd(A, rinds; maxdim = n, lefttags = ltags)
    return U, commonind(U, S)
end

#################################################################################

# Basis extension of every link of `psi` by the Krylov vectors `phis`, from the leaves to the
# root (the first node of `default_sweeppath(psi)`), as `_krylov_addbasis!` of MPS.
#
# At a node (not the root), with its parent link, `B` is the basis that `psi` uses for the
# subtree of the node: the right singular vectors of `psi[node]` with respect to the parent
# link, on the sites of the node and its child links (already extended). Each Krylov vector,
# with its orthogonality center at the node, gives `phi[node]`, which holds its reduced
# density matrix rho on the same indices. The new states are the leading left singular
# vectors of A = [P phi_1[node], P phi_2[node], ...] / sqrt(tr rho), P = 1 - B B^dagger, since
# P rho P = A A^dagger. The link basis becomes B + Bphi; `psi` and the `phis` are projected
# onto it (exact for `psi`), and the parent receives the rest.
function _krylov_addbasis!(psi::AbstractLFTN, phis::Vector{<:AbstractLFTN},
                           extension_cutoff::Float64,
                           extension_maxdim::Int = typemax(Int))::AbstractLFTN

    root = first(default_sweeppath(psi))
    parent, order = _rooted_graph(psi.graph, root)
    qns = hasqns(psi)

    # The Krylov vectors with the dummy QN index of `psi`, on the same node
    phis = AbstractLFTN[copy(phi) for phi in phis]
    for phi in phis
        if siteinds(phi) != siteinds(psi) || phi.graph != psi.graph ||
            phi.nodesites != psi.nodesites
            error("`krylov_extend!()`: The Krylov vectors must have the structure of the network !!")
        end
        _match_qnind!(phi, psi)
    end

    for node in order[1 : end - 1]
        prt = parent[node]

        # The center of each Krylov vector moves to `node` through nodes not yet extended
        for phi in phis
            orthogonalize!(phi, node; cutoff = 0.0)
        end

        lind = commonind(psi[node], psi[prt])
        ltags = tags(lind)
        _, S, B = svd(psi[node], lind; righttags = ltags)
        rinds = uniqueinds(B, S)

        # The Krylov vectors outside the basis B, and their weight relative to tr rho
        cols = ITensor[]
        trrho = 0.0
        for phi in phis
            phin = phi[node]
            trrho += norm(phin)^2
            push!(cols, phin - B * (dag(B) * phin))
        end
        weight = sum(x -> norm(x)^2, cols) / trrho

        Bx = B
        if extension_maxdim > 0 && weight > extension_cutoff
            # A: the projected Krylov tensors side by side, on the indices `rinds` and the
            # parent links of the Krylov vectors (given the same arrow, for directsum)
            pairs = Pair{ITensor, Index}[]
            for col in cols
                cind = only(uniqueinds(col, rinds))
                if qns
                    C = combiner(cind; dir = ITensors.Out, tags = tags(cind))
                    col = col * C
                    cind = combinedind(C)
                end
                push!(pairs, col => cind)
            end
            A = length(pairs) == 1 ? first(pairs[1]) : first(directsum(pairs...))
            A /= sqrt(trrho)

            # The new states with the largest weights, over all QN sectors together
            Bphi, bϕ = _gse_new_states(A, rinds, extension_cutoff, extension_maxdim, ltags)

            # Direct sum of B and Bphi over their link indices, with the same arrow
            bψ = commonind(B, S)
            if qns && dir(bϕ) != dir(bψ)
                C = combiner(bϕ; dir = dir(bψ), tags = tags(bϕ))
                Bphi = Bphi * C
                bϕ = combinedind(C)
            end
            Bx, _ = directsum(B => bψ, Bphi => bϕ; tags = ltags)
        end

        # Projection onto the extended basis; the parent receives the rest
        psi.tensors[prt] = psi[prt] * (psi[node] * dag(Bx))
        psi.tensors[node] = Bx
        for phi in phis
            phi.tensors[prt] = phi[prt] * (phi[node] * dag(Bx))
            phi.tensors[node] = Bx
            phi.orthocenter = prt
        end
    end

    # Every tensor but the root's is now an isometry toward the root
    psi.orthocenter = root
    return psi
end

#################################################################################
