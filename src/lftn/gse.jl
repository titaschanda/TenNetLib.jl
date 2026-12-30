#################################################################################

"""
    function krylov_extend!(psi::AbstractLFTN, H; kwargs...)

Enlarges the links of the loop-free network `psi` in place by Global Subspace Expansion
(GSE), without changing the state. The basis of every link gets the states that carry the
largest weight of the Krylov vectors ``H|\\psi\\rangle, H^2|\\psi\\rangle, \\ldots`` outside
the present basis. The orthogonality center ends at the first node of
`default_sweeppath(psi)`. If ``H|\\psi\\rangle = 0``, there is no Krylov vector, and `psi`
does not change at all.

Use it before TDVP, whose sweeps cannot grow the links, or to leave a local minimum of DMRG.
The main options are `extension_applyH_maxdim`, the bond dimension of the Krylov vectors, and
`extension_maxdim`, the largest number of states added to each link.

With QNs, measure a copy of `psi` right after the expansion. Moving the orthogonality center
of `psi`, as `measure` does, drops the added states in the symmetry sectors that have no
weight yet.

!!! warning "Bond dimension"
    Without `extension_maxdim`, a link can grow by up to about
    `extension_krylovdim * extension_applyH_maxdim` states. The cost of an update grows as
    ``m^{k+1}`` at a node with ``k`` links of dimension ``m`` (``m^4`` in a binary tree), so
    the sweeps that follow can become far slower or run out of memory. Sweeps without noise
    do not reduce a bond dimension unless it is larger than their `maxdim`.

#### Arguments:
 - `psi::AbstractLFTN`: The network. Modified.
 - `H`: The Hamiltonian: a `CouplingModel`, an `LFTNO` or a `BTTNO`, or any environment that
   defines `applyH`.

#### Named arguments and their default values:
 - `extension_krylovdim::Int = 3`: Number of Krylov vectors used for GSE.
 - `extension_applyH_cutoff::Float64 = Float64_threshold()`: Cutoff of `applyH` for the
   Krylov vectors.
 - `extension_applyH_maxdim::Int = maxlinkdim(psi) + 2`: Maximum bond dimension of the
   Krylov vectors.
 - `extension_applyH_operator_cutoff::Float64 = Float64_threshold()`: Only for a
   `CouplingModel`: cutoff for the compression of the operator built from its terms (see
   [`applyH(H::CouplingModel, phi)`](@ref applyH(::CouplingModel, ::AbstractLFTN))).
 - `extension_applyH_cache_operator::Bool = true`: Only for the environment of a
   `CouplingModel`: whether the environment keeps that operator for the next expansions.
 - `extension_applyH_oversample::Int = 10`,
   `extension_applyH_sketch_cutoff::Float64 = Float64_threshold()`: Not used, but accepted
   for compatibility with MPS.
 - `extension_cutoff::Float64 = 1e-7`: The largest total weight of the Krylov vectors that
   may be left out at each link. It is at least the rounding level, `Float64_threshold()`
   times the number of candidate states.
 - `extension_maxdim::Int = typemax(Int)`: Largest number of states added to each link. The
   states with the largest weights are kept, whatever their symmetry sector. With QNs, a
   group of (nearly) degenerate states is never split: if the cut falls inside it, the whole
   group is left out. If that would leave out every state, the whole group is added instead,
   a few states more than `extension_maxdim`.

#### Example:
    # psi: a network of small bond dimension; H: its Hamiltonian
    krylov_extend!(psi, H; extension_applyH_maxdim = 32, extension_maxdim = 16)
"""
function krylov_extend!(psi::AbstractLFTN, H; kwargs...)

    _check_options("krylov_extend!", exp_solver, kwargs, _lftn_options; pairing = false)

    extension_krylovdim::Int = get(kwargs, :extension_krylovdim, 3)
    extension_applyH_cutoff::Float64 = get(kwargs, :extension_applyH_cutoff,
                                           Float64_threshold())
    extension_applyH_maxdim::Int = get(kwargs, :extension_applyH_maxdim,
                                       maxlinkdim(psi) + 2)
    extension_applyH_operator_cutoff::Float64 = get(kwargs, :extension_applyH_operator_cutoff,
                                                    Float64_threshold())
    extension_applyH_cache_operator::Bool = get(kwargs, :extension_applyH_cache_operator, true)
    extension_cutoff::Float64 = get(kwargs, :extension_cutoff,
                                    1e-7)
    extension_maxdim::Int = get(kwargs, :extension_maxdim, typemax(Int))

    if extension_maxdim < 0
        error("`krylov_extend!()`: `extension_maxdim` cannot be negative !!")
    end

    op = _gse_operator(psi, H, extension_applyH_operator_cutoff,
                       extension_applyH_cache_operator)
    phis = AbstractLFTN[]

    for ii = 1 : extension_krylovdim
        prev = ii == 1 ? psi : phis[ii - 1]
        phi = _gse_apply(op, prev;
                         maxdim = extension_applyH_maxdim,
                         cutoff = extension_applyH_cutoff,
                         operator_cutoff = extension_applyH_operator_cutoff)
        norm(phi) == 0.0 && break
        push!(phis, (1 / norm(phi)) * phi)
    end
    length(phis) == 0 && return nothing
    _krylov_addbasis!(psi, phis, extension_cutoff, extension_maxdim)
    return nothing
end

#################################################################################

"""
    function krylov_extend!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}; kwargs...)

Enlarges the links of the network of `sysenv` by Global Subspace Expansion (GSE) with the
Hamiltonian of its environment, without changing the state, as
[`krylov_extend!(psi, H)`](@ref krylov_extend!(psi::AbstractLFTN, H; kwargs...)) does. The
environment must define `applyH`, as all the built-in ones do. All the environments are
recomputed afterwards.

Always give `extension_maxdim`. Without it, a link can grow by up to about
`extension_krylovdim * extension_applyH_maxdim` states, and the sweeps that follow can
become far slower or run out of memory.

#### Named arguments and their default values:
 - `extension_krylovdim::Int = 3`: Number of Krylov vectors used for GSE.
 - `extension_applyH_cutoff::Float64 = Float64_threshold()`: Cutoff of `applyH` for the
   Krylov vectors.
 - `extension_applyH_maxdim::Int = maxlinkdim(psi) + 2`: Maximum bond dimension of the
   Krylov vectors.
 - `extension_applyH_operator_cutoff::Float64 = Float64_threshold()`: Only for a
   `CouplingModel`: cutoff for the compression of the operator built from its terms (see
   [`applyH(H::CouplingModel, phi)`](@ref applyH(::CouplingModel, ::AbstractLFTN))).
 - `extension_applyH_cache_operator::Bool = true`: Only for a `CouplingModel`: whether the
   environment keeps that operator for the next expansions.
 - `extension_applyH_oversample::Int = 10`,
   `extension_applyH_sketch_cutoff::Float64 = Float64_threshold()`: Not used, but accepted
   for compatibility with MPS.
 - `extension_cutoff::Float64 = 1e-7`: The largest total weight of the Krylov vectors that
   may be left out at each link. It is at least the rounding level, `Float64_threshold()`
   times the number of candidate states.
 - `extension_maxdim::Int = typemax(Int)`: Largest number of states added to each link by
   GSE; see [`krylov_extend!(psi, H)`](@ref krylov_extend!(psi::AbstractLFTN, H; kwargs...)).
 - `outputlevel::Int = 1`: `0` prints nothing, `1` prints the options, the largest bond
   dimension after the expansion and its time.

#### Example:
    sysenv = StateEnvs(psi0, H)

    # DMRG at a small bond dimension
    params_small = DMRGParams(; maxdim = [32, 64],
                              nsweeps = [4, 4],
                              cutoff = 1e-12,
                              noise = [1e-3, 1e-5],
                              disable_noise_after = [3, 3])

    dmrg!(sysenv, params_small)

    # about 32 more states on each link
    krylov_extend!(sysenv; extension_applyH_maxdim = 64, extension_maxdim = 32)

    # DMRG at the final bond dimension
    params_final = DMRGParams(; maxdim = [128],
                              nsweeps = [4],
                              cutoff = 1e-12,
                              noise = [1e-5],
                              disable_noise_after = [2])

    dmrg!(sysenv, params_final)
"""
function krylov_extend!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}; kwargs...)::Nothing

    _check_options("krylov_extend!", exp_solver, kwargs, _lftn_options; pairing = false)
    _has_applyH(sysenv.PH, sysenv.psi) ||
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
        krylov_extend!(sysenv.psi, sysenv.PH;
                       filter(x -> first(x) != :outputlevel, collect(kwargs))...)
        # Every tensor has changed
        invalidate_env!(sysenv.PH)
        position!(sysenv.PH, sysenv.psi, orthocenter(sysenv.psi))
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

# The operator that GSE applies, built once per call. It is an `AbstractLFTNO` when there is
# one. One built from a `CouplingModel` is kept by its environment if `cache`. For an
# `LFTNProjPenalty`, it is the inner operator with the penalty states. Otherwise, it is the
# environment itself, applied with `applyH`.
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
    _has_applyH(P, psi) ||
        error("`krylov_extend!()`: The environment does not define `applyH` !!")
    return (inner = _gse_operator(psi, P.PH, operator_cutoff, cache), penalty = P)
end

function _gse_operator(psi::AbstractLFTN, P::AbstractLFTNProjEnv, operator_cutoff::Float64,
                       cache::Bool)
    _has_applyH(P, psi) ||
        error("`krylov_extend!()`: The environment does not define `applyH` !!")
    return P
end

_gse_apply(H::AbstractLFTNO, phi::AbstractLFTN; kwargs...)::AbstractLFTN =
    apply(H, phi; maxdim = kwargs[:maxdim], cutoff = kwargs[:cutoff])

_gse_apply(P::AbstractLFTNProjEnv, phi::AbstractLFTN; kwargs...)::AbstractLFTN =
    _applyH(P, phi; kwargs...)

# Penalty: the inner operator, plus `weight * <M|phi> |M>` for each penalty state
_gse_apply(op::NamedTuple{(:inner, :penalty)}, phi::AbstractLFTN; kwargs...)::AbstractLFTN =
    _add_penalty(op.penalty, phi, _gse_apply(op.inner, phi; kwargs...),
                 kwargs[:maxdim], kwargs[:cutoff])

#################################################################################

# The new states of a link: the leading left singular vectors of `A` on `rinds`, at most
# `extension_maxdim` of them, leaving out a total weight of at most `extension_cutoff`.
# Returns the tensor and its new index. With QNs, a cut through a group of (nearly)
# degenerate weights leaves out the whole group. If that would leave out every state, i.e.,
# if the largest weights are degenerate and more than `extension_maxdim`, the whole group is
# kept instead, a few states more than `extension_maxdim`.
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
# P rho P = A A^dagger. The link basis becomes B + Bphi. `psi` and the `phis` are projected
# onto it, and the parent receives the rest. The projection of `psi` is exact.
function _krylov_addbasis!(psi::AbstractLFTN, phis::Vector{<:AbstractLFTN},
                           extension_cutoff::Float64,
                           extension_maxdim::Int = typemax(Int))::AbstractLFTN

    root = first(default_sweeppath(psi))
    parent, order = _rooted_graph(psi.graph, root)
    qns = hasqns(psi)

    # The Krylov vectors with the QN index of `psi`, on the same node
    phis = AbstractLFTN[copy(phi) for phi in phis]
    for phi in phis
        if siteinds(phi) != siteinds(psi) || phi.graph != psi.graph ||
            phi.nodesites != psi.nodesites
            error("`krylov_extend!()`: The Krylov vectors must have the structure of the " *
                  "network !!")
        end
        _check_same_qns("krylov_extend!", psi, phi)
        _match_qnind!(phi, psi, "krylov_extend!")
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
        # Weights below the rounding errors of the projection are left out
        cutoff = _gse_cutoff(extension_cutoff, prod(dim, rinds))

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
        if extension_maxdim > 0 && weight > cutoff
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

            # The new states with the largest weights, over all symmetry sectors together
            Bphi, bϕ = _gse_new_states(A, rinds, cutoff, extension_maxdim, ltags)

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
