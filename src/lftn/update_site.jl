
#################################################################################

"""
    function update_position!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, solver,
                              node::LFTNNode;
                              time_step::Union{Float64, ComplexF64, Nothing} = nothing,
                              normalize::Bool = true,
                              maxdim::Int = typemax(Int),
                              mindim::Int = 1,
                              cutoff::Float64 = Float64_threshold(),
                              svd_alg::String = "divide_and_conquer",
                              kwargs...)

Moves the orthogonality center to `node` and updates the tensor at `node` by `solver`.

#### Arguments:
 - `sysenv::StateEnvs`: Holds the network and its environments. Modified.
 - `solver`: Solver for update: `eig_solver`, `exp_solver` (with `time_step`), or a
   user-defined solver with the same signature (see `eig_solver`).
 - `node::LFTNNode`: The node to be updated.

#### Named arguments and their default values:
 - `time_step::Union{Float64, ComplexF64, Nothing} = nothing`: Time step for TDVP, passed to
   the solver: `exp_solver` applies ``e^{\\tau H_{\\mathrm{eff}}}`` with ``\\tau`` =
   `time_step`.
 - `normalize::Bool = true`: Whether to normalize after update.
 - `maxdim::Int = typemax(Int)`: Maximum bond dimension after SVD truncation.
 - `mindim::Int = 1`: Minimum bond dimension after SVD truncation.
 - `cutoff::Float64 = Float64_threshold()`: Cutoff for SVD truncation.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.

#### Named arguments of the solver and their default values:
See the documentation of KrylovKit.jl.
 - `ishermitian::Bool = true`.
 - `solver_tol::Float64 = 1000 * Float64_threshold()` (`1e-12` by default) if `eig_solver`,
   `1E-12` if `exp_solver`.
 - `solver_krylovdim::Int = 5` if `eig_solver`, `30` if `exp_solver`.
 - `solver_maxiter::Int = 2` if `eig_solver`, `100` if `exp_solver`.
 - `solver_outputlevel::Int = 0`: See `verbosity` in KrylovKit.jl.
 - `solver_eager::Bool = false` if `eig_solver`, `true` if `exp_solver`.
 - `solver_check_convergence::Bool = false` if `eig_solver`, `true` if `exp_solver`: Raise an
   error if the solver has not converged.
 - `solver_which_eigenvalue::Symbol = :SR`: Only for `eig_solver`. Which eigenvalue to target
   (see `which` in `eigsolve` of KrylovKit.jl); `:LR` targets the largest.

#### Return values:
 - `::Union{Float64, ComplexF64}`: Energy (`NaN` with `exp_solver`). It is complex if
   `ishermitian == false`.
 - `::Float64`: The largest truncation error of the bonds on the way to `node` (`0.0` if
   none was truncated).

#### Example:
    # one update of the node (1, 2); fullsweep! updates every node in turn
    sysenv = StateEnvs(psi0, H)
    energy, truncerr = update_position!(sysenv, eig_solver, (1, 2); maxdim = 64)
"""
function update_position!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, solver, node::LFTNNode;
                          time_step::Union{Float64, ComplexF64, Nothing} = nothing,
                          normalize::Bool = true,
                          maxdim::Int = typemax(Int),
                          mindim::Int = 1,
                          cutoff::Float64 = Float64_threshold(),
                          svd_alg::String = "divide_and_conquer",
                          kwargs...)::Tuple{Union{Float64, ComplexF64}, Float64}

    _check_options("update_position!", solver, (; kwargs..., time_step = time_step),
                   _lftn_options)

    truncerr = _move_center!(sysenv, node;
                             normalize=normalize,
                             maxdim=maxdim,
                             mindim=mindim,
                             cutoff=cutoff,
                             svd_alg=svd_alg)

    phi = sysenv.psi[node]

    # The solver gets every option, also those used here
    energy, phi = solver(sysenv, phi, time_step; kwargs..., time_step, normalize, maxdim,
                         mindim, cutoff, svd_alg)
    !isnothing(time_step) && normalize && (phi = phi / norm(phi))
    sysenv.psi[node] = phi
    return energy, truncerr
end

#################################################################################

"""
    function subspace_expand!(psi::AbstractLFTN, node::LFTNNode, nextnode::LFTNNode,
                              max_expand_dim::Int, noise::Float64)

Enlarges the bond dimension between `node` and `nextnode` by at most `max_expand_dim` using
the subspace expansion. The tensors of both nodes are padded with random tensors whose norm,
relative to the tensor, is `noise`.

The tensors at `node` and `nextnode` are changed, so the network no longer has an
orthogonality center: `orthocenter(psi)` is set to `LFTNNode()`, and the environments of the
link between the two nodes must be invalidated with `invalidate_env!`.

`fullsweep!` does this by itself while the noise is on.

#### Example:
    # sysenv: a StateEnvs; node and nextnode: neighboring nodes
    move_center!(sysenv, node)
    subspace_expand!(sysenv.psi, node, nextnode, 16, 1e-4)
    invalidate_env!(sysenv.PH, LFTNLink(node, nextnode))
    # declare nextnode the center: moving the center to node then orthogonalizes the
    # padded tensor of nextnode
    sysenv.psi.orthocenter = nextnode
    # alternate updates, starting at node, as in fullsweep!
    update_position!(sysenv, eig_solver, node; maxdim = 64 + 16, cutoff = 1e-12)
    update_position!(sysenv, eig_solver, nextnode; maxdim = 64, cutoff = 1e-12)
"""
function subspace_expand!(psi::AbstractLFTN, node::LFTNNode, nextnode::LFTNNode,
                          max_expand_dim::Int, noise::Float64)::Nothing

    A = psi.tensors[node]
    B = psi.tensors[nextnode]

    ind_to_update = commonind(B, A)
    indsA = uniqueinds(A, B)
    indsB = uniqueinds(B, A)

    # `cind` has the sectors of `indsB` (fused) that `indsA` can also reach. The padding
    # index on B must carry the opposite flux, with the arrow of the bond.
    cind = indexintersection(indsB, dag.(indsA);
                             maxdim = max_expand_dim)
    ind_padB = _setdir_keep_flux(dag(cind), dir(ind_to_update))
    ind_padA = dag(ind_padB)

    ## padding B
    padding_tensor_B = random_itensor(ind_padB, indsB)
    padding_tensor_B *= noise * norm(B) / norm(padding_tensor_B)
    enlargedB, sumindB = directsum(B => ind_to_update,
                                   padding_tensor_B => ind_padB;
                                   tags = tags(ind_to_update))
    psi.tensors[nextnode] = enlargedB
    ##

    ## padding A
    padding_tensor_A = random_itensor(ind_padA, indsA)
    padding_tensor_A *= noise * norm(A) / norm(padding_tensor_A)
    enlargedA, sumindA = directsum(A => dag(ind_to_update),
                                   padding_tensor_A => ind_padA)
    replaceind!(enlargedA, sumindA, dag(sumindB))
    psi.tensors[node] = enlargedA
    ##

    psi.orthocenter = LFTNNode()
    return nothing
end

#################################################################################
