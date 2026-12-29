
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

Updates the tensor at `node` of the network in `sysenv` with `solver`, as one step of a
sweep. Returns the energy and the truncation error. The orthogonality center is moved to
`node` first, and the bonds on the way are truncated with `maxdim` and `cutoff`.

#### Arguments:
 - `sysenv::StateEnvs`: Holds the network and its environments. Modified.
 - `solver`: Solver for the update: `eig_solver`, `exp_solver` (with `time_step`), or a
   user-defined solver with the same signature (see `eig_solver`).
 - `node::LFTNNode`: The node to be updated.

#### Named arguments and their default values:
 - `time_step::Union{Float64, ComplexF64, Nothing} = nothing`: Time step for TDVP, passed to
   the solver: `exp_solver` applies ``e^{\\tau H_{\\mathrm{eff}}}`` with ``\\tau`` =
   `time_step`.
 - `normalize::Bool = true`: Whether to normalize after the update.
 - `maxdim::Int = typemax(Int)`: Maximum bond dimension after SVD truncation.
 - `mindim::Int = 1`: Minimum bond dimension after SVD truncation.
 - `cutoff::Float64 = Float64_threshold()`: Cutoff for SVD truncation.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.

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
 - `::Union{Float64, ComplexF64}`: The energy (`NaN` with `exp_solver`). It is complex if
   `ishermitian == false`.
 - `::Float64`: The largest truncation error of the bonds on the way to `node` (`0.0` if
   none was truncated).

#### Example:
    sysenv = StateEnvs(psi0, H)

    # one update of the node (1, 2); fullsweep! updates every node in turn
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
                             normalize = normalize,
                             maxdim = maxdim,
                             mindim = mindim,
                             cutoff = cutoff,
                             svd_alg = svd_alg)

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

Enlarges the bond dimension between the neighboring nodes `node` and `nextnode` by at most
`max_expand_dim`, using the subspace expansion. The tensors of both nodes are padded with
random tensors whose norm, relative to the tensor, is `noise`.

Both tensors change, so the network no longer has an orthogonality center: `orthocenter(psi)`
is set to `LFTNNode()`. In a `StateEnvs`, the environments of the link must then be discarded
with `invalidate_env!`.

`fullsweep!` does all this by itself while the noise is on.

#### Example:
    # sysenv: a StateEnvs; node and nextnode: neighboring nodes
    move_center!(sysenv, node)
    subspace_expand!(sysenv.psi, node, nextnode, 16, 1e-4)

    link = LFTNLink(node, nextnode)
    invalidate_env!(sysenv.PH, link)

    # mark nextnode as the center: the update at node then orthogonalizes the padded
    # tensor of nextnode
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
