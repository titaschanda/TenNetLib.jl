#################################################################################
#
# MERGE NOTES (for the merging agent; delete this block when merging)
#
# Fills `swdata.maxtruncerr` in the LFTN sweeps, as the MPS sweeps do: the largest
# truncation error (discarded weight, relative, `spec.truncerr` of ITensors) of every SVD
# that moves the orthogonality center during a sweep. The truncation error travels up from
# `_move_center_to_next!`:
#
#   src/lftn/lftn.jl
#     - `_move_center_to_next!`: returns the truncation error (`0.0` with QR) instead of
#       `nothing`. Its other callers (src/lftn/apply.jl) ignore the result: no change there.
#     - `orthogonalize!`: its body moves to the new internal `_orthogonalize!`, which returns
#       the largest truncation error; `orthogonalize!` calls it and returns `psi` as before.
#   src/lftn/state_envs.jl
#     - `position!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, node; ...)`: returns the largest
#       truncation error (`Float64`) instead of `nothing` (docstring: new "Return values").
#   src/lftn/update_site.jl
#     - `update_position!`: its body moves to the new internal `_update_position!`, which
#       returns `(energy, truncerr)`; `update_position!` still returns only the energy (no
#       change of the public API, and its docstring stays as it is).
#   src/lftn/sweep.jl
#     - `fullsweep!`: uses `_update_position!` and the result of `position!`, pushes the
#       largest truncation error of the sweep to `swdata.maxtruncerr`, and prints it
#       (`MaxErr=`) as the MPS sweeps do. In its docstring, the line
#           - `swdata::SweepData`. Only `sweepcount`, `maxchi` and `energy` are filled.
#       becomes
#           - `swdata::SweepData`. Only `sweepcount`, `maxchi`, `energy` and `maxtruncerr`
#             are filled.
#
# Replace the four functions (without their docstrings, except `position!`) by the code
# below. The docstrings of `_move_center_to_next!`, `orthogonalize!` and `update_position!`
# and the docstring of `fullsweep!` (except the line above) do not change.
#
#################################################################################

# --- src/lftn/lftn.jl -----------------------------------------------------------
# (docstring unchanged; add at its end: "Returns the truncation error, `0.0` with QR.")

function _move_center_to_next!(psi::AbstractLFTN, node1::LFTNNode, node2::LFTNNode;
                               kwargs...)::Float64

    ignoreOC::Bool = get(kwargs, :ignore_orthocenter, false)

    if !hasnode(psi, node1) || !hasnode(psi, node2)
        error("`_move_center_to_next!()`: Input position is ill-defined !!")
    end
    if orthocenter(psi) != node1 && !ignoreOC
        error(string("`_move_center_to_next!()`: `orthocenter` does not match with the ",
                     "input `node1 = $node1` !!"))
    end
    if !isneighbor(psi, node1, node2)
        error("`_move_center_to_next!()`: Input nodes are not neighbors !!")
    end

    maxdim::Int = get(kwargs, :maxdim, typemax(Int))
    mindim::Int = get(kwargs, :mindim, 1)
    cutoff::Float64 = get(kwargs, :cutoff, Float64_threshold())
    svd_alg::String = get(kwargs, :svd_alg, "divide_and_conquer")

    A = psi[node1]
    B = psi[node2]
    comind = commonind(A, B)
    uinds = uniqueinds(A, B)
    tag = tags(comind)

    truncerr = 0.0
    if cutoff > 0.0 || dim(comind) > maxdim
        U, S, V, spec = svd(A, uinds;
                            maxdim = maxdim,
                            mindim = mindim,
                            cutoff = cutoff,
                            alg = svd_alg,
                            lefttags = tag)
        psi[node1] = U
        psi[node2] *= S*V
        truncerr = spec.truncerr
    else
        U, V = qr(A, uinds,
                  tags = tag)
        psi[node1] = U
        psi[node2] *= V
    end

    psi.orthocenter = node2
    return truncerr
end

#################################################################################

# (docstring of `ITensorMPS.orthogonalize!` unchanged)
function ITensorMPS.orthogonalize!(psi::AbstractLFTN, node::LFTNNode; kwargs...)
    _orthogonalize!(psi, node; kwargs...)
    return psi
end

# `orthogonalize!` that returns the largest truncation error of the links on the way
function _orthogonalize!(psi::AbstractLFTN, node::LFTNNode; kwargs...)::Float64
    if !hasnode(psi, node)
        error("`orthogonalize!()`: Node $node is not in the network !!")
    end

    full::Bool = get(kwargs, :full, false)
    normalize::Bool = get(kwargs, :normalize, false)

    truncerr = 0.0
    if full || !hasnode(psi, orthocenter(psi))
        bfs_path = nodes_from_bfs(psi.graph, node; reverse=true)
        for ii = 1 : length(bfs_path)-1
            nextnode = nextnode_in_path(psi.graph, bfs_path[ii], node)
            err = _move_center_to_next!(psi, bfs_path[ii], nextnode;
                                        ignore_orthocenter = true, kwargs...)
            truncerr = max(err, truncerr)
        end
        psi.orthocenter = node
    elseif node != orthocenter(psi)
        direc = shortest_path(psi.graph, orthocenter(psi), node)
        for ii = 1 : length(direc) - 1
            err = _move_center_to_next!(psi, direc[ii], direc[ii+1]; kwargs...)
            truncerr = max(err, truncerr)
        end
    end

    normalize && normalize!(psi)
    return truncerr
end

#################################################################################

# --- src/lftn/state_envs.jl -----------------------------------------------------

"""
    function position!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, node::LFTNNode;
                       maxdim::Int = typemax(Int),
                       mindim::Int = 1,
                       cutoff::Float64 = Float64_threshold(),
                       svd_alg::String = "divide_and_conquer",
                       normalize::Bool = true)

Moves the orthogonality center of the network to `node` and the environments with it. The
bonds on the way are truncated with `maxdim` and `cutoff`.

#### Named arguments and their default values:
 - `maxdim::Int = typemax(Int)`: Maximum bond dimension after SVD truncation.
 - `mindim::Int = 1`: Minimum bond dimension after SVD truncation.
 - `cutoff::Float64 = Float64_threshold()`: Cutoff for SVD truncation.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.
 - `normalize::Bool = true`: Whether to normalize afterwards.

#### Return values:
 - `::Float64`: The largest truncation error of the bonds on the way (`0.0` if none was
   truncated).
"""
function position!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, node::LFTNNode;
                   maxdim::Int = typemax(Int),
                   mindim::Int = 1,
                   cutoff::Float64 = Float64_threshold(),
                   svd_alg::String = "divide_and_conquer",
                   normalize::Bool = true)::Float64

    # Without an orthogonality center, every tensor changes
    !hasnode(sysenv.psi, orthocenter(sysenv.psi)) && invalidate_env!(sysenv.PH)

    truncerr = _orthogonalize!(sysenv.psi, node;
                               normalize=normalize,
                               maxdim=maxdim,
                               mindim=mindim,
                               cutoff=cutoff,
                               svd_alg=svd_alg)

    position!(sysenv.PH, sysenv.psi, node)
    return truncerr
end

#################################################################################

# --- src/lftn/update_site.jl ----------------------------------------------------
# (docstring of `update_position!` unchanged)

update_position!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, solver, node::LFTNNode;
                 kwargs...)::Union{Float64, ComplexF64} =
                     first(_update_position!(sysenv, solver, node; kwargs...))

# `update_position!` that also returns the largest truncation error of the links on the way
function _update_position!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, solver, node::LFTNNode;
                           normalize::Bool = true,
                           maxdim::Int = typemax(Int),
                           mindim::Int = 1,
                           cutoff::Float64 = Float64_threshold(),
                           svd_alg::String = "divide_and_conquer",
                           kwargs...)::Tuple{Union{Float64, ComplexF64}, Float64}

    _check_options("update_position!", solver, kwargs, _lftn_options)

    truncerr = position!(sysenv, node;
                         normalize=normalize,
                         maxdim=maxdim,
                         mindim=mindim,
                         cutoff=cutoff,
                         svd_alg=svd_alg)

    phi = sysenv.psi[node]

    energy, phi = solver(sysenv, phi, nothing; kwargs...)
    sysenv.psi[node] = phi
    return energy, truncerr
end

#################################################################################

# --- src/lftn/sweep.jl ----------------------------------------------------------
# (docstring of `fullsweep!` unchanged except the `swdata` line, see the notes above)

function fullsweep!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, solver, swdata::SweepData;
                    kwargs...)::Union{Float64, ComplexF64}

    _check_options("fullsweep!", solver, kwargs, _lftn_options)
    sweeppath::Vector{LFTNNode} = get(kwargs, :sweeppath, default_sweeppath(sysenv.psi))
    if !issetequal(sysenv.psi.graph.nodes, Set(sweeppath))
        error("`fullsweep!()`: `sweeppath` must contain every node of the network and no other node !!")
    end

    outputlevel::Int = get(kwargs, :outputlevel, 1)

    # SVD/Decomp Algs
    maxdim::Int = get(kwargs, :maxdim, typemax(Int))
    mindim::Int = get(kwargs, :mindim, 1)
    cutoff::Float64 = get(kwargs, :cutoff, Float64_threshold())
    svd_alg::String = get(kwargs, :svd_alg, "divide_and_conquer")

    normalize::Bool = get(kwargs, :normalize, true)
    noise::Float64 = get(kwargs, :noise, 0.0)
    expand_dim::Int = get(kwargs, :expand_dim,
                          abs(noise) < 100 * Float64_threshold() ?
                              0 : 20)
    max_expand_dim::Int = get(kwargs, :max_expand_dim, 2 * expand_dim)
    expand_numiter::Int = get(kwargs, :expand_numiter, 4)

    linkwise_maxdim::Union{Nothing, Dict{LFTNLink, Int}} =
        get(kwargs, :linkwise_maxdim, nothing)


    if expand_dim != 0 && expand_numiter < 2
        error(string("`fullsweep!()`: `expand_numiter=$expand_numiter` cannot be less than 2",
                     " for `expand_dim=$expand_dim` !!"))
    end

    if abs(noise) >= 100 * Float64_threshold() && expand_dim == 0
        error("`fullsweep!()`: `noise` needs `expand_dim > 0` !!")
    end

    energy = NaN
    maxtruncerr = 0.0
    swdata.sweepcount += 1
    sw_time = NaN

    if (outputlevel > 1)
        @printf("###################################################################################\n")
        flush(stdout)
    end


    if abs(noise) < 100 * Float64_threshold()
        sw_time = @elapsed begin
            for node in [sweeppath; reverse(sweeppath)]
                energy, err = _update_position!(sysenv, solver, node;
                                                kwargs...,
                                                normalize = normalize,
                                                maxdim = maxdim,
                                                mindim = mindim,
                                                cutoff = -1.0,
                                                svd_alg = svd_alg)
                maxtruncerr = max(err, maxtruncerr)

                if (outputlevel > 1)
                    println("At sweep $(swdata.sweepcount) updated node ($(node[1]),$(node[2])) => ",
                            "Energy $(energy), MaxLinkDim $(ITensors.maxdim(sysenv.psi[node]))")
                    flush(stdout)
                end
            end
        end
    else
        sw_time = @elapsed begin
            central_node = find_eccentric_central_node(sysenv.psi.graph)
            for ii in [1 : length(sweeppath); length(sweeppath):-1:1]

                node = sweeppath[ii]

                if node == central_node
                    energy, err = _update_position!(sysenv, solver, node;
                                                    kwargs...,
                                                    normalize = normalize,
                                                    maxdim = maxdim,
                                                    mindim = mindim,
                                                    cutoff = -1.0,
                                                    svd_alg = svd_alg)
                    maxtruncerr = max(err, maxtruncerr)
                    if (outputlevel > 1)
                        println("At sweep $(swdata.sweepcount) updated node ($(node[1]),$(node[2])) => ",
                                "Energy $(string(energy)), MaxLinkDim $(ITensors.maxdim(sysenv.psi[node]))")
                        flush(stdout)
                    end
                else
                    nextnode = nextnode_in_path(sysenv.psi.graph,
                                                node, central_node)

                    err = position!(sysenv, node;
                                    normalize = normalize,
                                    maxdim = maxdim,
                                    mindim = mindim,
                                    cutoff = -1.0,
                                    svd_alg = svd_alg)
                    maxtruncerr = max(err, maxtruncerr)

                    subspace_expand!(sysenv.psi, node, nextnode, max_expand_dim, noise)
                    sysenv.psi.orthocenter = nextnode

                    # The expansion changed the tensors of both nodes
                    link = LFTNLink(node, nextnode)
                    invalidate_env!(sysenv.PH, link)
                    linkmaxdim = !isnothing(linkwise_maxdim) &&
                        haskey(linkwise_maxdim, link) ? linkwise_maxdim[link] : maxdim


                    for dummy = 1 : expand_numiter
                        newmaxdim = dummy == expand_numiter ?
                            linkmaxdim : (dummy == 1 ?
                            linkmaxdim + max_expand_dim : linkmaxdim + expand_dim)
                        newnode = dummy % 2 == 1 ? node : nextnode

                        energy, err = _update_position!(sysenv, solver, newnode;
                                                        kwargs...,
                                                        normalize = normalize,
                                                        maxdim = newmaxdim,
                                                        mindim = mindim,
                                                        cutoff = cutoff,
                                                        svd_alg = svd_alg)
                        maxtruncerr = max(err, maxtruncerr)

                        if (outputlevel > 1)
                            println("At sweep $(swdata.sweepcount) updated node ($(newnode[1]), $(newnode[2])) => ",
                                    "Energy $(string(energy)), MaxLinkDim $(ITensors.maxdim(sysenv.psi[newnode]))")
                            flush(stdout)
                        end
                    end
                end
            end
        end
    end

    push!(swdata.maxchi, maxlinkdim(sysenv.psi))
    push!(swdata.energy, energy)
    push!(swdata.maxtruncerr, maxtruncerr)
    if (swdata.sweepcount > 1)
        enerr = swdata.energy[end] - swdata.energy[end-1]
    else
        enerr = NaN
    end

    if (outputlevel > 0)
        println("-----------------------------------------------------------------------------------")
        println("At sweep $(swdata.sweepcount) => ",
                "E=$(swdata.energy[end]), ",
                "MaxLinkDim=$(swdata.maxchi[end]), ",
                "Noise=$(round(noise, sigdigits=2))")
        println("At sweep $(swdata.sweepcount) => ",
                "ΔE=$(enerr), ",
                "MaxErr=$(round(maxtruncerr, sigdigits=2)), ",
                "Time=$(round(sw_time, digits=3))")
        println("-----------------------------------------------------------------------------------")
        flush(stdout)
    end

    if (outputlevel > 1)
        println("###################################################################################")
        flush(stdout)
    end

    return enerr
end

#################################################################################
