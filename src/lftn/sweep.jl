#################################################################################

"""
    function default_sweeppath(psi::AbstractLFTN)
    function default_sweeppath(psi::BTTN)

Returns the default sweep path of the network. The path starts at the central node of the
graph, or at the top node `(numlayers, 1)` of a `BTTN`. It visits the nodes depth-first:
each subtree is finished before the next one, so the orthogonality center moves over few
links between updates.

#### Return values:
 - `::Vector{LFTNNode}`: The nodes in the order of the first half sweep.
"""
function default_sweeppath(psi::AbstractLFTN)::Vector{LFTNNode}
    sweeppath = Vector{LFTNNode}()
    _subtree_dfs!(sweeppath, psi.graph, Set(psi.graph.nodes),
                  find_eccentric_central_node(psi.graph), LFTNNode())
    return sweeppath
end

#################################################################################

"""
    function fullsweep!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, solver,
                        swdata::SweepData;
                        kwargs...)

Performs a full sweep of the loop-free network in `sysenv` with `solver`, records it in
`swdata`, and returns the change of the energy. The nodes of `sweeppath` are updated in
order, then in reverse order. `dmrg!` uses this sweep with `eig_solver`, and `tdvpsweep!`
uses it with `exp_solver` and `time_step` for single-site TDVP.

#### Arguments:
 - `sysenv::StateEnvs`: Holds the network and its environments. Modified.
 - `solver`: Solver for the updates: `eig_solver`, `exp_solver` (with `time_step`), or a
   user-defined solver with the same signature (see `eig_solver`).
 - `swdata::SweepData`: The data of the sweeps. Updated: only `sweepcount`, `maxchi`,
   `energy` and `maxtruncerr` are filled.

#### Named arguments and their default values:
 - `sweeppath::Vector{LFTNNode} = default_sweeppath(psi)`: The nodes in the order of the
   first half sweep. The second half sweep follows the reverse order. It must contain every
   node of the network once and no other node.
 - `time_step::Union{Float64, ComplexF64, Nothing} = nothing`: Time step for single-site
   TDVP, with `solver = exp_solver`. Each half sweep applies ``e^{\\tau H}`` with ``\\tau`` =
   `time_step`, so a full sweep applies ``e^{2\\tau H}``. With a time step, the bond
   dimensions do not change: the options of the truncation and of the subspace expansion
   are not used, and noise raises an error.
 - `reverse_step::Bool = true`: Only with `time_step`: whether to evolve the bonds backward,
   as TDVP needs. Every node of `sweeppath` after the first must then be a neighbor of an
   earlier node.
 - `normalize::Bool = true`: Whether to normalize after each update.
 - `maxdim::Int = typemax(Int)`: Maximum bond dimension after SVD truncation.
 - `mindim::Int = 1`: Minimum bond dimension after SVD truncation.
 - `cutoff::Float64 = Float64_threshold()`: Cutoff for SVD truncation. Used only with
   noise. Without noise, only `maxdim` truncates the bonds.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.
 - `outputlevel::Int = 1`: `0` prints nothing, `1` prints after every sweep, and `2` after
   every update.

#### Named arguments for the subspace expansion and their default values:
 - `noise::Float64 = 0.0`: Strength of the subspace expansion: the two tensors of a link are
   padded with random tensors whose norm, relative to theirs, is `noise`. Without noise,
   nothing is expanded. A noise below `100 * Float64_threshold()` counts as no noise.
 - `expand_dim::Int = 0` without noise, `20` otherwise: Extra states that an expanded link
   may keep in the middle updates. Of the `expand_numiter` alternate updates of the link, the
   first keeps up to `maxdim + max_expand_dim` states, the next ones up to
   `maxdim + expand_dim`, and the last one truncates back to `maxdim`.
 - `max_expand_dim::Int = 2 * expand_dim`: Largest number of states added to a link by the
   subspace expansion.
 - `expand_numiter::Int = 4`: Number of alternate updates of the two nodes of an expanded
   link. Must be at least 2.
 - `linkwise_maxdim::Union{Nothing, Dict{LFTNLink, Int}} = nothing`: Maximum bond dimension
   of particular links, below `maxdim`. Used only with noise. A link is truncated to
   `maxdim` whenever the orthogonality center moves over it, so a value above `maxdim` has
   no lasting effect.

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
   `dE, _ = fullsweep!(...)`. `energy_change` is the change of the energy since the previous
   sweep, complex if `ishermitian == false`. It is `NaN` for the first sweep recorded in
   `swdata`. `entropy_change` is always `nothing`: unlike an MPS, a network has no middle
   bond.

#### Example:
    # ten sweeps of DMRG, the first six with noise, as dmrg! does with DMRGParams
    sysenv = StateEnvs(psi0, H)
    swdata = SweepData()

    for sweep = 1 : 10
        noise = sweep <= 6 ? 1e-4 : 0.0
        dE, _ = fullsweep!(sysenv, eig_solver, swdata;
                           maxdim = 64,
                           cutoff = 1e-12,
                           noise = noise)
    end
"""
function fullsweep!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, solver, swdata::SweepData;
                    kwargs...)::NamedTuple{(:energy_change, :entropy_change)}

    _check_options("fullsweep!", solver, kwargs, _lftn_options)
    _reject_options("fullsweep!", kwargs, _gse_options,
                    "is an option of `krylov_extend!`, which `fullsweep!` does not call")
    sweeppath::Vector{LFTNNode} = get(() -> default_sweeppath(sysenv.psi), kwargs, :sweeppath)
    if !issetequal(sysenv.psi.graph.nodes, Set(sweeppath)) || !allunique(sweeppath)
        error("`fullsweep!()`: `sweeppath` must contain every node of the network once and " *
              "no other node !!")
    end

    # Single-site TDVP
    if !isnothing(get(kwargs, :time_step, nothing))
        enerr = _tdvp_fullsweep!(sysenv, solver, swdata; kwargs...)
        return (energy_change = enerr, entropy_change = nothing)
    end

    outputlevel::Int = get(kwargs, :outputlevel, 1)

    # SVD/Decomp Algs
    maxdim::Int = get(kwargs, :maxdim, typemax(Int))
    mindim::Int = get(kwargs, :mindim, 1)
    cutoff::Float64 = get(kwargs, :cutoff, Float64_threshold())
    svd_alg::String = get(kwargs, :svd_alg, "divide_and_conquer")

    normalize::Bool = get(kwargs, :normalize, true)
    noise::Float64 = get(kwargs, :noise, 0.0)
    expand_dim::Int = get(kwargs, :expand_dim, _noiseless(noise) ? 0 : 20)
    max_expand_dim::Int = get(kwargs, :max_expand_dim, 2 * expand_dim)
    expand_numiter::Int = get(kwargs, :expand_numiter, 4)

    linkwise_maxdim::Union{Nothing, Dict{LFTNLink, Int}} =
        get(kwargs, :linkwise_maxdim, nothing)


    if expand_dim != 0 && expand_numiter < 2
        error(string("`fullsweep!()`: `expand_numiter=$expand_numiter` cannot be less than 2",
                     " for `expand_dim=$expand_dim` !!"))
    end

    if !_noiseless(noise) && expand_dim == 0
        error("`fullsweep!()`: `noise` needs `expand_dim > 0` !!")
    end

    energy = NaN
    maxtruncerr = 0.0
    # Counted in `swdata` only once the sweep has completed
    sweep = swdata.sweepcount + 1
    sw_time = NaN

    if outputlevel > 1
        println(_heavy_rule)
        flush(stdout)
    end


    if _noiseless(noise)
        sw_time = @elapsed begin
            for node in [sweeppath; reverse(sweeppath)]
                energy, err = update_position!(sysenv, solver, node;
                                               kwargs...,
                                               normalize = normalize,
                                               maxdim = maxdim,
                                               mindim = mindim,
                                               cutoff = -1.0,
                                               svd_alg = svd_alg)
                maxtruncerr = max(err, maxtruncerr)

                if outputlevel > 1
                    println("At sweep $sweep updated node $node => ",
                            "E=$energy, MaxLinkDim=$(ITensors.maxdim(sysenv.psi[node]))")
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
                    energy, err = update_position!(sysenv, solver, node;
                                                   kwargs...,
                                                   normalize = normalize,
                                                   maxdim = maxdim,
                                                   mindim = mindim,
                                                   cutoff = -1.0,
                                                   svd_alg = svd_alg)
                    maxtruncerr = max(err, maxtruncerr)
                    if outputlevel > 1
                        println("At sweep $sweep updated node $node => ",
                                "E=$energy, MaxLinkDim=$(ITensors.maxdim(sysenv.psi[node]))")
                        flush(stdout)
                    end
                else
                    nextnode = nextnode_in_path(sysenv.psi.graph,
                                                node, central_node)

                    err = _move_center!(sysenv, node;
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
                        # The default linkmaxdim is typemax(Int)
                        extra = dummy == expand_numiter ? 0 :
                            (dummy == 1 ? max_expand_dim : expand_dim)
                        newmaxdim = linkmaxdim + min(extra, typemax(Int) - linkmaxdim)
                        newnode = dummy % 2 == 1 ? node : nextnode

                        energy, err = update_position!(sysenv, solver, newnode;
                                                       kwargs...,
                                                       normalize = normalize,
                                                       maxdim = newmaxdim,
                                                       mindim = mindim,
                                                       cutoff = cutoff,
                                                       svd_alg = svd_alg)
                        maxtruncerr = max(err, maxtruncerr)

                        if outputlevel > 1
                            println("At sweep $sweep updated node $newnode => ",
                                    "E=$energy, ",
                                    "MaxLinkDim=$(ITensors.maxdim(sysenv.psi[newnode]))")
                            flush(stdout)
                        end
                    end
                end
            end
        end
    end

    swdata.sweepcount = sweep
    push!(swdata.maxchi, maxlinkdim(sysenv.psi))
    push!(swdata.energy, energy)
    push!(swdata.maxtruncerr, maxtruncerr)
    if swdata.sweepcount > 1
        enerr = swdata.energy[end] - swdata.energy[end-1]
    else
        enerr = NaN
    end

    if outputlevel > 0
        println(_rule)
        println("At sweep $(swdata.sweepcount) => ",
                "E=$(swdata.energy[end]), ",
                "MaxLinkDim=$(swdata.maxchi[end]), ",
                "Noise=$(_sci(noise))")
        println("At sweep $(swdata.sweepcount) => ",
                "ΔE=$(enerr), ",
                "MaxErr=$(_sci(maxtruncerr)), ",
                "Time=$(round(sw_time, digits = 3))")
        println(_rule)
        flush(stdout)
    end

    if outputlevel > 1
        println(_heavy_rule)
        flush(stdout)
    end

    # A network has no middle bond: no entropy is recorded
    return (energy_change = enerr, entropy_change = nothing)
end

#################################################################################
