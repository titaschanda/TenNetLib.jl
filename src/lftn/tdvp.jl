#################################################################################
#
# One-site TDVP for loop-free networks (Bauernfeind and Aichhorn, SciPost Phys. 8, 024
# (2020)), second order: the first half of a sweep follows `sweeppath`, the second half its
# reverse, each with half the time step. Every node is evolved forward (exp(tau H_eff)); when
# the orthogonality center crosses a link from a node already evolved in this half sweep to
# one not yet evolved, the bond matrix on the link is evolved backward (exp(-tau K)). With the
# default depth-first path, every link is evolved backward exactly once per half sweep.
#
# The backward step needs the bond Hamiltonian K. The inbuilt environments compute K C from
# the environment of the node side (with the new isometry Q, computed once per step) and the
# stored environment of the other side. Any other environment uses
# K C = Q^dagger H_eff (Q C), with its one-site `product`, so user-defined environments need
# nothing new.
#
#################################################################################

# --- the bond Hamiltonian -------------------------------------------------------
#
# At the backward step, the orthogonality center is at `node` (and the environment too), and
# `psi[node] = Q * C` by a QR decomposition, with the isometry `Q` toward `nextnode` (already
# stored in `psi[node]`) and the bond matrix `C` on the indices `r` (between Q and C) and the
# link to `nextnode`. `_bond_product(P, psi, node, nextnode, Q, r)` returns two functions:
# C -> K C, and `store`, called once the environment has moved to `nextnode`. For the inbuilt
# environments, the environment of the node side (computed with Q for K) is exactly the
# environment of the link that `nextnode` needs next: `store` puts it there, instead of
# letting it be computed again. This takes no more memory: the link holds one tensor either
# way.

# Any environment: K C = Q^dagger H_eff (Q C); nothing to store
_bond_product(P::AbstractLFTNProjEnv, psi::AbstractLFTN, node::LFTNNode,
              nextnode::LFTNNode, Q::ITensor, r::Index) =
                  (C -> dag(Q) * product(P, psi, Q * C), () -> nothing)

_bond_product(P::ProjLFTNO, psi::AbstractLFTN, node::LFTNNode, nextnode::LFTNNode,
              Q::ITensor, r::Index) = _bond_product(P.tensors, psi, node, nextnode, Q, r)

_bond_product(P::LFTNProjCouplingModel, psi::AbstractLFTN, node::LFTNNode,
              nextnode::LFTNNode, Q::ITensor, r::Index) =
                  _bond_product(P.tensors, psi, node, nextnode, Q, r)

function _bond_product(P::LFTNProjPenalty, psi::AbstractLFTN, node::LFTNNode,
                       nextnode::LFTNNode, Q::ITensor, r::Index)
    fH, storeH = _bond_product(P.PH, psi, node, nextnode, Q, r)
    fprojs = [_bond_product(proj, psi, node, nextnode, Q, r) for proj in P.projs]
    KC = function (C::ITensor)
        res = fH(C)
        for (f, _) in fprojs
            res += P.weight * f(C)
        end
        return res
    end
    store = function ()
        storeH()
        for (_, st) in fprojs
            st()
        end
        return nothing
    end
    return KC, store
end

#################################################################################

# LFTNO: the environment of the node side, contracted with Q, times C, times the stored
# environment of the side of `nextnode`
function _bond_product(env::_LinkOp, psi::AbstractLFTN, node::LFTNNode,
                       nextnode::LFTNNode, Q::ITensor, r::Index)
    _ensure_center!(env, psi)
    tens = ITensor[Q, env.H[node], dag(prime(Q, filter(!hastags("QN"), inds(Q))...))]
    for x in psi.graph[node]
        x != nextnode && push!(tens, env.tensors[LFTNLink(x, node)])
    end
    Enode = ITensors.contract(tens; sequence = _contraction_sequence(tens))
    Enext = env.tensors[LFTNLink(nextnode, node)]
    return (C::ITensor -> noprime((Enode * C) * Enext),
            () -> (env.tensors[LFTNLink(node, nextnode)] = Enode; nothing))
end

#################################################################################

# Terms of a `CouplingModel` on the side of `node`, contracted with Q and conj(Q), toward the
# index `r`, as `_compute_link!` does toward a neighboring node
function _bond_terms(env::_LinkTensors, psi::AbstractLFTN, node::LFTNNode,
                     nextnode::LFTNNode, Q::ITensor, r::Index)::IDTensors

    _, prev_links = _get_links(psi, node, nextnode)
    idtens = _collect_link_tensors(env, prev_links)

    terms = IDTensors()
    local_tensor = ITensor()
    idkeys = collect(keys(idtens))

    using_threaded_loop() && (mutex = Threads.SpinLock())
    @threaded_loop for id in idkeys
        inds_to_prime = typeof(r)[commonind(Q, x) for x in idtens[id]]
        push!(inds_to_prime, r)
        Qdag = dag(prime(Q, inds_to_prime))

        Qdag = ITensors.contract(Qdag,
                                 idtens[id]...;
                                 sequence = ITensors.default_sequence())
        Qdag *= Q

        if using_threaded_loop()
            lock(mutex) do
                if order(Qdag) > 2
                    terms[id] = Qdag
                else
                    local_tensor += Qdag
                end
            end
        else
            if order(Qdag) > 2
                terms[id] = Qdag
            else
                local_tensor += Qdag
            end
        end
    end

    if order(local_tensor) != 0
        terms[gen_rand_id()] = local_tensor
    end
    return terms
end

# CouplingModel: the terms of both sides with the same id act together on C; a term on one
# side only acts as the identity on the other
function _bond_product(env::_LinkTensors, psi::AbstractLFTN, node::LFTNNode,
                       nextnode::LFTNNode, Q::ITensor, r::Index)
    _ensure_center!(env, psi)
    Enode = _bond_terms(env, psi, node, nextnode, Q, r)
    Enext = env.tensors[LFTNLink(nextnode, node)]

    idtens = Dict{IDType, Vector{ITensor}}()
    for E in (Enode, Enext), (id, T) in E
        push!(get!(idtens, id, ITensor[]), T)
    end
    termlist = collect(values(idtens))

    KC = function (C::ITensor)
        sum_tensor = ITensor()
        for tens in termlist
            sum_tensor += noprime(ITensors.contract(C, tens...;
                                                    sequence = ITensors.default_sequence()))
        end
        return sum_tensor
    end
    return KC, () -> (env.tensors[LFTNLink(node, nextnode)] = Enode; nothing)
end

#################################################################################

# Projector onto a penalty state M: |c><c| with c the overlap of M with the bond, from both
# sides
function _bond_product(env::_LinkProj, psi::AbstractLFTN, node::LFTNNode,
                       nextnode::LFTNNode, Q::ITensor, r::Index)
    _ensure_center!(env, psi)
    _, prev_links = _get_links(psi, node, nextnode)
    tens = ITensor[env.tensors[x] for x in prev_links if haskey(env.tensors, x)]

    linktensor = dag(prime(env.M[node]; tags = "Link"))
    if length(tens) > 0
        linktensor = ITensors.contract(linktensor,
                                       tens...;
                                       sequence = ITensors.default_sequence())
    end
    Enode = linktensor * Q
    bondvec = Enode * env.tensors[LFTNLink(nextnode, node)]
    return (C::ITensor -> noprime((bondvec * C) * dag(bondvec)),
            () -> (env.tensors[LFTNLink(node, nextnode)] = Enode; nothing))
end

#################################################################################

# --- the steps of TDVP ------------------------------------------------------------

# Moves the orthogonality center (and the environment) from `node` to its neighbor
# `nextnode`, evolving the bond matrix between them backward: C -> exp(-time_step K) C.
function _backward_link!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, solver,
                         node::LFTNNode, nextnode::LFTNNode,
                         time_step::Union{Float64, ComplexF64};
                         normalize::Bool = true,
                         kwargs...)::Nothing
    psi = sysenv.psi
    A = psi[node]
    lind = commonind(A, psi[nextnode])
    Q, C = qr(A, uniqueinds(A, psi[nextnode]); tags = tags(lind))
    r = commonind(Q, C)
    psi.tensors[node] = Q

    K, store = _bond_product(sysenv.PH, psi, node, nextnode, Q, r)
    _, C = solver(K, C, -time_step; kwargs...)
    normalize && normalize!(C)

    psi.tensors[nextnode] = psi[nextnode] * C
    psi.orthocenter = nextnode
    position!(sysenv.PH, psi, nextnode)
    # The environment of the link toward `node`, already computed with Q
    store()
    return nothing
end

#################################################################################

# Energy `<phi|H|phi> / <phi|phi>` of the tensor `phi` at the orthogonality center
function _energy(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, phi::ITensor,
                 ishermitian::Bool)::Union{Float64, ComplexF64}
    en = scalar(dag(phi) * product(sysenv, phi)) / real(scalar(dag(phi) * phi))
    return ishermitian ? real(en) : ComplexF64(en)
end

#################################################################################

# In TDVP every node after the first must be a neighbor of an earlier one: then the
# orthogonality center crosses each link once from an evolved node to one not yet evolved,
# and each bond is evolved backward exactly once per half sweep
function _check_tdvp_path(psi::AbstractLFTN, sweeppath::Vector{LFTNNode})::Nothing
    for ii = 2 : length(sweeppath)
        if !any(x -> x in psi.graph[sweeppath[ii]], sweeppath[1 : ii-1])
            error(string("`fullsweep!()`: With `time_step`, every node of `sweeppath` after ",
                         "the first must be a neighbor of an earlier node (node ",
                         "$(sweeppath[ii]) is not) !!"))
        end
    end
    return nothing
end

#################################################################################

# A full TDVP sweep (`fullsweep!` with `time_step`): `sweeppath`, then its reverse. Each node
# is evolved forward by `time_step`; with `reverse_step = true`, each link the center crosses
# from an evolved node to a node not yet evolved (in this half sweep) is evolved backward.
function _tdvp_fullsweep!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, solver, swdata::SweepData;
                          kwargs...)::Union{Float64, ComplexF64}

    time_step::Union{Float64, ComplexF64} = kwargs[:time_step]
    sweeppath::Vector{LFTNNode} = get(kwargs, :sweeppath, default_sweeppath(sysenv.psi))
    reverse_step::Bool = get(kwargs, :reverse_step, true)
    normalize::Bool = get(kwargs, :normalize, true)
    noise::Float64 = get(kwargs, :noise, 0.0)
    outputlevel::Int = get(kwargs, :outputlevel, 1)
    ishermitian::Bool = get(kwargs, :ishermitian, true)

    if abs(noise) >= 100 * Float64_threshold()
        error("`fullsweep!()`: `noise` cannot be used with `time_step` !!")
    end
    reverse_step && _check_tdvp_path(sysenv.psi, sweeppath)

    psi = sysenv.psi
    graph = psi.graph
    swdata.sweepcount += 1

    if (outputlevel > 1)
        @printf("###################################################################################\n")
        flush(stdout)
    end

    sw_time = @elapsed begin
        !hasnode(psi, orthocenter(psi)) && move_center!(sysenv, sweeppath[1]; recalcEnv = true)

        for path in (sweeppath, reverse(sweeppath))
            evolved = Set{LFTNNode}()
            for node in path

                # Move the center to `node`, link by link
                route = shortest_path(graph, orthocenter(psi), node)
                for ii = 1 : length(route) - 1
                    x, y = route[ii], route[ii+1]
                    if reverse_step && x in evolved && !(y in evolved)
                        _backward_link!(sysenv, solver, x, y, time_step;
                                        kwargs..., normalize = normalize)
                    else
                        move_center!(sysenv, y)
                    end
                end

                # Forward evolution of `node`; the center is already there, so nothing is
                # truncated
                update_position!(sysenv, solver, node;
                                 kwargs...,
                                 time_step = time_step,
                                 normalize = normalize,
                                 maxdim = typemax(Int),
                                 cutoff = -1.0)
                push!(evolved, node)

                if (outputlevel > 1)
                    println("At sweep $(swdata.sweepcount) evolved node ($(node[1]),$(node[2])) => ",
                            "MaxLinkDim $(ITensors.maxdim(psi[node]))")
                    flush(stdout)
                end
            end
        end
    end

    center = orthocenter(psi)
    energy = _energy(sysenv, psi[center], ishermitian)

    push!(swdata.maxchi, maxlinkdim(psi))
    push!(swdata.energy, energy)
    push!(swdata.maxtruncerr, 0.0)
    if (swdata.sweepcount > 1)
        enerr = swdata.energy[end] - swdata.energy[end-1]
    else
        enerr = NaN
    end

    if (outputlevel > 0)
        println("-----------------------------------------------------------------------------------")
        println("At sweep $(swdata.sweepcount) => ",
                "E=$(swdata.energy[end]), ",
                "MaxLinkDim=$(swdata.maxchi[end])")
        println("At sweep $(swdata.sweepcount) => ",
                "ΔE=$(enerr), ",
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

"""
    function TDVPEngine(psi::AbstractLFTN, H)
    function TDVPEngine(psi::AbstractLFTN, H, Ms::Vector{<:AbstractLFTN}; weight::Float64)
    function TDVPEngine(sysenv::StateEnvs{<:AbstractLFTNProjEnv})

Constructors of the `TDVPEngine` of a loop-free network (`LFTN` or `BTTN`). `H` can be a
`CouplingModel`, an `LFTNO` or `BTTNO`, or any environment of type `AbstractLFTNProjEnv`.
`Ms` are penalty states with the weight `weight`, as in `StateEnvs`.

Only single-site TDVP is available for loop-free networks: the bond dimensions do not change
during the time evolution. Start from a state with large enough bond dimensions, or enlarge
them with [`krylov_extend!(engine)`](@ref krylov_extend!(engine::TDVPEngine; kwargs...)) from
time to time.

#### Example:
    engine = TDVPEngine(psi0, H)
    for step = 1 : 100
        tdvpsweep!(engine, -im * dt)
        psi = getpsi(engine)
        # measure psi here
    end
"""
TDVPEngine(psi::AbstractLFTN, H) = TDVPEngine(StateEnvs(psi, H), SweepData(), 0.0)

TDVPEngine(psi::AbstractLFTN, H, Ms::Vector{<:AbstractLFTN}; weight::Float64) =
    TDVPEngine(StateEnvs(psi, H, Ms; weight = weight), SweepData(), 0.0)

TDVPEngine(sysenv::StateEnvs{<:AbstractLFTNProjEnv}) = TDVPEngine(sysenv, SweepData(), 0.0)

#################################################################################

"""
    function tdvpsweep!(engine::TDVPEngine{<:AbstractLFTNProjEnv},
                        time_step::Union{Float64, ComplexF64};
                        nsite::Union{Int, String} = 1,
                        solver = exp_solver,
                        kwargs...)

Performs one TDVP sweep of a loop-free network, which applies ``e^{\\tau H}`` to the state,
where ``\\tau`` is `time_step`. For real-time dynamics with step `dt`, `time_step` is
therefore `-im * dt`.

The sweep is the single-site TDVP of Bauernfeind and Aichhorn (SciPost Phys. 8, 024 (2020)),
second order: the nodes are evolved along `sweeppath` and then along its reverse, each half
with ``\\tau/2``. Each node is evolved forward; when the orthogonality center leaves an
evolved node toward one not yet evolved in this half sweep, the bond matrix of the link is
evolved backward. The bond dimensions do not change.

#### Arguments:
 - `engine::TDVPEngine` of a loop-free network.
 - `time_step::Union{Float64, ComplexF64}`.

#### Named arguments and their default values:
 - `nsite::Union{Int, String} = 1`: Only `1` is available for loop-free networks; any other
   value raises an error.
 - `solver = exp_solver`: Only `exp_solver` is supported.
 - `sweeppath::Vector{LFTNNode} = default_sweeppath(psi)`: The nodes in the order of the
   first half sweep. Must contain every node, and every node after the first must be a
   neighbor of an earlier one (as in a depth-first or breadth-first order).
 - `normalize::Bool = true`: Whether to normalize after each update.
 - `outputlevel::Int = 1`: `0` prints nothing, `1` prints after every sweep, and `2` after
   every update.

#### Named arguments of the solver and their default values:
See the documentation of KrylovKit.jl.
 - `ishermitian::Bool = true`.
 - `solver_tol::Float64 = 1E-12`.
 - `solver_krylovdim::Int = 30`.
 - `solver_maxiter::Int = 100`.
 - `solver_outputlevel::Int = 0`: See `verbosity` in KrylovKit.jl.
 - `solver_eager::Bool = true`.
 - `solver_check_convergence::Bool = true`: Raise an error if the solver has not
   converged.

#### Example:
    engine = TDVPEngine(psi0, H)
    tdvpsweep!(engine, -im * dt)    # real time
    tdvpsweep!(engine, -dt)         # imaginary time
    # enlarge the bond dimensions by at most 8 states on each link, then go on
    krylov_extend!(engine; extension_applyH_maxdim = 64, extension_maxdim = 8)
    tdvpsweep!(engine, -im * dt)
"""
function tdvpsweep!(engine::TDVPEngine{<:AbstractLFTNProjEnv},
                    time_step::Union{Float64, ComplexF64};
                    nsite::Union{Int, String} = 1,
                    solver = exp_solver,
                    kwargs...)

    if solver != exp_solver
        error("`tdvpsweep!()`: `solver` must be `exp_solver` !!")
    end
    if nsite != 1
        error("`tdvpsweep!()`: Only `nsite = 1` is available for loop-free networks (`nsite = $nsite` was given) !!")
    end

    _check_options("tdvpsweep!", solver, kwargs, _lftn_options)

    fullsweep!(engine.sysenv, solver, engine.swdata;
               kwargs...,
               time_step = 0.5 * time_step,
               reverse_step = true)

    engine.abstime += abs(time_step)
    return nothing
end

#################################################################################

"""
    function updateH!(engine::TDVPEngine{<:AbstractLFTNProjEnv}, H)
    function updateH!(engine::TDVPEngine{<:AbstractLFTNProjEnv}, H,
                      Ms::Vector{<:AbstractLFTN}; weight::Float64)

Updates the Hamiltonian `H` (and the penalty states `Ms`) of the `TDVPEngine` of a loop-free
network. All the environments are recalculated. See
[`updateH!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, H)`](@ref).

#### Example:
    # H(t): a function that returns the CouplingModel at time t
    engine = TDVPEngine(psi0, H(0.0))
    for step = 1 : 100
        updateH!(engine, H((step - 0.5) * dt))
        tdvpsweep!(engine, -im * dt)
    end
"""
updateH!(engine::TDVPEngine{<:AbstractLFTNProjEnv}, H) = updateH!(engine.sysenv, H)

updateH!(engine::TDVPEngine{<:AbstractLFTNProjEnv}, H, Ms::Vector{<:AbstractLFTN};
         weight::Float64) = updateH!(engine.sysenv, H, Ms; weight)

#################################################################################

# Loop-free networks have no mid-chain bond: their sweeps do not fill `swdata.entropy`
getentropy(engine::TDVPEngine{<:AbstractLFTNProjEnv}) =
    error(string("`getentropy()`: Not available for loop-free networks; use ",
                 "`entropy(getpsi(engine), link)` !!"))

#################################################################################
