#################################################################################
#
# Single-site TDVP for loop-free networks (Bauernfeind and Aichhorn, SciPost Phys. 8, 024
# (2020)), second order: the first half sweep follows `sweeppath`, the second half sweep its
# reverse, each with half the time step. Every node is evolved forward (exp(tau H_eff)). When
# the orthogonality center crosses a link from a node already evolved in this half sweep to
# one not yet evolved, the bond matrix on the link is evolved backward (exp(-tau K)). With the
# default depth-first path, every link is evolved backward exactly once per half sweep.
#
# The backward step needs the bond Hamiltonian K. The built-in environments compute K C from
# the environment of the node side (with the new isometry Q, computed once per step) and the
# stored environment of the other side. Any other environment uses
# K C = Q^dagger H_eff (Q C), with its single-site `product`, so user-defined environments
# need nothing new.
#
#################################################################################

# --- the bond Hamiltonian -------------------------------------------------------
#
# At the backward step, the orthogonality center and the environment are at `node`. The
# tensor of `node` has been split as `Q * C` by a QR decomposition, with the isometry `Q`
# toward `nextnode` and the bond matrix `C` on the indices `r` (between Q and C) and the link
# to `nextnode`. `Q` already replaces the tensor in `psi[node]`.
#
# `_bond_product(P, psi, node, nextnode, Q, r)` returns two functions: C -> K C, and `store`,
# called once the environment has moved to `nextnode`. For the built-in environments, the
# environment of the node side (computed with Q for K) is exactly the environment of the link
# that `nextnode` needs next: `store` puts it there, instead of letting it be computed again.
# This takes no more memory: the link holds one tensor either way.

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
    Enode = _link_tensor(env, psi, node, nextnode, Q)
    Enext = env.tensors[LFTNLink(nextnode, node)]
    return (C::ITensor -> noprime((Enode * C) * Enext),
            () -> (env.tensors[LFTNLink(node, nextnode)] = Enode; nothing))
end

#################################################################################

# CouplingModel: the terms of both sides with the same id act together on C; a term on one
# side only acts as the identity on the other
function _bond_product(env::_LinkTensors, psi::AbstractLFTN, node::LFTNNode,
                       nextnode::LFTNNode, Q::ITensor, r::Index)
    _ensure_center!(env, psi)
    Enode = _link_tensor(env, psi, node, nextnode, Q, r)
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
    Enode = _link_tensor(env, psi, node, nextnode, Q)
    bondvec = Enode * env.tensors[LFTNLink(nextnode, node)]
    return (C::ITensor -> noprime((bondvec * C) * dag(bondvec)),
            () -> (env.tensors[LFTNLink(node, nextnode)] = Enode; nothing))
end

#################################################################################

# The environments of the links of `node`, computed before the tensor of `node` is replaced
# by Q. The environment of the link from `nextnode` toward `node` cannot be computed from Q,
# which no longer shares a link with `nextnode` (for a `CouplingModel`, the link is found
# with `commonind`). In the sweeps, these environments are already there after the update at
# `node`. Computing them here keeps the backward step correct in any order of the steps.
# Other environments compute nothing from Q there.
_prepare_bond!(P::AbstractLFTNProjEnv, psi::AbstractLFTN)::Nothing = nothing

_prepare_bond!(P::Union{ProjLFTNO, LFTNProjCouplingModel}, psi::AbstractLFTN)::Nothing =
    _ensure_center!(P.tensors, psi)

function _prepare_bond!(P::LFTNProjPenalty, psi::AbstractLFTN)::Nothing
    _prepare_bond!(P.PH, psi)
    foreach(proj -> _ensure_center!(proj, psi), P.projs)
    return nothing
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
    _prepare_bond!(sysenv.PH, psi)
    psi.tensors[node] = Q

    K, store = _bond_product(sysenv.PH, psi, node, nextnode, Q, r)
    _, C = solver(K, C, -time_step; kwargs..., normalize)
    normalize && (C = C / norm(C))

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
# is evolved forward by `time_step`. With `reverse_step = true`, each link that the center
# crosses from an evolved node to a node not yet evolved in this half sweep is evolved
# backward.
function _tdvp_fullsweep!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, solver, swdata::SweepData;
                          kwargs...)::Union{Float64, ComplexF64}

    time_step::Union{Float64, ComplexF64} = kwargs[:time_step]
    sweeppath::Vector{LFTNNode} = get(() -> default_sweeppath(sysenv.psi), kwargs, :sweeppath)
    reverse_step::Bool = get(kwargs, :reverse_step, true)
    normalize::Bool = get(kwargs, :normalize, true)
    noise::Float64 = get(kwargs, :noise, 0.0)
    outputlevel::Int = get(kwargs, :outputlevel, 1)
    ishermitian::Bool = get(kwargs, :ishermitian, true)

    if !_noiseless(noise)
        error("`fullsweep!()`: `noise` cannot be used with `time_step` !!")
    end
    reverse_step && _check_tdvp_path(sysenv.psi, sweeppath)

    psi = sysenv.psi
    graph = psi.graph
    # Counted in `swdata` only once the sweep has completed
    sweep = swdata.sweepcount + 1

    if outputlevel > 1
        println(_heavy_rule)
        flush(stdout)
    end

    sw_time = @elapsed begin
        !hasnode(psi, orthocenter(psi)) &&
            move_center!(sysenv, sweeppath[1]; recalc_env = true)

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

                if outputlevel > 1
                    println("At sweep $sweep evolved node $node => ",
                            "MaxLinkDim=$(ITensors.maxdim(psi[node]))")
                    flush(stdout)
                end
            end
        end
    end

    center = orthocenter(psi)
    energy = _energy(sysenv, psi[center], ishermitian)

    swdata.sweepcount = sweep
    push!(swdata.maxchi, maxlinkdim(psi))
    push!(swdata.energy, energy)
    push!(swdata.maxtruncerr, 0.0)
    if swdata.sweepcount > 1
        enerr = swdata.energy[end] - swdata.energy[end-1]
    else
        enerr = NaN
    end

    if outputlevel > 0
        println(_rule)
        println("At sweep $(swdata.sweepcount) => ",
                "E=$(swdata.energy[end]), ",
                "MaxLinkDim=$(swdata.maxchi[end])")
        println("At sweep $(swdata.sweepcount) => ",
                "ΔE=$(enerr), ",
                "Time=$(round(sw_time, digits = 3))")
        println(_rule)
        flush(stdout)
    end

    if outputlevel > 1
        println(_heavy_rule)
        flush(stdout)
    end

    return enerr
end

#################################################################################

"""
    function TDVPEngine(psi::AbstractLFTN, H)
    function TDVPEngine(psi::AbstractLFTN, H, Ms::Vector{<:AbstractLFTN}; weight::Real)
    function TDVPEngine(sysenv::StateEnvs{<:AbstractLFTNProjEnv})

Returns a `TDVPEngine` that evolves a copy of the loop-free network `psi` (an `LFTN` or a
`BTTN`) in time with the Hamiltonian `H`, or that evolves the network of an existing
`StateEnvs`. Each call of `tdvpsweep!` makes one time step, and
[`getpsi`](@ref getpsi(::TDVPEngine)) returns the state. With the penalty states `Ms`,
`weight` times the projector onto each of them is added to `H`.

Only single-site TDVP is available for loop-free networks: the bond dimensions do not change
during the time evolution. Start from a state with large enough bond dimensions, or enlarge
them with [`krylov_extend!(engine)`](@ref krylov_extend!(engine::TDVPEngine; kwargs...)) from
time to time.

#### Arguments:
 - `psi::AbstractLFTN`: The initial state (not changed).
 - `H`: The Hamiltonian: a `CouplingModel`, an `LFTNO` or a `BTTNO`, or any environment of
   type `AbstractLFTNProjEnv`.
 - `Ms::Vector{<:AbstractLFTN}`: The penalty states. With QNs, they must be in the symmetry
   sector of `psi`.
 - `sysenv::StateEnvs`: A network with its environments, e.g., after `dmrg!`. The
   environments already computed are reused. The engine works on `sysenv` itself, not on a
   copy, so `sysenv` changes with the time evolution. `TDVPEngine(copy(sysenv))` keeps it
   unchanged.

#### Named arguments and their default values:
 - `weight::Real` (required with `Ms`, `> 0`): Weight of the penalty projectors.

#### Example:
    engine = TDVPEngine(psi0, H)

    sz = Float64[]
    for step = 1 : 100
        tdvpsweep!(engine, -im * dt)

        psi = getpsi(engine)
        sz_mid = measure(Float64, psi, "Sz", N ÷ 2)
        push!(sz, sz_mid)
    end
"""
TDVPEngine(psi::AbstractLFTN, H) = TDVPEngine(StateEnvs(psi, H), SweepData(), 0.0)

function TDVPEngine(psi::AbstractLFTN, H, Ms::Vector{<:AbstractLFTN}; weight::Real)
    _check_weight("TDVPEngine", weight)
    return TDVPEngine(StateEnvs(psi, H, Ms; weight = weight), SweepData(), 0.0)
end

TDVPEngine(sysenv::StateEnvs{<:AbstractLFTNProjEnv}) = TDVPEngine(sysenv, SweepData(), 0.0)

#################################################################################

"""
    function tdvpsweep!(engine::TDVPEngine{<:AbstractLFTNProjEnv},
                        time_step::Union{Float64, ComplexF64};
                        nsite::Union{Int, String} = 1,
                        kwargs...)

Evolves the loop-free network of `engine` by one time step, in place: one single-site TDVP
sweep applies ``e^{\\tau H}`` to the state, where ``\\tau`` is `time_step`. For real time
with step `dt`, `time_step` is `-im * dt`. For imaginary time with step `dbeta`, it is
`-dbeta`. Each half sweep uses half of the step, and
[`abstime(engine)`](@ref abstime(engine::TDVPEngine)) grows by `abs(time_step)`.

The integrator is second order: the nodes are evolved along `sweeppath` and then along its
reverse. Each node is evolved forward. When the orthogonality center leaves an evolved node
toward one not yet evolved in this half sweep, the bond matrix of the link is evolved
backward.

The bond dimensions do not change, so the truncation options `maxdim`, `mindim`, `cutoff`
and `svd_alg` are not used. To grow the bonds, call
[`krylov_extend!`](@ref krylov_extend!(engine::TDVPEngine; kwargs...)).

#### Arguments:
 - `engine::TDVPEngine`: The engine of a loop-free network. Modified.
 - `time_step::Union{Float64, ComplexF64}`: The step ``\\tau`` of ``e^{\\tau H}``.

#### Named arguments and their default values:
 - `nsite::Union{Int, String} = 1`: Only `1` is available for loop-free networks. Any other
   value raises an error.
 - `sweeppath::Vector{LFTNNode} = default_sweeppath(psi)`: The nodes in the order of the
   first half sweep. It must contain every node once. Every node after the first must be a
   neighbor of an earlier one, as in a depth-first or breadth-first order.
 - `normalize::Bool = true`: Whether to normalize after each update.
 - `outputlevel::Int = 1`: `0` prints nothing, `1` prints after every sweep, and `2` after
   every update.

#### Named arguments of the solver and their default values:
See [`exp_solver`](@ref).
 - `ishermitian::Bool = true`.
 - `solver_tol::Float64 = 1e-12`.
 - `solver_krylovdim::Int = 30`.
 - `solver_maxiter::Int = 100`.
 - `solver_outputlevel::Int = 0`: See `verbosity` in KrylovKit.jl.
 - `solver_eager::Bool = true`.
 - `solver_check_convergence::Bool = true`: Whether to raise an error if the solver has
   not converged.

#### Example:
    engine = TDVPEngine(psi0, H)

    # real time
    tdvpsweep!(engine, -im * dt)

    # imaginary time
    tdvpsweep!(engine, -dbeta)

    # enlarge the bond dimensions by about 8 states on each link, then go on
    krylov_extend!(engine; extension_applyH_maxdim = 64, extension_maxdim = 8)
    tdvpsweep!(engine, -im * dt)
"""
function tdvpsweep!(engine::TDVPEngine{<:AbstractLFTNProjEnv},
                    time_step::Union{Float64, ComplexF64};
                    nsite::Union{Int, String} = 1,
                    kwargs...)
    if nsite != 1
        error(string("`tdvpsweep!()`: Only `nsite = 1` is available for loop-free networks ",
                     "(`nsite = $nsite` was given) !!"))
    end

    _check_options("tdvpsweep!", exp_solver, kwargs, _lftn_options; pairing = false)
    _check_tdvp_options(kwargs)

    fullsweep!(engine.sysenv, exp_solver, engine.swdata;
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
                      Ms::Vector{<:AbstractLFTN}; weight::Real)

Replaces the Hamiltonian of the engine of a loop-free network by `H`, and its penalty states
by `Ms` if given, e.g., for a Hamiltonian that depends on time. The state is kept, and all
the environments are recalculated. `H` can be a `CouplingModel`, an `LFTNO` or a `BTTNO`, or
any environment of type `AbstractLFTNProjEnv`.

`H` must be of the same kind as the Hamiltonian that the engine was created with. `Ms` must
be given if and only if the engine has penalty states. The network must have an
orthogonality center, as after any sweep.

#### Named arguments and their default values:
 - `weight::Real` (required with `Ms`, `> 0`): Weight of the penalty projectors.

#### Example:
    # hamiltonian(t): a function that returns the CouplingModel of H(t)
    H0 = hamiltonian(0.0)
    engine = TDVPEngine(psi0, H0)

    for step = 1 : 100
        t = (step - 0.5) * dt
        Ht = hamiltonian(t)
        updateH!(engine, Ht)
        tdvpsweep!(engine, -im * dt)
    end
"""
updateH!(engine::TDVPEngine{<:AbstractLFTNProjEnv}, H) = updateH!(engine.sysenv, H)

updateH!(engine::TDVPEngine{<:AbstractLFTNProjEnv}, H, Ms::Vector{<:AbstractLFTN};
         weight::Real) = updateH!(engine.sysenv, H, Ms; weight)

#################################################################################

# Loop-free networks have no mid-chain bond: their sweeps do not fill `swdata.entropy`
getentropy(engine::TDVPEngine{<:AbstractLFTNProjEnv}) =
    error(string("`getentropy()`: Not available for loop-free networks; use ",
                 "`entanglement_entropy(getpsi(engine), link)` !!"))

#################################################################################
