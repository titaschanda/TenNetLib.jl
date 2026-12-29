#################################################################################

"""
    function StateEnvs(psi::AbstractLFTN, H::CouplingModel)
    function StateEnvs(psi::AbstractLFTN, H::AbstractLFTNO)
    function StateEnvs(psi::AbstractLFTN, P::AbstractLFTNProjEnv)
    function StateEnvs(psi::AbstractLFTN, H, Ms::Vector{<:AbstractLFTN};
                       weight::Real)

Returns the `StateEnvs` of a loop-free network: a copy of the network `psi` together with
the environments of the Hamiltonian `H`. The sweeps of
[`dmrg!`](@ref dmrg!(::StateEnvs{<:AbstractLFTNProjEnv}, ::DMRGParams)) and of TDVP update
it in place. With the penalty states `Ms`, `weight` times the projector onto each of them is
added to `H`, for an excited state.

#### Arguments:
 - `psi::AbstractLFTN`: The network, an `LFTN` or a `BTTN`, of which a copy is stored.
 - `H`: The Hamiltonian: a `CouplingModel`, or an `LFTNO` or a `BTTNO` with the structure of
   `psi`. With threading enabled, the terms of a `CouplingModel` are contracted in parallel.
 - `P::AbstractLFTNProjEnv`: Any environment, in place of `H`. A copy is used, without the
   environments it may hold of another network.
 - `Ms::Vector{<:AbstractLFTN}`: The penalty states, for an excited state. With QNs, they
   must be in the symmetry sector of `psi`.

#### Named arguments and their default values:
 - `weight::Real` (required with `Ms`, `> 0`): Weight of the penalty projectors.

#### Example:
    # H: an LFTNO, a BTTNO or a CouplingModel
    sysenv = StateEnvs(psi0, H)

    params = DMRGParams(; maxdim = [32, 64],
                        nsweeps = [5, 5],
                        cutoff = 1e-12,
                        noise = [1e-3, 1e-5],
                        disable_noise_after = [4, 4])

    swdata = dmrg!(sysenv, params)

    psi = getpsi(sysenv)

    # with the ground state psi as a penalty state, for the first excited state
    sysenv1 = StateEnvs(psi0, H, [psi]; weight = 10.0)
"""
StateEnvs(psi::AbstractLFTN, H::CouplingModel) = StateEnvs(psi, LFTNProjCouplingModel(psi, H))

StateEnvs(psi::AbstractLFTN, H::AbstractLFTNO) = StateEnvs(psi, ProjLFTNO(psi, H))

function StateEnvs(psi::AbstractLFTN,
                   H::Union{CouplingModel, AbstractLFTNO, AbstractLFTNProjEnv},
                   Ms::Vector{<:AbstractLFTN}; weight::Real)
    _check_weight("StateEnvs", weight)
    return StateEnvs(psi, LFTNProjPenalty(psi, _lftn_projenv(psi, H), Ms; weight = weight))
end

_lftn_projenv(psi::AbstractLFTN, H::CouplingModel) = LFTNProjCouplingModel(psi, H)

_lftn_projenv(psi::AbstractLFTN, H::AbstractLFTNO) = ProjLFTNO(psi, H)

_lftn_projenv(psi::AbstractLFTN, H::AbstractLFTNProjEnv) = H

#################################################################################

# A copy of the environment `P`, without the environments that it may hold of another network
function _fresh_env(fname::String, P::AbstractLFTNProjEnv,
                    psi::AbstractLFTN)::AbstractLFTNProjEnv
    _check_env_structure(fname, P, psi)
    P = copy(P)
    invalidate_env!(P)
    hasnode(psi, orthocenter(psi)) && position!(P, psi, orthocenter(psi))
    return P
end

#################################################################################

"""
    function position!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, node::LFTNNode)

Moves the environments to `node`, so that `product` applies the effective Hamiltonian at
`node`, as `position!` of an MPS does at a position. The built-in environments are computed
only when `product` needs them. It does not move the orthogonality center: the center must
already be at `node` (use `move_center!` to move it).
"""
function position!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, node::LFTNNode)
    if orthocenter(sysenv.psi) != node
        error(string("`position!()`: The orthogonality center of the network is at ",
                     "$(orthocenter(sysenv.psi)), not at $node: use `move_center!` !!"))
    end
    position!(sysenv.PH, sysenv.psi, node)
    return sysenv
end

#################################################################################

# Moves the orthogonality center of the network to `node` and the environments with it,
# truncating the bonds on the way with `maxdim` and `cutoff`. Returns the largest truncation
# error of these bonds (`0.0` if none was truncated). Used by the local updates and the
# sweeps. `move_center!` moves the center without truncation.
function _move_center!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, node::LFTNNode;
                       maxdim::Int = typemax(Int),
                       mindim::Int = 1,
                       cutoff::Float64 = Float64_threshold(),
                       svd_alg::String = "divide_and_conquer",
                       normalize::Bool = true)::Float64

    # Without an orthogonality center, every tensor changes
    !hasnode(sysenv.psi, orthocenter(sysenv.psi)) && invalidate_env!(sysenv.PH)

    truncerr = _orthogonalize!(sysenv.psi, node;
                               normalize = normalize,
                               maxdim = maxdim,
                               mindim = mindim,
                               cutoff = cutoff,
                               svd_alg = svd_alg)

    position!(sysenv.PH, sysenv.psi, node)
    return truncerr
end

#################################################################################

"""
    function move_center!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, node::LFTNNode;
                          recalc_env::Bool = false)

Moves the orthogonality center of the network to `node`, without truncation, and the
environments with it. Use it in place of `orthogonalize!(sysenv.psi, node)`, which does not
update the environments. After any other change of `sysenv.psi`, use `recalc_env = true` to
compute all the environments again.
"""
function move_center!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, node::LFTNNode;
                      recalc_env::Bool = false)
    if !hasnode(sysenv.psi, node)
        error("`move_center!()`: Node $node is not in the network !!")
    end
    recalc_env && invalidate_env!(sysenv.PH)
    _move_center!(sysenv, node; cutoff = 0.0, normalize = false)
    return sysenv
end

#################################################################################

"""
    function move_qnnode!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, node::LFTNNode)

Moves the QN index (tagged `"QN"`) of the network in `sysenv` to `node`, as
[`move_qnnode!(psi, node)`](@ref move_qnnode!(psi::AbstractLFTN, node::LFTNNode)), and
discards the environments that contain the tensors that change. The orthogonality center
does not move.

#### Example:
    sysenv = StateEnvs(psi0, H)
    move_qnnode!(sysenv, (2, 1))

    psi = getpsi(sysenv)
    qnnode(psi) == (2, 1)
"""
function move_qnnode!(sysenv::StateEnvs{<:AbstractLFTNProjEnv},
                      node::LFTNNode)::StateEnvs{<:AbstractLFTNProjEnv}
    psi = sysenv.psi
    if !hasqns(psi)
        error("`move_qnnode!()`: The network does not have QNs !!")
    end
    if !hasnode(psi, node)
        error("`move_qnnode!()`: Node $node is not in the network !!")
    end

    path = shortest_path(psi.graph, qnnode(psi), node)
    move_qnnode!(psi, node)

    # A link holds the side away from the center: it is outdated if a node of `path` is on
    # that side, i.e., if the link is between the center and a node of `path`.
    center = orthocenter(psi)
    if !hasnode(psi, center)
        invalidate_env!(sysenv.PH)
    else
        for x in path
            direc = shortest_path(psi.graph, center, x)
            for ii = 1 : length(direc) - 1
                invalidate_env!(sysenv.PH, LFTNLink(direc[ii], direc[ii+1]))
            end
        end
    end
    return sysenv
end

#################################################################################

"""
    function updateH!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, H)
    function updateH!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, H,
                      Ms::Vector{<:AbstractLFTN}; weight::Real)

Replaces the Hamiltonian of `sysenv` by `H`, and its penalty states by `Ms` if given. The
network is kept, and all the environments are recalculated. `H` can be a `CouplingModel`,
an `LFTNO` or a `BTTNO`, or any environment of type `AbstractLFTNProjEnv`.

`H` must be of the same kind as the Hamiltonian that `sysenv` was created with, e.g., a
`CouplingModel` again for a `StateEnvs` created with a `CouplingModel`. `Ms` must be given
if and only if `sysenv` has penalty states. The network must have an orthogonality center,
as after any sweep.

#### Named arguments and their default values:
 - `weight::Real` (required with `Ms`, `> 0`): Weight of the penalty projectors.

#### Example:
    # hamiltonian(h): a function that returns the Hamiltonian for the parameter h
    H0 = hamiltonian(0.0)
    sysenv = StateEnvs(psi0, H0)

    # follow the ground state while the parameter changes
    for h = 0.1 : 0.1 : 1.0
        Hh = hamiltonian(h)
        updateH!(sysenv, Hh)
        dmrg!(sysenv, params)
    end
"""
updateH!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, H) =
    _replace_env!(sysenv, _lftn_projenv(_lftn_check_center("updateH!", sysenv.psi), H))

function updateH!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, H, Ms::Vector{<:AbstractLFTN};
                  weight::Real)
    _check_weight("updateH!", weight)
    psi = _lftn_check_center("updateH!", sysenv.psi)
    return _replace_env!(sysenv, LFTNProjPenalty(psi, _lftn_projenv(psi, H), Ms;
                                                 weight = weight))
end

#################################################################################

# Returns `psi` if it has an orthogonality center, and raises an error otherwise
function _lftn_check_center(fname::String, psi::AbstractLFTN)::AbstractLFTN
    if !hasnode(psi, orthocenter(psi))
        error("`$fname()`: The network does not have an orthogonality center !!")
    end
    return psi
end

#################################################################################

function _replace_env!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, PH::AbstractLFTNProjEnv)
    _check_env_structure("updateH!", PH, sysenv.psi)
    if typeof(PH) != typeof(sysenv.PH)
        error("`updateH!()`: `StateEnvs` was created with `$(typeof(sysenv.PH))`, not " *
              "with `$(typeof(PH))` !!")
    end
    # An environment given by the user may already hold environments of another state, or
    # have its center elsewhere
    PH = _fresh_env("updateH!", PH, sysenv.psi)
    position!(PH, sysenv.psi, orthocenter(sysenv.psi))
    sysenv.PH = PH
    return sysenv
end

#################################################################################

"""
    function product(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, v::ITensor)

Returns the effective Hamiltonian applied to `v`, at the orthogonality center of the
network.
"""
product(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, v::ITensor) =
    product(sysenv.PH, sysenv.psi, v)

#################################################################################
