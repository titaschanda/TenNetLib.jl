#################################################################################

"""
    function StateEnvs(psi::AbstractLFTN, H::CouplingModel)
    function StateEnvs(psi::AbstractLFTN, H::AbstractLFTNO)
    function StateEnvs(psi::AbstractLFTN, P::AbstractLFTNProjEnv)
    function StateEnvs(psi::AbstractLFTN, H, Ms::Vector{<:AbstractLFTN};
                       weight::Real)

Constructors of the `StateEnvs` for a loop-free tensor network. `H` can be a
`CouplingModel`, an `LFTNO` or `BTTNO` (with the structure of `psi`), or `P` any environment
of type `AbstractLFTNProjEnv`, of which a copy is used, without the environments it may hold
of another network. `Ms` are the penalty states used for excited states; with QNs, they must
be in the symmetry sector of `psi`. Each term in the `CouplingModel` is contracted in
parallel if threading is enabled.

#### Named arguments and their default values:
 - `weight::Real` (required with `Ms`, `> 0`): Weight of the penalty projectors.
"""
StateEnvs(psi::AbstractLFTN, H::CouplingModel) = StateEnvs(psi, LFTNProjCouplingModel(psi, H))

StateEnvs(psi::AbstractLFTN, H::AbstractLFTNO) = StateEnvs(psi, ProjLFTNO(psi, H))

function StateEnvs(psi::AbstractLFTN, H::Union{CouplingModel, AbstractLFTNO, AbstractLFTNProjEnv},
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
    function position!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, node::LFTNNode;
                       maxdim::Int = typemax(Int),
                       mindim::Int = 1,
                       cutoff::Float64 = Float64_threshold(),
                       svd_alg::String = "divide_and_conquer",
                       normalize::Bool = true)

Moves the orthogonality center of the network to `node` and the environments with it. The
bonds on the way are truncated with `maxdim` and `cutoff`. Unlike `position!` for an MPS, which
only computes the environments, it moves the orthogonality center; `move_center!` moves it
without truncation.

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

"""
    function move_center!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, node::LFTNNode;
                          recalcEnv::Bool = false)

Moves the orthogonality center of the network to `node`, without truncation, and the
environments with it. If the network was modified in any other way, use `recalcEnv = true` to
compute all the environments again.
"""
function move_center!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, node::LFTNNode;
                      recalcEnv::Bool = false)
    if !hasnode(sysenv.psi, node)
        error("`move_center!()`: Node $node is not in the network !!")
    end
    recalcEnv && invalidate_env!(sysenv.PH)
    position!(sysenv, node; cutoff = 0.0, normalize = false)
    return sysenv
end

#################################################################################

"""
    function move_qnnode!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, node::LFTNNode)

Moves the QN index (tagged `"QN"`) of the network in `sysenv` to `node`, as
[`move_qnnode!(psi::AbstractLFTN, node::LFTNNode)`](@ref), and discards the environments that
contain the tensors that change. The orthogonality center does not move.

#### Example:
    sysenv = StateEnvs(psi0, H)
    move_qnnode!(sysenv, (2, 1))
    qnnode(getpsi(sysenv)) == (2, 1)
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

Updates the Hamiltonian `H` in `sysenv::StateEnvs`, and the penalty states `Ms` if given.
`H` can be a `CouplingModel`, an `LFTNO` or `BTTNO`, or any environment of type
`AbstractLFTNProjEnv`. All the environments are recalculated.

The new environment must be of the same type as the one `sysenv` was created with, e.g., a
`CouplingModel` again for a `StateEnvs` created with a `CouplingModel`. The network must have
an orthogonality center, as after any sweep.

#### Named arguments and their default values:
 - `weight::Real` (required with `Ms`, `> 0`): Weight of the penalty projectors.

#### Example:
    sysenv = StateEnvs(psi0, H(0.0))
    for h in 0.1 : 0.1 : 1.0    # follow the ground state while a parameter changes
        updateH!(sysenv, H(h))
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
        error("`updateH!()`: `StateEnvs` was created with `$(typeof(sysenv.PH))`, not with `$(typeof(PH))` !!")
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

Returns the effective Hamiltonian at the orthogonality center applied to `v`.
"""
product(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, v::ITensor) = product(sysenv.PH, sysenv.psi, v)

#################################################################################
