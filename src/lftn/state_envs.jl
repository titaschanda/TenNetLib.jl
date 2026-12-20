#################################################################################

"""
    function StateEnvs(psi::AbstractLFTN, H::CouplingModel)
    function StateEnvs(psi::AbstractLFTN, H::AbstractLFTNO)
    function StateEnvs(psi::AbstractLFTN, H, Ms::Vector{<:AbstractLFTN};
                       weight::Float64)

Constructors of the `StateEnvs` for a loop-free tensor network. `H` can be a
`CouplingModel`, an `LFTNO` or `BTTNO` (with the structure of `psi`), or any environment of
type `AbstractLFTNProjEnv`, which is used as it is.
`Ms` are the penalty states used for excited states. Each term in the `CouplingModel` is
contracted in parallel if threading is enabled.

#### Named arguments:
 - `weight::Float64` (required with `Ms`, `> 0`): Weight of the penalty projectors.
"""
StateEnvs(psi::AbstractLFTN, H::CouplingModel) = StateEnvs(psi, LFTNProjCouplingModel(psi, H))

StateEnvs(psi::AbstractLFTN, H::AbstractLFTNO) = StateEnvs(psi, ProjLFTNO(psi, H))

function StateEnvs(psi::AbstractLFTN, H::Union{CouplingModel, AbstractLFTNO, AbstractLFTNProjEnv},
                   Ms::Vector{<:AbstractLFTN}; weight::Float64)
    if weight <= 0.0
        error(string("`StateEnvs()`: `weight` parameter should be > 0.0",
                     " (value passed was `weight=$weight`) !!"))
    end
    return StateEnvs(psi, LFTNProjPenalty(psi, _lftn_projenv(psi, H), Ms; weight = weight))
end

_lftn_projenv(psi::AbstractLFTN, H::CouplingModel) = LFTNProjCouplingModel(psi, H)

_lftn_projenv(psi::AbstractLFTN, H::AbstractLFTNO) = ProjLFTNO(psi, H)

_lftn_projenv(psi::AbstractLFTN, H::AbstractLFTNProjEnv) = H

#################################################################################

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
"""
function position!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, node::LFTNNode;
                   maxdim::Int = typemax(Int),
                   mindim::Int = 1,
                   cutoff::Float64 = Float64_threshold(),
                   svd_alg::String = "divide_and_conquer",
                   normalize::Bool = true)::Nothing

    # Without an orthogonality center, every tensor changes
    !hasnode(sysenv.psi, orthocenter(sysenv.psi)) && invalidate_env!(sysenv.PH)

    orthogonalize!(sysenv.psi, node;
                   normalize=normalize,
                   maxdim=maxdim,
                   mindim=mindim,
                   cutoff=cutoff,
                   svd_alg=svd_alg)

    position!(sysenv.PH, sysenv.psi, node)
    return nothing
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
    function product(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, v::ITensor)

Returns the matrix-vector product between the environment and input ITensor `v` at the
orthogonality center.
"""
product(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, v::ITensor) = product(sysenv.PH, sysenv.psi, v)

#################################################################################
