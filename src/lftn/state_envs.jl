#################################################################################

"""
    function StateEnvs(psi::AbstractLFTN, H::CouplingModel)
    function StateEnvs(psi::AbstractLFTN, H::CouplingModel, Ms::Vector{<:AbstractLFTN};
                       weight::Float64)

Constructors of the `StateEnvs` for a loop-free tensor network. `Ms` are the penalty states
used for excited states. Each terms in the `CouplingModel` are contracted in parallel if
threading is enabled.
"""
StateEnvs(psi::AbstractLFTN, H::CouplingModel) = StateEnvs(psi, LFTNProjCouplingModel(psi, H))

function StateEnvs(psi::AbstractLFTN, H::CouplingModel, Ms::Vector{<:AbstractLFTN};
                   weight::Float64)
    if weight <= 0.0
        error(string("`StateEnvs()`: `weight` parameter should be > 0.0",
                     " (value passed was `weight=$weight`) !!"))
    end
    PH = LFTNProjPenalty(psi, LFTNProjCouplingModel(psi, H), Ms; weight = weight)
    return StateEnvs(psi, PH)
end

#################################################################################

"""
    function position!(sysenv::StateEnvs{<:LFTNProjEnv}, node::LFTNNode;
                       maxdim::Int = typemax(Int),
                       mindim::Int = 1,
                       cutoff::Float64 = Float64_threshold(),
                       svd_alg::String = "divide_and_conquer",
                       normalize::Bool = true)

Moves the orthogonality center of the network to `node` and the environments with it. The
bonds on the way are truncated with `maxdim` and `cutoff`.

#### Named arguments and their default values:
 - `normalize::Bool = true`: Whether to normalize afterwards.
 - `maxdim::Int = typemax(Int)`: Maximum bond dimension after SVD truncation.
 - `mindim::Int = 1`: Minimum bond dimension after SVD truncation.
 - `cutoff::Float64 = Float64_threshold()`: Cutoff for SVD truncation.
 - `svd_alg::String = "divide_and_conquer"`.
"""
function position!(sysenv::StateEnvs{<:LFTNProjEnv}, node::LFTNNode;
                   maxdim::Int = typemax(Int),
                   mindim::Int = 1,
                   cutoff::Float64 = Float64_threshold(),
                   svd_alg::String = "divide_and_conquer",
                   normalize::Bool = true,
                   node_to_skip::Union{LFTNNode, Nothing} = nothing
                   )::Nothing
    oc = orthocenter(sysenv.psi)

    orthogonalize!(sysenv.psi, node;
                   normalize=normalize,
                   maxdim=maxdim,
                   mindim=mindim,
                   cutoff=cutoff,
                   svd_alg=svd_alg)

    position!(sysenv.PH, sysenv.psi, oc, node;
              node_to_skip=node_to_skip)
    return nothing
end

#################################################################################

"""
    function move_center!(sysenv::StateEnvs{<:LFTNProjEnv}, node::LFTNNode;
                          recalcEnv::Bool = false)

Moves the orthogonality center of the network to `node`, without truncation, and the
environments with it. If the network was modified in any other way, use `recalcEnv = true` to
compute all the environments again.
"""
function move_center!(sysenv::StateEnvs{<:LFTNProjEnv}, node::LFTNNode;
                      recalcEnv::Bool = false)
    if !hasnode(sysenv.psi, node)
        error("`move_center!()`: Node $node is not in the network !!")
    end
    if recalcEnv || !hasnode(sysenv.psi, orthocenter(sysenv.psi))
        orthogonalize!(sysenv.psi, node; cutoff = 0.0)
        sysenv.PH = _rebuild_env(sysenv.PH, sysenv.psi)
    else
        position!(sysenv, node; cutoff = 0.0, normalize = false)
    end
    return sysenv
end

#################################################################################

Base.eltype(sysenv::StateEnvs{<:LFTNProjEnv}) = Base.eltype(sysenv.PH, sysenv.psi)

#################################################################################

"""
    function product(sysenv::StateEnvs{<:LFTNProjEnv}, v::ITensor)

Returns the `Matrix-Vector` product between the environment and input ITensor `v` at the
orthogonality center.
"""
product(sysenv::StateEnvs{<:LFTNProjEnv}, v::ITensor) = product(sysenv.PH, sysenv.psi, v)

#################################################################################
