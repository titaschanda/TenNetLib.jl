#################################################################################
#
# MERGE NOTES (for the merging agent; delete this block when merging)
#
# Target: src/lftn/state_envs.jl, after the `StateEnvs` constructors of loop-free networks.
# Mirrors `updateH!` and `_replace_env!` of src/mps/state_envs.jl.
#
# Exports: nothing new (`updateH!` is already exported).
# Docs: add to the `@docs` block of docs/src/lftn/state_envs.md:
#     updateH!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, H)
# CLAUDE.md: the line "`updateH!` (MPS only) always recalculates all environments." becomes
# "`updateH!` always recalculates all environments."
#
#################################################################################

"""
    function updateH!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, H)
    function updateH!(sysenv::StateEnvs{<:AbstractLFTNProjEnv}, H, Ms::Vector{<:AbstractLFTN};
                      weight::Float64)

Updates the Hamiltonian `H` in `sysenv::StateEnvs`, and the penalty states `Ms` if given.
`H` can be a `CouplingModel`, an `LFTNO` or `BTTNO`, or any environment of type
`AbstractLFTNProjEnv`. All the environments are recalculated. With `Ms`, the named argument
`weight::Float64` (`> 0`) is required: the weight of the penalty projectors.

The new environment must be of the same type as the one `sysenv` was created with, e.g., a
`CouplingModel` again for a `StateEnvs` created with a `CouplingModel`. The network must have
an orthogonality center, as after any sweep.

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
                  weight::Float64)
    if weight <= 0.0
        error(string("`updateH!()`: `weight` parameter should be > 0.0",
                     " (value passed was `weight=$weight`) !!"))
    end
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
    if typeof(PH) != typeof(sysenv.PH)
        error("`updateH!()`: `StateEnvs` was created with `$(typeof(sysenv.PH))`, not with `$(typeof(PH))` !!")
    end
    # An environment given by the user may already hold environments of another state, or
    # have its center elsewhere
    invalidate_env!(PH)
    position!(PH, sysenv.psi, orthocenter(sysenv.psi))
    sysenv.PH = PH
    return sysenv
end

#################################################################################
