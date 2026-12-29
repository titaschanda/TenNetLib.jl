using ITensors, ITensorMPS
using Documenter, TenNetLib

############################################################################

sitename = "TenNetLib.jl"

settings = Dict(
    :pages =>
        [
            "Home" => "index.md"
            "Getting started" => [
                "First steps" => "start/first_steps.md",
                "Writing Hamiltonians" => "start/hamiltonians.md",
                "Choosing the parameters" => "start/parameters.md",
                "Solvers and global settings" => "start/settings.md"
            ]
            "Finite MPS" => [
                "Overview" => "mps/overview.md",
                "Tutorial: ground states with DMRG" => "mps/tutorial_dmrg.md",
                "Tutorial: time evolution with TDVP" => "mps/tutorial_tdvp.md",
                "Tutorial: fermions in the Hubbard chain" => "mps/tutorial_fermions.md",
                "How-to guides" => "mps/howto.md",
                "How it works" => "mps/advanced.md"
            ]
            "Loop-free networks" => [
                "Overview" => "lftn/overview.md",
                "Tutorial: building networks" => "lftn/tutorial_networks.md",
                "Tutorial: DMRG on a binary tree" => "lftn/tutorial_dmrg.md",
                "Tutorial: time evolution on a binary tree" => "lftn/tutorial_tdvp.md",
                "How-to guides" => "lftn/howto.md",
                "How it works" => "lftn/advanced.md"
            ]
            "Clifford-augmented MPS" => [
                "Overview" => "camps/overview.md",
                "Tutorial: ground states with CA-DMRG" => "camps/tutorial_dmrg.md",
                "Tutorial: time evolution" => "camps/tutorial_tdvp.md",
                "How-to guides" => "camps/howto.md",
                "How it works" => "camps/advanced.md"
            ]
            "Infinite MPS" => [
                "Overview" => "ucmps/overview.md",
                "Tutorial: the Heisenberg chain with VUMPS" => "ucmps/tutorial_vumps.md",
                "Tutorial: iDMRG, then VUMPS" => "ucmps/tutorial_idmrg.md",
                "How-to guides" => "ucmps/howto.md",
                "How it works" => "ucmps/advanced.md"
            ]
            "API reference" => [
                "Hamiltonians and operators" => [
                    "OpStrings" => "base/opstrings.md",
                    "MPO from OpStrings" => "mps/mpo.md",
                    "CouplingModel" => "base/couplingmodel.md"
                ],
                "Finite MPS" => [
                    "StateEnvs for MPS" => "mps/state_envs.md",
                    "Local updates of MPS" => "mps/update_site.md",
                    "Sweeps of MPS" => "mps/sweep.md",
                    "DMRG for MPS" => "mps/dmrg.md",
                    "TDVP for MPS" => "mps/tdvp.md",
                    "Measurements of MPS" => "mps/measure.md"
                ],
                "Loop-free networks" => [
                    "LFTN and BTTN" => "lftn/lftn_struct.md",
                    "LFTNGraph" => "base/graph.md",
                    "Generating networks and graphs" => "lftn/generators.md",
                    "LFTNO and BTTNO" => "lftn/lftno.md",
                    "Applying gates and operators" => "lftn/apply.md",
                    "StateEnvs for loop-free networks" => "lftn/state_envs.md",
                    "Local updates of loop-free networks" => "lftn/update_site.md",
                    "Sweeps of loop-free networks" => "lftn/sweep.md",
                    "DMRG for loop-free networks" => "lftn/dmrg.md",
                    "TDVP for loop-free networks" => "lftn/tdvp.md",
                    "Measurements of loop-free networks" => "lftn/measure.md"
                ],
                "Clifford-augmented MPS" => [
                    "Circuits and disentangling" => "camps/circuit.md",
                    "CA-DMRG" => "camps/dmrg.md",
                    "Time evolution of CAMPS" => "camps/tdvp.md",
                    "Measurements, operators and overlaps" => "camps/measure.md"
                ],
                "Infinite MPS" => [
                    "States of infinite MPS" => "ucmps/states.md",
                    "MPO and environments" => "ucmps/envs.md",
                    "VUMPS" => "ucmps/vumps.md",
                    "iDMRG" => "ucmps/idmrg.md",
                    "Measurements of infinite MPS" => "ucmps/measure.md"
                ],
                "Solvers and global settings" => [
                    "Built-in solvers" => "base/solver.md",
                    "Global settings" => "base/global.md"
                ]
            ]
            "Troubleshooting" => "troubleshooting.md"
            "Developer notes" => [
                "Extending the library" => "developer/extending.md",
                "Internal types and methods" => "developer/internals.md"
            ]
            "Changelog" => "changelog.md"
        ],
    :format => Documenter.HTML(
        prettyurls = get(ENV, "CI", nothing) == "true",
        collapselevel = 1,
        # The canonical URL also makes Documenter add the preview image of link previews
        # (og:image, from assets/preview.png)
        canonical = "https://titaschanda.github.io/TenNetLib.jl/stable/",
        description = "Tensor network algorithms for quantum many-body problems in Julia: DMRG and TDVP for matrix product states, for tensor networks on any graph without loops, and for Clifford-augmented MPS, and VUMPS and iDMRG for infinite MPS.",
        assets = ["assets/favicon.ico", "assets/tennetlib.css", "assets/sidebar.js"]),
    :doctest => true,
    :checkdocs => :exports,
)

############################################################################

makedocs(;sitename=sitename,
         modules = [TenNetLib],
         authors = "Titas Chanda",
         settings...)

############################################################################

if get(ENV, "GITHUB_EVENT_NAME", nothing) == "workflow_dispatch"
  ENV["GITHUB_EVENT_NAME"] = "push"
end

deploydocs(;
  repo="github.com/titaschanda/TenNetLib.jl.git",
  devbranch="main",
  push_preview=true,
  deploy_config=Documenter.GitHubActions(),
)
