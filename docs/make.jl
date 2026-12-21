using ITensors, ITensorMPS
using Documenter, TenNetLib

############################################################################

sitename = "TenNetLib.jl"

settings = Dict(
    :pages =>
        [
            "Home" => "index.md"
            "Getting started" => "getting_started.md"
            "Tutorials" => [
                "DMRG with MPS" => "tutorials/dmrg.md",
                "Time evolution with TDVP" => "tutorials/tdvp.md",
                "Building loop-free networks" => "tutorials/lftn_networks.md",
                "DMRG on loop-free networks" => "tutorials/lftn_dmrg.md",
                "Time evolution on loop-free networks" => "tutorials/lftn_tdvp.md",
                "Fermions: the Hubbard chain" => "tutorials/fermions.md"
            ]
            "How-to guides" => [
                "Choosing the parameters" => "howto/parameters.md",
                "Writing Hamiltonians" => "howto/operators.md",
                "Tasks with MPS" => "howto/mps.md",
                "Tasks with loop-free networks" => "howto/lftn.md"
            ]
            "Advanced topics" => [
                "Layers of abstraction" => "advanced/layers.md",
                "MPS and loop-free networks side by side" => "advanced/side_by_side.md",
                "Environments" => "advanced/environments.md",
                "Sweeps of loop-free networks" => "advanced/lftn_sweeps.md",
                "Operators and their application" => "advanced/operators.md",
                "Solvers" => "advanced/solvers.md",
                "Threads and global settings" => "advanced/threads.md"
            ]
            "Clifford-augmented MPS" => [
                "Overview" => "camps/overview.md",
                "Tutorial: ground states with CA-DMRG" => "camps/tutorial_dmrg.md",
                "Tutorial: time evolution" => "camps/tutorial_tdvp.md",
                "How-to guides" => "camps/howto.md"
            ]
            "Troubleshooting" => "troubleshooting.md"
            "API reference" => [
                "Operators" => [
                    "OpStrings" => "base/opstrings.md",
                    "MPO from OpStrings" => "mps/mpo.md",
                    "CouplingModel" => "base/couplingmodel.md"
                ],
                "Matrix product states" => [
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
                "Base" => [
                    "Built-in solvers" => "base/solver.md",
                    "Global settings" => "base/global.md"
                ]
            ]
            "Developer notes" => "developer/internals.md"
            "Changelog" => "changelog.md"
        ],
    :format => Documenter.HTML(
        prettyurls = get(ENV, "CI", nothing) == "true",
        collapselevel = 1,
        # The canonical URL also makes Documenter add the preview image of link previews
        # (og:image, from assets/preview.png)
        canonical = "https://titaschanda.github.io/TenNetLib.jl/stable/",
        description = "Tensor network algorithms for quantum many-body problems in Julia: DMRG and TDVP for matrix product states, for tensor networks on any graph without loops, and for Clifford-augmented MPS.",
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
