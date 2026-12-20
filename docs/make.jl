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
                "Tasks with loop-free networks" => "howto/lftn.md",
                "MPS and loop-free networks side by side" => "howto/side_by_side.md"
            ]
            "Advanced topics" => [
                "Layers of abstraction" => "advanced/layers.md",
                "Environments" => "advanced/environments.md",
                "Operators and their application" => "advanced/operators.md",
                "Solvers" => "advanced/solvers.md",
                "Threads and global settings" => "advanced/threads.md"
            ]
            "Troubleshooting" => "troubleshooting.md"
            "API reference" => [
                "Operators" => [
                    "OpStrings" => "base/opstrings.md",
                    "MPO from OpStrings" => "mps/mpo.md",
                    "CouplingModel" => "base/couplingmodel.md",
                    "Jordan-Wigner strings" => "base/fermions.md"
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
                "Base" => [
                    "Graph" => "base/graph.md",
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
        description = "A Tensor Network Library (TenNetLib.jl) built on top of ITensors.jl and ITensorMPS.jl for quantum many-body problems.",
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
