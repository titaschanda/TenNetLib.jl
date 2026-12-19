using ITensors, ITensorMPS
using Documenter, TenNetLib

############################################################################

sitename = "TenNetLib.jl"

settings = Dict(
    :pages =>
        [
            "Introduction" => "index.md"
            "Tutorials" => [
                "Hamiltonians and operators" => "tutorials/hamiltonians.md",
                "Ground and excited states of MPS" => "tutorials/mps_dmrg.md",
                "Time evolution of MPS" => "tutorials/mps_tdvp.md",
                "Tree tensor networks" => "tutorials/trees.md",
                "Networks on any loop-free graph" => "tutorials/graphs.md",
                "Gates and operators on trees" => "tutorials/apply.md",
                "Fermions" => "tutorials/fermions.md"
            ]
            "Concepts" => [
                "Layers of abstraction" => "concepts/layers.md",
                "Environments" => "concepts/environments.md",
                "How operators are built" => "concepts/operators.md",
                "Performance and threading" => "concepts/performance.md"
            ]
            "Reference: base" => [
                "OpStrings" => "base/opstrings.md",
                "CouplingModel" => "base/couplingmodel.md",
                "Fermions" => "base/fermions.md",
                "Solvers" => "base/solver.md",
                "The Graph object" => "base/graph.md",
                "Global settings" => "base/global.md",
                "Miscellaneous" => "base/misc.md"
            ]
            "Reference: MPS" => [
                "MPO from OpStrings" => "mps/mpo.md",
                "StateEnvs and environments" => "mps/state_envs.md",
                "Local updates" => "mps/update_site.md",
                "Sweeps" => "mps/sweep.md",
                "DMRG" => "mps/dmrg.md",
                "TDVP" => "mps/tdvp.md",
                "Measurements" => "mps/measure.md"
            ]
            "Reference: loop-free networks" => [
                "Networks: LFTN and BTTN" => "lftn/lftn_struct.md",
                "Generating networks and graphs" => "lftn/generators.md",
                "Operators: LFTNO and BTTNO" => "lftn/lftno.md",
                "Applying gates and operators" => "lftn/apply.md",
                "StateEnvs and environments" => "lftn/state_envs.md",
                "Local updates" => "lftn/update_site.md",
                "Sweeps" => "lftn/sweep.md",
                "DMRG" => "lftn/dmrg.md",
                "Measurements" => "lftn/measure.md"
            ]
        ],
    :format => Documenter.HTML(
        prettyurls = get(ENV, "CI", nothing) == "true",
        description = "A Tensor Network Library (TenNetLib.jl) built on top of ITensors.jl and ITensorMPS.jl for quantum many-body problems.",
        assets = ["assets/favicon.ico", "assets/tennetlib.css"]),    
    :doctest => true,
    :checkdocs => :none,
)

                
############################################################################

makedocs(;sitename=sitename,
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
