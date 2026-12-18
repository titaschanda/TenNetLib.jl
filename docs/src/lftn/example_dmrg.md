# Example: DMRG with BTTN and LFTN

## Ground state search with a BTTN

A straight-forward ground-state search can be performed as follows.

```
using ITensors
using ITensorMPS
using TenNetLib

let
    N = 32
    sites = siteinds("S=1/2",N; conserve_qns = true)
    os = OpStrings()
    
    for j=1:N-1
        os += 1, "Sz" => j, "Sz" => j+1
        os += 0.5, "S+" => j, "S-" => j+1
        os += 0.5, "S-" => j, "S+" => j+1
    end
    
    H = CouplingModel(os,sites)

    psi0 = random_bttn(sites; linkdims = 12, qn = QN("Sz", 0))

    params = DMRGParams(; nsweeps = [10, 10], maxdim = [20, 50],
                        cutoff = 1e-14, noise = 1e-3, noisedecay = 2,
                        disable_noise_after = 5)

    en, psi = dmrg1(psi0, H, params)
end
```

!!! warning
    For loop-free tensor networks, direct `MPO` input is not supported. One can, however,
    prepare a `CouplingModel` from `MPO` using
    [`CouplingModel(mpos::MPO...)`](@ref CouplingModel(mpos::MPO...)). 

Instead of using such higher-level code, one can also use lower-level functions for a better
control.
```
sysenv = StateEnvs(psi0, H)

swdata = dmrg!(sysenv, params)

# Get energy from `Sweepdata`
energy = swdata.energy[end]

# take a shallow copy of the network
# if the `StateEnvs` will be updated later again
psi = getpsi(sysenv)

# Alternatively, take the psi from `StateEnvs` itself.
# NOTE: This can crash the simulation, if the network is modified (e.g., in measurements)
# and `StateEnvs` is going to be updated later on.
# psi = sysenv.psi
```

## Ground state search with an LFTN on any loop-free graph

The graph and the node of each site are given by the user. Here, four nodes with two sites
each are joined to one central node.

```
graph = Graph{LFTNNode}()
for k = 1 : 4
    addnode!(graph, (1, k))
end
addnode!(graph, (2, 1))
for k = 1 : 4
    addedge!(graph, (1, k), (2, 1))
end
sitenodes = Dict(j => (1, (j + 1) ÷ 2) for j = 1 : 8)

# `H` must be defined on these 8 sites
psi0 = random_lftn(sites, graph, sitenodes; linkdims = 4, qn = QN("Sz", 0))
en, psi = dmrg1(psi0, H, params)
```

By default, each halfsweep visits the nodes depth-first from the central node. A different
path can be given by the option `sweeppath`.

## Excited state search

Excited state search is also straightforword.

```
# Given a ground state `psi_gr`, initial network `psi0`,
# and a Hamiltonian `H`

en, psi = dmrg1(psi0, H, [psi_gr], params; weight = 10.0)
```

Similarly, using `StateEnvs`:
```
sysenv_ex = StateEnvs(psi0, H, [psi_gr]; weight = 10.0)
swdata_ex = dmrg!(sysenv_ex, params)

# Get energy from `Sweepdata`
energy1 = swdata_ex.energy[end]

# take a shallow copy of the network
# if the `StateEnvs` will be updated later again
psi1 = getpsi(sysenv_ex)
```
