# Sweeping through the MPS

At a lower level of abstraction, TenNetLib.jl allows to control each fullsweep
(left-to-right and right-to-left) manually to update `StateEnvs`.

Skip this part if you want to avoid lower-level abstraction.

## `SweepData`

TenNetLib.jl defines a struct, called  `SweepData`, to store essential data after each fullsweep.

```@docs
SweepData
Base.copy(swdata::SweepData)
```

## Perform a fullsweep

```@docs
fullsweep!(sysenv::StateEnvs, solver, nsite::Int, swdata::SweepData; kwargs...)
```

## Perform a dynamical fullsweep

TenNetLib.jl defines the following function to dynamically decide whether to perform single- or
two-site update at each bond, depending on the entropy growth at the previous halfsweep.

```@docs
dynamic_fullsweep!(sysenv::StateEnvs, solver, swdata::SweepData; kwargs...)
```

## Global Subspace Expansion

Following [Phys. Rev. B **102**, 094315 (2020)](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.102.094315), a Global Subspace Expansion can be performed using Krylov subspace. The environments can be created by an `MPO`, a `Vector{MPO}` or a `CouplingModel`, with or without penalty states. The Krylov vectors are found by `applyH`; for a `CouplingModel` it works directly with the terms, without making an MPO. A user-defined environment can use GSE if it defines `applyH`.


```@docs
krylov_extend!(psi::MPS, H; kwargs...)
krylov_extend!(sysenv::StateEnvs; kwargs...)
applyH(H::CouplingModel, phi::MPS; kwargs...)
applyH(P::ProjMPO, phi::MPS; kwargs...)
```

!!! info
    Apart from TDVP, Global Subspace Expansion is also very useful for DMRG to get rid of nasty
    local minimas.

