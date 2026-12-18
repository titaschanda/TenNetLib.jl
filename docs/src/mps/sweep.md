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
fullsweep!(sysenv::StateEnvs{<:ProjEnv}, solver, nsite::Int, swdata::SweepData; kwargs...)
```

## Perform a dynamical fullsweep

TenNetLib.jl defines the following function to dynamically decide whether to perform single- or
two-site update at each bond. In time evolution, a two-site update is used at a bond only if
it would add a weight larger than `dynamic_threshold` (by default, `cutoff`) to new directions,
i.e., if $|\delta t|^2\,\epsilon_b > \texttt{dynamic\_threshold}$, where $\epsilon_b$ is the
squared norm of the part of $H|\psi\rangle$ at bond $b$ that a one-site update cannot capture.
Global Subspace Expansion is performed at the first sweep and at every `extendat`th sweep,
followed by a one-site sweep without cutoff.

```@docs
dynamic_fullsweep!(sysenv::StateEnvs{<:ProjEnv}, solver, swdata::SweepData; kwargs...)
```

## Global Subspace Expansion

Following [Phys. Rev. B **102**, 094315 (2020)](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.102.094315), a Global Subspace Expansion can be performed using Krylov subspace. The environments can be created by an `MPO`, a `Vector{MPO}` or a `CouplingModel`, with or without penalty states. The Krylov vectors are found by `applyH`; for a `CouplingModel` it works directly with the terms, without making an MPO. A user-defined environment can use GSE if it defines `applyH`.

For `CouplingModel` and `Vector{MPO}`, `applyH` uses a random MPS to find the basis of
$H|\psi\rangle$. The option `extension_applyH_oversample` (default `10`) sets how many extra
random states are used in each symmetry sector (it is not used for a single `MPO` or a
user-defined environment). Increase it, up to about
`extension_applyH_maxdim`, if the accuracy of the Krylov vectors matters more than the cost.


```@docs
krylov_extend!(psi::MPS, H; kwargs...)
krylov_extend!(sysenv::StateEnvs{<:ProjEnv}; kwargs...)
applyH(H::CouplingModel, phi::MPS; kwargs...)
applyH(P::ProjMPO, phi::MPS; kwargs...)
```

!!! info
    Apart from TDVP, Global Subspace Expansion is also very useful for DMRG to get rid of nasty
    local minimas.

