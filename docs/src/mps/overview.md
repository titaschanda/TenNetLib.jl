# Finite MPS

A matrix product state (MPS) writes the state of a chain of $N$ sites as a product of
tensors, one for each site, joined by links:
```math
|\psi\rangle = \sum_{s_1, \ldots, s_N} A_1^{s_1} A_2^{s_2} \cdots A_N^{s_N}
\, |s_1 s_2 \cdots s_N\rangle .
```
The dimension of the links, the *bond dimension*, sets how much entanglement the state can
hold, and with it the accuracy and the cost of a calculation.

![A matrix product state](../assets/figures/mps_state.svg)
*A finite MPS: one tensor $A_j$ for each site, joined by links; the physical legs $s_j$ point
down.*

TenNetLib.jl works with the `MPS` and `MPO` of ITensorMPS. It adds DMRG with two-site and
single-site updates, excited states, TDVP with two-site, single-site and dynamic updates, the
Global Subspace Expansion, Hamiltonians that keep their terms apart, measurements, and access
to every layer of the algorithms, down to a single local update.

## What you can do

| Task | Function |
|:--|:--|
| Find a ground state | [`dmrg2`](@ref dmrg2(psi0::MPS, H::T, params::DMRGParams; kwargs...) where T <: Union{MPO, Vector{MPO}, CouplingModel}), [`dmrg1`](@ref dmrg1(psi0::MPS, H::T, params::DMRGParams; kwargs...) where T <: Union{MPO, Vector{MPO}, CouplingModel}) |
| Find excited states | `dmrg2` and `dmrg1` with the states to project out and a `weight` |
| Continue a calculation with other parameters | [`StateEnvs`](@ref StateEnvs) and [`dmrg!`](@ref dmrg!(sysenv::StateEnvs{<:ProjEnv}, params::DMRGParams, nsite::Int; kwargs...)) |
| Leave a local minimum, enlarge the bonds | noise in [`DMRGParams`](@ref DMRGParams), [`krylov_extend!`](@ref krylov_extend!(psi::MPS, H; kwargs...)) |
| Evolve in real or imaginary time | [`TDVPEngine`](@ref TDVPEngine) and [`tdvpsweep!`](@ref tdvpsweep!(engine::TDVPEngine{<:ProjEnv}, time_step::Union{Float64, ComplexF64})), two-site, single-site or dynamic |
| Keep the terms of the Hamiltonian apart | [`CouplingModel`](@ref CouplingModel), [`applyH`](@ref applyH(H::CouplingModel, phi::MPS; kwargs...)) |
| Measure | [`measure`](@ref measure(::Type{T}, psi::MPS, opstr::String; kwargs...) where T <: Union{ComplexF64, Float64}), [`entanglement_entropy`](@ref entanglement_entropy(::MPS, ::Int)), [`bond_spectrum`](@ref bond_spectrum(::MPS, ::Int)) |
| Write sweeps and local updates by hand | [`fullsweep!`](@ref fullsweep!(sysenv::StateEnvs{<:ProjEnv}, solver, nsite::Int, swdata::SweepData; kwargs...)), [`update_position!`](@ref update_position!(sysenv::StateEnvs{<:ProjEnv}, solver, pos::Int, nsite::Int, ortho::String; kwargs...)) |
| Use an environment or a solver of your own | see [Extending the library](../developer/extending.md) |

The Hamiltonian is an `MPO`, a vector of MPOs whose sum is the Hamiltonian, or a
`CouplingModel`, all built from the same `OpStrings`; see
[Writing Hamiltonians](../start/hamiltonians.md).

## Things to know before you start

**Two-site or single-site updates.** `dmrg2` updates two sites at a time and grows the bonds
by itself. `dmrg1` updates one site at a time, which is cheaper, but its bonds grow only
while the noise is on, or through the Global Subspace Expansion. In TDVP, two-site updates
grow the bonds, while single-site updates keep them unless a Global Subspace Expansion
enlarges them; dynamic TDVP chooses between the two at every bond.

**The state of a `StateEnvs`.** [`StateEnvs`](@ref StateEnvs) holds the state together with
the environments of the Hamiltonian, and the sweeps change both in place. `getpsi(sysenv)`
returns a copy of its state; the state itself, `sysenv.psi`, must not be changed without
updating the environments (see
[keeping the environments valid](advanced.md#Keeping-the-environments-valid)).

**Measurements move the orthogonality center.** `measure`, `entanglement_entropy` and
`bond_spectrum` move the orthogonality center of the state they are given. Measure
`getpsi(sysenv)`, not `sysenv.psi`, if the sweeps will continue.

**Names shared with ITensorMPS.** ITensorMPS has a `dmrg` of its own, so the function
`TenNetLib.dmrg` is not exported and must be written with the module. The high-level
functions of TenNetLib.jl are `dmrg1` and `dmrg2`.

## Where to go next

 - **[Tutorial: ground states with DMRG](tutorial_dmrg.md)** finds the ground state of the
   Heisenberg chain and measures it.
 - **[Tutorial: time evolution with TDVP](tutorial_tdvp.md)** follows a quench in real time.
 - **[Tutorial: fermions in the Hubbard chain](tutorial_fermions.md)** finds the ground state
   of the Hubbard chain, with the Jordan-Wigner strings added by the library.
 - **[How-to guides](howto.md)** show single tasks: excited states, continuing a calculation,
   the Global Subspace Expansion, the variants of TDVP, measurements and saving to a file.
 - **[How it works](advanced.md)** explains the layers of the algorithms, the environments and
   the operators, and writes sweeps and local updates by hand.
 - The **API reference** has its own section for MPS:
   [`StateEnvs`](state_envs.md), [local updates](update_site.md), [sweeps](sweep.md),
   [DMRG](dmrg.md), [TDVP](tdvp.md) and [measurements](measure.md).

## References

 - S. R. White, *Density matrix formulation for quantum renormalization groups*,
   [Phys. Rev. Lett. **69**, 2863 (1992)](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.69.2863).
   DMRG.
 - M. Yang and S. R. White,
   [Phys. Rev. B **102**, 094315 (2020)](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.102.094315).
   The Global Subspace Expansion.

**Next:** [Tutorial: ground states with DMRG](tutorial_dmrg.md).
