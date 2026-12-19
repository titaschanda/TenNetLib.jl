# Layers of abstraction

TenNetLib.jl is built in layers. Each layer is public, and each one calls only the layer below
it, so an algorithm can be run with one function call, or written step by step with any part
replaced:

![Layers of abstraction](../assets/figures/layers.svg)

| Layer | What it does | MPS | Loop-free networks |
|:------|:-------------|:----|:-------------------|
| High level | the whole algorithm, from an initial state | `dmrg1`, `dmrg2`, `TDVPEngine` + `tdvpsweep!` | `dmrg1` |
| Driver | stages of sweeps, with changing parameters and stopping criteria | `dmrg!`, `tdvpsweep!` | `dmrg!` |
| Sweep | one sweep through the state | `fullsweep!`, `dynamic_fullsweep!` | `fullsweep!` |
| Local update | one site, bond or node; basis enlargement | `update_position!`, `krylov_extend!` | `update_position!`, `subspace_expand!` |
| State + environments | the state and the contractions of $\langle\psi\vert H\vert\psi\rangle$ around it | `StateEnvs` | `StateEnvs` |

**State and environments.** A `StateEnvs` holds the state and its environment: the parts of
$\langle\psi|H|\psi\rangle$ around the sites being updated (see [Environments](environments.md)).
It is built from the state and the Hamiltonian, given as an `MPO`, a `Vector{MPO}`, a
`CouplingModel`, an `LFTNO` or `BTTNO`, or a user-defined environment. Penalty states for
excited states are added at this level.

**Local update.** `update_position!` updates the state at one place with a **solver**:
`eig_solver` (lowest eigenvector, for DMRG) or `exp_solver` (exponential, for TDVP). Any
function with the same signature can be used as a solver. The options of the inbuilt solvers
(`solver_tol`, `solver_krylovdim`, ...) are passed to KrylovKit.jl.

**Sweep.** `fullsweep!` calls `update_position!` along the whole state, and records the
energy, the bond dimensions, the entropy and the truncation errors in a `SweepData`.

**Driver.** `dmrg!` runs the stages of `DMRGParams`: the bond dimension, the cutoff and the
noise of each stage, and the convergence criteria. `tdvpsweep!` runs one TDVP sweep with the
right half steps and reverse steps.

**High level.** `dmrg1` and `dmrg2` build the `StateEnvs`, run `dmrg!`, and return the energy
and the state. `TDVPEngine` holds a `StateEnvs` for `tdvpsweep!`.

The options are passed down from the high level to the lowest one as keyword arguments. An
unknown option raises an error with the inbuilt solvers, so that misspelled options do not go
unnoticed.

The tutorials show every layer in action:
[Ground and excited states of MPS](../tutorials/mps_dmrg.md),
[Time evolution of MPS](../tutorials/mps_tdvp.md), and
[Tree tensor networks](../tutorials/trees.md).
