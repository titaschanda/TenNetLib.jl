# MPS and loop-free networks side by side

The same tasks for a matrix product state and for a loop-free tensor network. Functions marked
"ITensorMPS" come from ITensorMPS.jl; all others are functions of TenNetLib.jl. The loop-free
column works for both `LFTN` and `BTTN`. Arguments are named as in the tutorials, e.g., `psi0`
for an initial state, `sysenv` for a `StateEnvs` and `engine` for a `TDVPEngine`; `graph` and
`site_to_node` describe the structure of a network (see
[Building loop-free networks](../tutorials/lftn_networks.md)).

## States and operators

| Task | MPS | Loop-free network |
|:-----|:----|:------------------|
| Random initial state | `random_mps(sites, states; linkdims)` (ITensorMPS) | `random_bttn(sites; linkdims, qn)`, `random_lftn(sites, graph, site_to_node; linkdims, qn)` |
| Product state | `MPS(sites, states)` (ITensorMPS) | not available |
| Hamiltonian | `MPO(os, sites)`, `CouplingModel(os, sites)` | `BTTNO(os, psi)`, `LFTNO(os, psi)`, `CouplingModel(os, sites)` |
| Largest bond dimension | `maxlinkdim(psi)` | `maxlinkdim(psi)` |

## Ground and excited states

| Task | MPS | Loop-free network |
|:-----|:----|:------------------|
| Ground state | `dmrg2(psi0, H, params)`, `dmrg1(psi0, H, params)` | `dmrg1(psi0, H, params)` |
| Excited state | `dmrg2(psi0, H, [psi], params; weight)` | `dmrg1(psi0, H, [psi], params; weight)` |
| Leaving a local minimum | noise, `krylov_extend!(sysenv)` | noise, `krylov_extend!(sysenv)` |

## Lower-level functions

| Task | MPS | Loop-free network |
|:-----|:----|:------------------|
| State with environments | `StateEnvs(psi0, H)` | `StateEnvs(psi0, H)` |
| Copy of its state | `getpsi(sysenv)` | `getpsi(sysenv)` |
| DMRG on it | `dmrg!(sysenv, params, nsite)` | `dmrg!(sysenv, params)` |
| One sweep | `fullsweep!(sysenv, solver, nsite, swdata)` | `fullsweep!(sysenv, solver, swdata)` |
| One local update | `update_position!(sysenv, solver, pos, nsite, ortho)` | `update_position!(sysenv, solver, node)` |
| Enlarging all bonds | `krylov_extend!(sysenv)` | `krylov_extend!(sysenv)` |
| Enlarging one link | not needed | `subspace_expand!(sysenv.psi, node, nextnode, maxadd, noise)` |
| Moving the orthogonality center | `move_center!(sysenv, pos)` | `move_center!(sysenv, node)` |
| Moving the orthogonality center of a state without environments | `orthogonalize!(psi, j)` (ITensorMPS) | `orthogonalize!(psi, node)` |
| Environments at a position | `position!(sysenv, pos)` | `position!(sysenv, node)`, with the center already at `node` |
| New Hamiltonian | `updateH!(sysenv, H)` | `updateH!(sysenv, H)` |

## Time evolution, gates and operators

| Task | MPS | Loop-free network |
|:-----|:----|:------------------|
| Time evolution with TDVP | `TDVPEngine(psi0, H)`, `tdvpsweep!(engine, time_step)` | the same, single-site only |
| Applying gates | `apply(gate, psi)`, `apply(gates, psi)` (ITensorMPS) | `apply(gate, psi)`, `apply(gates, psi)` |
| Applying an operator | `apply(H, psi)` (ITensorMPS), `applyH(model, psi)` | `apply(H, psi)`, `applyH(model, psi)` |
| Sum of states | `+(psi, phi; maxdim, cutoff)` (ITensorMPS) | `+(psi, phi; maxdim, cutoff)`, `add!(psi, phi; maxdim, cutoff)` |

## Measurements

| Task | MPS | Loop-free network |
|:-----|:----|:------------------|
| Local expectation values | `measure(Float64, psi, "Sz")` | `measure(Float64, psi, "Sz")` |
| Correlation functions | `measure(psi, ["S+" => 1, "S-" => j])` | `measure(psi, ["S+" => 1, "S-" => j])` |
| Overlap | `inner(phi, psi)` (ITensorMPS) | `inner(phi, psi)` |
| Matrix element of `H` | `inner(psi', H, psi)` (ITensorMPS) | `inner(psi, H, psi)` |
| Norm | `norm(psi)` (ITensorMPS) | `norm(psi)` |
| Entanglement entropy and spectrum | `entanglement_entropy(psi, b)`, `bond_spectrum(psi, b)` | `entanglement_entropy(psi, link)`, `bond_spectrum(psi, link)` |
