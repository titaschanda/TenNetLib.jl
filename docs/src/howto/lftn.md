# Tasks with loop-free networks

Each section shows one task.

!!! info "Assumes"
    The binary tree tensor network of the tutorial
    [DMRG on loop-free networks](../tutorials/lftn_dmrg.md): `N`, the number of sites;
    `sites`, the site indices; `os`, the `OpStrings` of the Hamiltonian; `params`, the
    `DMRGParams`; `H`, the Hamiltonian as a `BTTNO`; `psi0`, an initial network; `psi`, a
    converged ground state; `psi1`, the first excited state.

## Inspecting a network

```julia
numsites(psi)                  # number of sites
getgraph(psi)                  # the graph
sitenode(psi, 5)               # the node of site 5
nodesites(psi, (1, 1))         # the sites on node (1, 1)
psi[(2, 1)]                    # the tensor on node (2, 1)
linkind(psi, (2, 1), (3, 1))   # the link index between two neighboring nodes
maxlinkdim(psi)                # the largest link dimension
orthocenter(psi)               # the orthogonality center
qnnode(psi)                    # the node of the index that fixes the QN sector
```

## Moving the orthogonality center

All tensors except the one at the orthogonality center are isometries pointing towards it.
[`orthogonalize!`](@ref ITensorMPS.orthogonalize!(::AbstractLFTN, ::LFTNNode)) moves the
center to another node; with `cutoff = 0.0`, it does not truncate. The norm of the network is
then the norm of the tensor at the center. For the network held by a `StateEnvs`, use
`move_center!` instead (see [Environments](../advanced/environments.md)).

```julia
orthogonalize!(psi, (1, 3); cutoff = 0.0)    # move the center to the node (1, 3)
nrm = norm(psi)
normalize!(psi)
```

## Moving the index that fixes the symmetry sector

The sector of a network with QNs is fixed by an extra index, tagged `"QN"`, on the node
`qnnode(psi)`. [`move_qnnode!`](@ref move_qnnode!(::AbstractLFTN, ::LFTNNode)) moves it to
another node without changing the state, the bond dimensions or the orthogonality center.
`+` does this by itself when the networks to be added have it on different nodes. For the
network of a `StateEnvs`, `move_qnnode!(sysenv, node)` also discards the environments that
change.

```julia
move_qnnode!(psi, (1, 1))
```

## Applying a Trotter step

[`apply`](@ref ITensors.product(::ITensor, ::AbstractLFTN)) applies a gate, an `ITensor` on any
number of sites, or a list of gates to a network, and returns a new network with the same
structure. The gate acts on the nodes on the paths between its sites; moving the orthogonality
center there also changes the tensors on its way. One second-order Trotter step
$e^{-i H \delta t}$ of the Heisenberg chain is made of the two-site gates
$e^{-i h_j \delta t / 2}$, with
```math
h_j = \vec{S}_j \cdot \vec{S}_{j+1}
    = S^z_j S^z_{j+1} + \tfrac{1}{2} \left( S^+_j S^-_{j+1} + S^-_j S^+_{j+1} \right) .
```
The gates are built with `op` and `exp` of ITensors:

```julia
dt = 0.05
gates = ITensor[]
for j = 1 : N - 1
    hj = op("Sz", sites, j) * op("Sz", sites, j + 1) +
         0.5 * op("S+", sites, j) * op("S-", sites, j + 1) +
         0.5 * op("S-", sites, j) * op("S+", sites, j + 1)
    push!(gates, exp(-0.5im * dt * hj))
end
append!(gates, reverse(gates))    # forward and backward: second order

psi_t = apply(gates, psi; maxdim = 64, cutoff = 1e-12)
```

## Applying a gate that changes the symmetry sector

A gate with a QN flux, such as $S^+$, moves the network to another symmetry sector. The result
is not normalized unless `normalize = true` is given:

```julia
psi_up = apply(op("S+", sites, 5), psi; normalize = true)
```

## Computing the energy variance

A `BTTNO` or an `LFTNO` is applied with `apply` as well. For a normalized state `psi`, the
energy variance $\langle H^2\rangle - \langle H\rangle^2$, which vanishes for an eigenstate,
follows from $\| H|\psi\rangle \|^2 = \langle\psi|H^2|\psi\rangle$ for a Hermitian $H$:

```julia
E = real(inner(psi, H, psi))
Hpsi = apply(H, psi; maxdim = 256, cutoff = 1e-12)
variance = norm(Hpsi)^2 - E^2
```

By default (`alg = "zipup"`), `apply` truncates each node as soon as it has been multiplied.
With `alg = "naive"`, it forms the exact product first and truncates afterwards, which is more
accurate but needs much more memory:

```julia
Hpsi = apply(H, psi; alg = "naive", maxdim = 256, cutoff = 1e-12)
```

[Operators and their application](../advanced/operators.md) explains how the product is
computed. For a `CouplingModel`, [`applyH`](@ref applyH(::CouplingModel, ::AbstractLFTN))
returns $H|\psi\rangle$ directly from the terms:

```julia
Hpsi = applyH(CouplingModel(os, sites), psi; maxdim = 256, cutoff = 1e-12)
```

## Adding networks

Networks with the same graph, the same sites on each node and the same symmetry sector can be
added, subtracted and multiplied by numbers. The tensors are joined into block-diagonal tensors,
which is exact, and every link is then truncated with `maxdim` and `cutoff`. The sum is not
normalized:

```julia
phi = psi + psi1                                       # cutoff = Float64_threshold()
phi = +(psi, 0.5 * psi1; maxdim = 64, cutoff = 1e-12)  # truncated
phi = -(psi, psi1; maxdim = 64, cutoff = 1e-12)
add!(phi, psi1; maxdim = 64, cutoff = 1e-12)           # in place: phi = phi + psi1
normalize!(phi)
```

Without truncation, the bond dimensions of the sum are the sums of those of the terms.
Networks in different sectors raise an error.

## Computing the entanglement across a link

A link is given by its two nodes. To cut the chain between the groups of sites of two nodes,
for instance between the node of site 5 and the node of site 12, take the first link on the
path between them, found with `nextnode_in_path`:

```julia
node = sitenode(psi, 5)
toward = nextnode_in_path(getgraph(psi), node, sitenode(psi, 12))
S = entropy(psi, LFTNLink(node, toward))
spec = bond_spectrum(psi, LFTNLink(node, toward); by_charge = true)
```

With `by_charge = true`, each eigenvalue is labelled by the QN of the sites on the side of the
first node of the link.

## Changing the Hamiltonian

[`updateH!`](@ref updateH!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any)) replaces the
Hamiltonian of a `StateEnvs` by one of the same form, e.g., a `BTTNO` by a `BTTNO`, and
recomputes the environments. To follow the ground state while a parameter of the Hamiltonian
changes, each DMRG run then starts from the ground state of the previous parameter, which
usually needs only a few sweeps:

```julia
# Hs: a vector of BTTNOs, one for each value of the parameter
params_follow = DMRGParams(; maxdim = [64], nsweeps = [4], cutoff = 1e-12)

sysenv = StateEnvs(psi0, Hs[1])
dmrg!(sysenv, params)                   # full DMRG for the first value
for Hp in Hs[2 : end]
    updateH!(sysenv, Hp)
    dmrg!(sysenv, params_follow)        # a few sweeps from the previous ground state
    # measure getpsi(sysenv) here
end
```

## Evolving in time

[`TDVPEngine`](@ref TDVPEngine(::AbstractLFTN, ::Any)) and
[`tdvpsweep!`](@ref tdvpsweep!(::TDVPEngine{<:AbstractLFTNProjEnv}, ::Union{Float64, ComplexF64}))
evolve a network with single-site TDVP, as for an MPS. A sweep applies $e^{\tau H}$, where
$\tau$ is `time_step`, so real time needs `-im * dt`. Here the state after $S^+$ acts on the
middle site of the ground state:

```julia
phi0 = apply(op("S+", sites, N ÷ 2), psi; normalize = true)
engine = TDVPEngine(phi0, H)
dt = 0.05
for step = 1 : 100
    tdvpsweep!(engine, -im * dt)
    # enlarge the links every 10 steps, by at most 8 states each
    step % 10 == 0 && krylov_extend!(engine; extension_applyH_maxdim = 128,
                                     extension_maxdim = 8)
    sz = measure(Float64, getpsi(engine), "Sz")
end
```

Single-site TDVP does not change the bond dimensions: without `krylov_extend!`, the state
keeps those of `phi0`. Only `nsite = 1` is available for loop-free networks, and `getentropy`
raises an error; use `entropy(getpsi(engine), link)`.

## Writing a sweep by hand

`dmrg1`, `dmrg!` and `fullsweep!` run the sweeps by themselves. Written by hand, one sweep
along the default path and back, without noise, updates one node at a time.
[`update_position!`](@ref update_position!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any, ::LFTNNode))
first moves the orthogonality center to the node:

```julia
sysenv = StateEnvs(psi0, H)
path = default_sweeppath(psi0)

for node in path                 # first half of the sweep
    energy, truncerr = update_position!(sysenv, eig_solver, node;
                                        maxdim = 64, cutoff = 1e-12)
end
for node in reverse(path)        # second half
    energy, truncerr = update_position!(sysenv, eig_solver, node;
                                        maxdim = 64, cutoff = 1e-12)
end
```

Here `update_position!` also truncates the moves of the center between updates, with
`maxdim` and `cutoff`, and returns the largest truncation error of these moves with the
energy; `fullsweep!` moves the center without truncation.

## Enlarging one link

Updates of single nodes do not change the bond dimension of the links.
[`subspace_expand!`](@ref) enlarges the link between the orthogonality center `node` and a
neighbor `nextnode`: it adds to the link new basis states, padding the tensors of both nodes
with random tensors whose norm, relative to the tensor, is `noise`. Afterwards,
 - the environments of the link are out of date and must be discarded;
 - the network has no orthogonality center, since neither tensor is an isometry any more.
   `nextnode` is declared the center, so that the next update, at `node`, moves the center back
   by orthogonalizing only the tensor of `nextnode`, which restores the canonical form;
 - the two nodes are updated alternately. As in
   `fullsweep!`, the link keeps the added states during the first updates and is truncated
   back to `maxdim` by the last one.

This is what [`fullsweep!`](@ref fullsweep!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any, ::SweepData))
does at every node while the noise is on, so that `dmrg1` and `dmrg!` need no such code.
Written by hand, with the `StateEnvs` `sysenv` of the previous section:

```julia
node = (2, 1)
nextnode = (3, 1)                 # a neighbor of node
maxadd = 16                       # at most this many states are added to the link
noiselevel = 1e-4
chi = 64                          # final bond dimension of the link

move_center!(sysenv, node)
subspace_expand!(sysenv.psi, node, nextnode, maxadd, noiselevel)

# the tensors on both sides of the link have changed
invalidate_env!(sysenv.PH, LFTNLink(node, nextnode))
sysenv.psi.orthocenter = nextnode

# alternate updates of the two nodes, starting with node, as in fullsweep!
update_position!(sysenv, eig_solver, node; maxdim = chi + maxadd, cutoff = 1e-12)
update_position!(sysenv, eig_solver, nextnode; maxdim = chi + maxadd ÷ 2, cutoff = 1e-12)
update_position!(sysenv, eig_solver, node; maxdim = chi + maxadd ÷ 2, cutoff = 1e-12)
update_position!(sysenv, eig_solver, nextnode; maxdim = chi, cutoff = 1e-12)
```

## Enlarging every link at once

[`krylov_extend!`](@ref krylov_extend!(::StateEnvs{<:AbstractLFTNProjEnv})), the Global
Subspace Expansion, enlarges all the links in one call with the directions of the Krylov
vectors $H|\psi\rangle$, $H^2|\psi\rangle$ and so on, without changing the state. Neither
`dmrg1` nor `dmrg!` calls it: call it between two DMRG stages (see
[DMRG on loop-free networks](../tutorials/lftn_dmrg.md#Global-Subspace-Expansion)), or between
TDVP sweeps. It acts on a `StateEnvs`, or on a network alone with a Hamiltonian:

```julia
krylov_extend!(sysenv; extension_applyH_maxdim = 64, extension_maxdim = 16)

phi = copy(psi)
krylov_extend!(phi, H; extension_applyH_maxdim = 64, extension_maxdim = 16)
```

!!! warning "Set extension_maxdim"
    Without `extension_maxdim`, a link can grow by up to about
    `extension_krylovdim * extension_applyH_maxdim` states. In a binary tree, the cost of an
    update grows as $m^4$ with the bond dimension $m$: the next sweeps can become far slower
    or run out of memory.

For a `CouplingModel`, the expansion first joins the terms into an operator network, which
the environment of the `StateEnvs` keeps for the next expansions. With
`extension_applyH_cache_operator = false`, it is not kept.
