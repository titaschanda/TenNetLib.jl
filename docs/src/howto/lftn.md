# Tasks with loop-free networks

Each section shows one task.

!!! info "Assumes"
    The binary tree tensor network of the tutorial
    [DMRG on loop-free networks](../tutorials/lftn_dmrg.md): `N`, the number of sites;
    `sites`, the site indices; `H`, the Hamiltonian as a `BTTNO`; `psi0`, an initial
    network; `psi`, a converged ground state.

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
computed.

## Writing a sweep by hand

`dmrg1`, `dmrg!` and `fullsweep!` run the sweeps by themselves. Written by hand, one sweep
along the default path and back, without noise, updates one node at a time.
[`update_position!`](@ref update_position!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any, ::LFTNNode))
first moves the orthogonality center to the node:

```julia
sysenv = StateEnvs(psi0, H)
path = default_sweeppath(psi0)

for node in path                 # first half of the sweep
    energy = update_position!(sysenv, eig_solver, node; maxdim = 64, cutoff = 1e-12)
end
for node in reverse(path)        # second half
    energy = update_position!(sysenv, eig_solver, node; maxdim = 64, cutoff = 1e-12)
end
```

Here `update_position!` also truncates the moves of the center between updates, with
`maxdim` and `cutoff`; `fullsweep!` moves the center without truncation.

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
