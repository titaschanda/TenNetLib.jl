# Sweeps of loop-free networks

`dmrg1`, `dmrg!` and `tdvpsweep!` sweep through a loop-free network by themselves. This page
explains how they do it: the order in which the nodes are visited, how the links grow while the
noise is on, and how a TDVP sweep evolves the links backward in time. It ends with sweeps
written by hand, for when you need to change what happens inside one.

The examples use the binary tree of the tutorial
[DMRG on loop-free networks](../tutorials/lftn_dmrg.md): `psi0`, an initial network, and `H`,
its `BTTNO`; and a time step `dt`.

## The sweep path

A sweep updates the nodes in the order of a path, and then in the reverse order. The default
path, returned by [`default_sweeppath`](@ref), starts at the top node `(numlayers, 1)` of a
`BTTN`. For an `LFTN`, it starts at the central node of the graph: the node whose largest
distance to any other node is smallest (of two such nodes, the smaller one; see
[`find_eccentric_central_node`](@ref)). The path goes depth-first, finishing each branch before
the next. For a `BTTN` of 16 sites:

![Sweep path](../assets/figures/sweeppath.svg)
*The default sweep path of a `BTTN` of 16 sites.*

The numbers give the order in which the nodes are updated during the first half sweep. The
orange arrows show how the orthogonality center moves from one update to the next. After node
4, for example, the center moves back through nodes 2 and 1 to reach node 5. Nodes that the
center only passes through are not updated again, so without noise each node is updated once in
each half sweep.

## How the links grow during DMRG

Updating one node at a time cannot change the bond dimension of a link. While the noise is on,
a node other than the central node of the graph (for a `BTTN`, one of the two top nodes) is
therefore not updated on its own. Instead, the link from it toward the central node is enlarged
with new basis states, and the two nodes of that link are then updated alternately
`expand_numiter` times, the last update truncating the link back to `maxdim`. The options that
control this are described in the tutorial
[DMRG on loop-free networks](../tutorials/lftn_dmrg.md#The-sweeps-and-the-subspace-expansion).

## A TDVP sweep

A TDVP sweep evolves the tensor of every node forward in time with its effective Hamiltonian,
where DMRG replaces it by an eigenvector. Moving the orthogonality center from a node $a$ to a
neighbor $b$ splits the tensor of $a$ by a QR decomposition into an isometry $Q$, which stays at
$a$, and a bond matrix $C$ on the link, which is multiplied into the tensor of $b$. Between the
two, the bond matrix is evolved backward in time:
```math
A_a \to e^{\tau H^{(a)}_{\mathrm{eff}}/2} A_a ,
\qquad
C \to e^{-\tau K/2} C ,
```
with the half step $\tau/2$ of a half sweep. The bond Hamiltonian $K$ is the Hamiltonian
projected onto the link:

![The bond Hamiltonian K](../assets/figures/tree_bond.svg)
*The bond Hamiltonian $K$ of the link between the nodes $a$ and $b$, applied to the bond
matrix $C$. $E_a$ holds the isometry $Q$ of $a$, its conjugate, the operator tensor of $a$ and
the environments of the other links of $a$; $E_b$ is the environment of the side of $b$.*

The backward step is done only when the center moves from a node already evolved in this half
sweep to a node not yet evolved. With the default depth-first path, the center crosses each link
exactly once in this direction, so every link is evolved backward exactly once in each half
sweep. For a `BTTN` of 16 sites:

![A half sweep of TDVP](../assets/figures/tdvp_sweep.svg)
*The first half sweep of TDVP for a `BTTN` of 16 sites. The numbers give the order of the
forward steps, and the arrows the backward steps of the links, in the direction in which the
center crosses them. The other moves of the center are those of the
[sweep path](#The-sweep-path).*

The second half sweep follows the same path in reverse. A path given with the named argument
`sweeppath` must contain every node, and every node after the first must be a neighbor of an
earlier one, as in any depth-first or breadth-first order; otherwise `tdvpsweep!` raises an
error.

A user-defined environment needs nothing more than for DMRG: $K C$ is computed as
$Q^\dagger H_{\mathrm{eff}} (Q C)$ with its `product`. The built-in environments compute $K C$
directly, at a lower cost.

## Writing sweeps by hand

### One sweep at a time

`dmrg!` is a loop over
[`fullsweep!`](@ref fullsweep!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any, ::SweepData)).
Calling `fullsweep!` directly is needed only to change the path, or to vary the parameters
from sweep to sweep. Any path that contains exactly the nodes of the network can be given with
the named argument `sweeppath`:

```julia
sysenv = StateEnvs(psi0, H)
swdata = SweepData()
path = default_sweeppath(psi0)
for sweep = 1 : 15
    noiselevel = sweep <= 10 ? 1e-4 : 0.0
    fullsweep!(sysenv, eig_solver, swdata; sweeppath = path, maxdim = 64, cutoff = 1e-12,
               noise = noiselevel)
end
```

### One node at a time

A sweep without noise is a loop over
[`update_position!`](@ref update_position!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any, ::LFTNNode)),
which first moves the orthogonality center to the node, and then replaces its tensor by the
lowest eigenvector of the effective Hamiltonian there. Along the default path and back:

```julia
sysenv = StateEnvs(psi0, H)
path = default_sweeppath(psi0)

for node in path                 # first half sweep
    energy, truncerr = update_position!(sysenv, eig_solver, node;
                                        maxdim = 64, cutoff = 1e-12)
end
for node in reverse(path)        # second half sweep
    energy, truncerr = update_position!(sysenv, eig_solver, node;
                                        maxdim = 64, cutoff = 1e-12)
end
```

`update_position!` returns the energy and the largest truncation error of the moves of the
center. It truncates these moves with `maxdim` and `cutoff`; `fullsweep!` without noise
truncates them with `maxdim` only.

### Enlarging one link

[`subspace_expand!`](@ref) is the step that `fullsweep!` takes at every node while the noise is
on. It enlarges the link between the orthogonality center `node` and a neighbor `nextnode`,
padding the tensors of both nodes with random tensors whose norm, relative to the tensor, is
`noise`. Afterwards:

 - the environments of the link are out of date and must be discarded, with
   [`invalidate_env!`](@ref invalidate_env!(env::LFTNProjCouplingModel, link::LFTNLink));
 - the network has no orthogonality center, since neither tensor is an isometry anymore.
   `nextnode` is declared the center, so that the next update, at `node`, moves the center back
   by orthogonalizing only the tensor of `nextnode`, which restores the canonical form;
 - the two nodes are updated alternately. As in `fullsweep!`, the link keeps the added states
   during the first updates and is truncated back to `maxdim` by the last one.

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

### TDVP sweeps

`tdvpsweep!(engine, time_step)` runs `fullsweep!` on the `StateEnvs` of the engine, with
[`exp_solver`](@ref) and half of `time_step`: `fullsweep!` with a `time_step` is a TDVP sweep.
Called directly, it accepts a user-defined solver, and its options can change from sweep to
sweep:

```julia
sysenv = StateEnvs(psi0, H)
swdata = SweepData()
for step = 1 : 100
    fullsweep!(sysenv, exp_solver, swdata; time_step = -0.5im * dt, outputlevel = 0)
end
```

A `TDVPEngine` can be made from an existing `StateEnvs`, for example one with a user-defined
environment (see [Environments](environments.md)), to continue the calculation:

```julia
engine = TDVPEngine(sysenv)
```

The options of the solvers start with `solver_` and are passed to KrylovKit.jl; see
[Solvers](solvers.md).
