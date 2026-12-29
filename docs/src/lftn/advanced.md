# How it works

This page explains how DMRG and TDVP of a loop-free network are built: the layers of the
algorithms, the environments of the links, the operators, and the sweeps of DMRG and TDVP. It
ends with sweeps and local updates written by hand, for when you need to change what happens
inside a calculation.

The examples use the binary tree of the tutorial [DMRG on a binary tree](tutorial_dmrg.md):
`sites` and `os`, the Heisenberg chain of 32 sites; `psi0`, an initial network; `H`, its
`BTTNO`. The time step `dt` is that of the tutorial
[time evolution on a binary tree](tutorial_tdvp.md).

## Layers of abstraction

The functions of loop-free networks form the same layers as those of an MPS, shown in the
right column of the figure in [How it works for MPS](../mps/advanced.md#Layers-of-abstraction):

 - **High-level functions**: `dmrg1`, which returns the energy and the final state, and the
   [`TDVPEngine`](@ref) for time evolution;
 - **Drivers**: [`dmrg!`](@ref dmrg!(::StateEnvs{<:AbstractLFTNProjEnv}, ::DMRGParams)), which
   runs the stages of a `DMRGParams`, and `tdvpsweep!`, which advances the engine by one time
   step;
 - **Sweeps**:
   [`fullsweep!`](@ref fullsweep!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any, ::SweepData)),
   along the [sweep path](#The-sweep-path) and back, and `krylov_extend!`, the Global Subspace
   Expansion;
 - **Local updates**:
   [`update_position!`](@ref update_position!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any, ::LFTNNode)),
   which updates one node, and [`subspace_expand!`](@ref), which enlarges one link;
 - **State and environments**: a [`StateEnvs`](@ref) of the network and a `BTTNO`, an
   `LFTNO`, a `CouplingModel` or an environment of your own.

## Environments

DMRG and TDVP update a loop-free network one node at a time. As for an MPS (see
[environments of an MPS](../mps/advanced.md#Environments)), the update needs the effective
Hamiltonian at the node. The rest of the network $\langle\psi|H|\psi\rangle$ is contracted
into environments, one for each link of the node.

Take a binary tree tensor network of 8 sites and its operator, a `BTTNO`. Both have the same
tree, with nodes `(1, 1)` to `(1, 4)` in the lowest layer and `(2, 1)`, `(2, 2)` on top. The
network $\langle\psi|H|\psi\rangle$ consists of three copies of the tree, one for
$|\psi\rangle$, one for $H$ and one for $\langle\psi|$ (drawn mirrored), joined by the legs of
the sites. Each node of the lowest layer carries two sites, hence the two vertical lines in
the figure below.

Let the orthogonality center be at the node `(2, 1)` (red in the figure). This node has three
links: to `(1, 1)`, to `(1, 2)`, and to `(2, 2)`. Cutting all three splits the network into
four parts:

![The network cut at the node (2, 1)](../assets/figures/tree_env.svg)
*The network $\langle\psi|H|\psi\rangle$ of a binary tree of 8 sites, cut at the links of the
node `(2, 1)` (red), which carries no sites and therefore has no site legs. The braces mark
the parts that form the environments $E_1$, $E_2$ and $E_3$ of its three links.*

The part behind each link, contracted into one tensor, is the environment of that link.
$E_1$ contains the node `(1, 1)` with sites 1 and 2, $E_2$ the node `(1, 2)` with sites 3 and
4, and $E_3$ the whole right half of the tree. As for an MPS, each environment has three legs:
one link each of $|\psi\rangle$, $H$ and $\langle\psi|$. An MPS tensor has two links and
therefore two environments, $L$ and $R$. A node of a binary tree has three links and three
environments.

The effective Hamiltonian at `(2, 1)` consists of $E_1$, $E_2$, $E_3$ and the tensor $W$ of
the operator on the node. The figure shows it applied to a tensor $v$, which takes the place
of the tensor of the network on `(2, 1)`:

![The effective Hamiltonian at the node (2, 1)](../assets/figures/tree_heff.svg)
*The effective Hamiltonian at the node `(2, 1)`, made of the environments $E_1$, $E_2$, $E_3$
and the operator tensor $W$, applied to the tensor $v$ that replaces the tensor of the node.
The open legs are the indices of $H_{\mathrm{eff}}\, v$; the purple lines are the links of
the operator.*

The node `(2, 1)` carries no sites, so $W$ has no site legs. At a node with sites, such as
`(1, 1)`, $W$ also has the legs of its sites, as in the MPS case.

Now let the orthogonality center move on to `(2, 2)` (red). The node `(2, 2)` again has three
links, and needs the environments behind them:

![The network cut at the node (2, 2)](../assets/figures/tree_env_move.svg)
*The same network with the orthogonality center at the node `(2, 2)` (red), cut at its links.*

The environment behind the link to `(2, 1)`, $E_3'$, covers the parts of $E_1$ and $E_2$ and
the node `(2, 1)`. It is therefore computed with one contraction, from $E_1$, $E_2$ and the
three tensors on `(2, 1)`. The subtrees below `(2, 1)` are not contracted again. The other
two environments, $E_4$ and $E_5$, were computed earlier, as the parts from which
$E_3$ was built.

In general, the environment behind a link is built when it is first needed, from the
environments further out. It is kept until a tensor in its part of the network changes.

`StateEnvs` chooses the type of environment from the form of the Hamiltonian:

| Hamiltonian | Environment |
|:------------|:------------|
| `LFTNO`, `BTTNO` | [`ProjLFTNO`](@ref) |
| `CouplingModel` | [`LFTNProjCouplingModel`](@ref) |
| with penalty states | [`LFTNProjPenalty`](@ref) around one of the above |

An environment of your own can take the place of these (see
[user-defined environments](../developer/extending.md#User-defined-environments)).

## Keeping the environments valid

The environments of a link are discarded when a tensor on its side of the network changes,
and computed again when they are next needed. The functions of TenNetLib.jl keep track of
this. Changes made to `sysenv.psi` directly are not tracked. As for an MPS, follow three rules
(see [keeping the environments valid](../mps/advanced.md#Keeping-the-environments-valid)):
 - measure a copy of the state, taken with `getpsi(sysenv)`;
 - move the orthogonality center with `move_center!(sysenv, node)`;
 - after any other change, call `move_center!` with `recalc_env = true`, which discards all
   the environments.

[`invalidate_env!(sysenv.PH, link)`](@ref invalidate_env!(::ProjLFTNO, ::LFTNLink)) discards
only the environments of one link. To change the Hamiltonian, use
[`updateH!(sysenv, H)`](@ref updateH!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any)). It
replaces the Hamiltonian and recomputes all environments. It needs a network with an
orthogonality center.

## Operators and their application

### Operators on loop-free networks

The operator of a loop-free network has one tensor on each node of the network. Each tensor
carries the two indices of every site on its node, and one link for every link of the node.
A `BTTNO` is the operator of a binary tree tensor network:

![A binary tree tensor network operator](../assets/figures/op_bttno.svg)
*A `BTTNO` on the binary tree of 8 sites.*

An `LFTNO` is the operator of a network on any loop-free graph, here a fork tensor network
with three arms of three sites:

![An operator on a fork tensor network](../assets/figures/op_fork.svg)
*An `LFTNO` on a fork tensor network with three arms of three sites.*

Both are built from an `OpStrings`. They are compressed link by link with the named arguments
`cutoff` and `maxdim`, in the same way as an MPO (see
[matrix product operators](../mps/advanced.md#Matrix-product-operators)). The structure is
taken from a network, from the sites alone for a binary tree, or from a graph given directly
(see [building networks](tutorial_networks.md)):

```julia
H = BTTNO(os, psi)    # psi: a BTTN
H = BTTNO(os, sites)  # on the tree of binary_tree_graph(length(sites))
H = LFTNO(os, psi)    # psi: an LFTN or a BTTN
H = LFTNO(os, sites, graph, site_to_node)
```

With QNs, every term of the operator of a loop-free network must conserve them, i.e., have
zero flux.

### Applying an operator to a network

The product $H|\psi\rangle$ is a network with the same structure as $|\psi\rangle$. On every
node, the tensor of the operator and the tensor of the state are contracted over the site
indices. Each pair of links, one of the state with dimension $\chi$ and one of the operator
with dimension $D$, becomes one link of dimension $\chi D$.

In the figures of this section, the state is drawn on top with its sites pointing down, the
operator below it, and each single vertical line is one site index. At a node with three links
and one site:

![The product of an operator and a network at one node](../assets/figures/op_node.svg)
*The product of an operator and a network at one node: the links of dimension $\chi$ and $D$
merge into links of dimension $\chi D$.*

The links of the product are then compressed by SVDs, to the bond dimension set by `maxdim` and
`cutoff`. For a binary tree tensor network, the operator is a `BTTNO`, and the product is
computed node by node:

![A BTTNO applied to a BTTN](../assets/figures/op_apply_bttno.svg)
*A `BTTNO` applied to a `BTTN`, node by node.*

The product is computed by
[`apply`](@ref ITensors.product(::AbstractLFTNO, ::AbstractLFTN)) of TenNetLib.jl, which
returns a new network:

```julia
psi = random_bttn(sites; linkdims = 16, qn = QN("Sz", 0))

H = BTTNO(os, psi)

Hpsi = apply(H, psi; maxdim = 64, cutoff = 1e-12)

# <psi|H|psi>, without forming H|psi>
E = real(inner(psi, H, psi))
```

`apply` multiplies the nodes one after the other, from the leaves of the tree to the top node
`(numlayers, 1)`. With `alg = "zipup"`, the default, each node is truncated by an SVD as soon
as it has been multiplied, so that the full product is never stored. With `alg = "naive"`, the
exact product is formed first and truncated afterwards. This is more accurate, but needs much
more memory: a node with $k$ links holds a tensor of size about $(\chi D)^k$.

```julia
Hpsi = apply(H, psi; alg = "naive", maxdim = 64, cutoff = 1e-12)
```

The same `apply` works on any loop-free graph, here a fork tensor network:

![An LFTNO applied to an LFTN on a fork tensor network](../assets/figures/op_apply_fork.svg)
*An `LFTNO` applied to an `LFTN` on a fork tensor network with three arms of three sites.*

The code uses a fork with two arms of 16 sites, for the 32 sites of the chain:

```julia
graph, site_to_node = fork_graph([16, 16])
psi_fork = random_lftn(sites, graph, site_to_node; linkdims = 16, qn = QN("Sz", 0))

H_fork = LFTNO(os, psi_fork)

Hpsi = apply(H_fork, psi_fork; maxdim = 64, cutoff = 1e-12)
```

### A `CouplingModel` and a loop-free network

A `CouplingModel` has no tensor network of its own.
[`applyH`](@ref applyH(::CouplingModel, ::AbstractLFTN)) computes $H|\psi\rangle$ in three
steps:
 1. it joins the terms into an `LFTNO` with the structure of the state. On each link, this
    operator has the same kinds of channels as `LFTNO(os, psi)`: the identity, a completed
    term, and the parts of the terms that cross the link;
 2. it compresses the operator as a network whose physical indices are `s'` and `s`. It first
    brings the operator to the canonical form toward the central node of the graph, then
    truncates every link by an SVD with `operator_cutoff`;
 3. it applies the operator with `apply`.

Every tensor of a term must have zero flux, as the tensors that `CouplingModel` builds have:

```julia
Hc = CouplingModel(os, sites)
Hpsi = applyH(Hc, psi; maxdim = 64, cutoff = 1e-12, operator_cutoff = 1e-12)
```

The randomized method that applies a `CouplingModel` to an MPS (see
[a `CouplingModel` and an MPS](../mps/advanced.md#A-CouplingModel-and-an-MPS)) is not used
for networks. For networks, `applyH` applies the operator built from the terms, as above.

The environment of a `CouplingModel` in a `StateEnvs` keeps the operator that `applyH`
builds, so that the Global Subspace Expansion does not build it again at every call.

### Gates

A gate is an `ITensor` on a few sites.
[`apply`](@ref ITensors.product(::ITensor, ::AbstractLFTN)) of TenNetLib.jl acts on the nodes
on the paths between the sites of the gate:

```julia
# exp(-i h dt) for the bond between sites 3 and 4
h = op("Sz", sites, 3) * op("Sz", sites, 4) +
    0.5 * op("S+", sites, 3) * op("S-", sites, 4) +
    0.5 * op("S-", sites, 3) * op("S+", sites, 4)
gate = exp(-im * dt * h)

psi = apply(gate, psi; cutoff = 1e-12)
```

A list of gates, such as a Trotter circuit, is applied in the same way (see
[applying a Trotter step](howto.md#Applying-a-Trotter-step)).

## The sweep path

A sweep updates the nodes in the order of a path, and then in the reverse order. The default
path, returned by [`default_sweeppath`](@ref), starts at the top node `(numlayers, 1)` of a
`BTTN`. For an `LFTN`, it starts at the central node of the graph, given by
[`find_eccentric_central_node`](@ref). This is the node whose largest distance to any other
node is smallest. If two nodes qualify, it is the smaller of the two. The path goes
depth-first, finishing each branch before the next. For a `BTTN` of 16 sites:

![Sweep path](../assets/figures/sweeppath.svg)
*The default sweep path of a `BTTN` of 16 sites.*

The numbers give the order in which the nodes are updated during the first half sweep. The
orange arrows show how the orthogonality center moves from one update to the next. After node
4, for example, the center moves back through nodes 2 and 1 to reach node 5. Nodes that the
center only passes through are not updated again. Without noise, each node is therefore
updated once in each half sweep.

## How the links grow during DMRG

Updating one node at a time cannot enlarge a link. While the noise is on, a node other than
the central node of the graph is therefore not updated on its own. Instead, the link from it
toward the central node is enlarged with new basis states. The two nodes of that link are then
updated alternately `expand_numiter` times, and the last update truncates the link back to
`maxdim`. For a `BTTN`, the central node is one of the two top nodes.

Four named arguments of `dmrg1`, `dmrg!` and `fullsweep!` control the expansion:
 - `expand_dim` (default `20` when the noise is on): the updates between the first and the
   last keep up to `maxdim + expand_dim` states, and the last one truncates back to `maxdim`;
 - `max_expand_dim` (default `2 * expand_dim`): at most this many states are added to the
   link. The first update after the expansion keeps up to `maxdim + max_expand_dim` states;
 - `expand_numiter` (default `4`, at least `2`): the number of alternate updates of the two
   nodes;
 - `linkwise_maxdim`: a smaller `maxdim` for some links, e.g.,
   `Dict(LFTNLink((2, 1), (3, 1)) => 16)`, used only while the noise is on (see
   [`fullsweep!`](@ref fullsweep!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any, ::SweepData))).

[Enlarging one link](#Enlarging-one-link) writes these steps by hand.

## A TDVP sweep

A TDVP sweep evolves the tensor of every node forward in time with its effective Hamiltonian,
instead of replacing it by an eigenvector as DMRG does. Moving the orthogonality center from a
node $a$ to a neighbor $b$ splits the tensor of $a$ by a QR decomposition. The isometry $Q$
stays at $a$. The bond matrix $C$ on the link is evolved backward in time, and then multiplied
into the tensor of $b$:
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
sweep to a node not yet evolved. With the default depth-first path, the center crosses each
link exactly once in this direction. Every link is therefore evolved backward exactly once in
each half sweep. For a `BTTN` of 16 sites:

![A half sweep of TDVP](../assets/figures/tdvp_sweep.svg)
*The first half sweep of TDVP for a `BTTN` of 16 sites. The numbers give the order of the
forward steps, and the arrows the backward steps of the links, in the direction in which the
center crosses them. The other moves of the center are those of the
[sweep path](#The-sweep-path).*

The second half sweep follows the same path in reverse. A path of your own can be given with
the named argument `sweeppath`. It must contain every node once, and every node after the
first must be a neighbor of an earlier one, as in any depth-first or breadth-first order.
Otherwise, `tdvpsweep!` raises an error.

An environment of your own needs nothing more than for DMRG: $K C$ is computed as
$Q^\dagger H_{\mathrm{eff}} (Q C)$ with its `product`. The built-in environments compute $K C$
directly, at a lower cost.

## Writing sweeps and local updates by hand

### One sweep at a time

`dmrg!` is a loop over
[`fullsweep!`](@ref fullsweep!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any, ::SweepData)). As
for an MPS, the second argument of `fullsweep!` is the solver of the local problems:
[`eig_solver`](@ref) for DMRG. Called directly, `fullsweep!` takes a solver of your own (see
[a solver of your own](../developer/extending.md#A-solver-of-your-own)), and its options can
change from sweep to sweep. The path is set by the named argument `sweeppath`, here as well as
in `dmrg1` and `dmrg!`. Any path that contains exactly the nodes of the network is accepted:

```julia
sysenv = StateEnvs(psi0, H)
swdata = SweepData()
path = default_sweeppath(psi0)

for sweep = 1 : 15
    noiselevel = sweep <= 10 ? 1e-4 : 0.0
    fullsweep!(sysenv, eig_solver, swdata; sweeppath = path, maxdim = 64,
               cutoff = 1e-12, noise = noiselevel)
end
```

### One node at a time

A sweep without noise is a loop over
[`update_position!`](@ref update_position!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any, ::LFTNNode)).
It first moves the orthogonality center to the node. It then replaces the tensor of the node
by the lowest eigenvector of the effective Hamiltonian there. Along the default path and back:

```julia
sysenv = StateEnvs(psi0, H)
path = default_sweeppath(psi0)

for node in path  # first half sweep
    energy, truncerr = update_position!(sysenv, eig_solver, node;
                                        maxdim = 64, cutoff = 1e-12)
end

for node in reverse(path)  # second half sweep
    energy, truncerr = update_position!(sysenv, eig_solver, node;
                                        maxdim = 64, cutoff = 1e-12)
end
```

`update_position!` returns the energy and the largest truncation error of the moves of the
center. It truncates these moves with `maxdim` and `cutoff`. `fullsweep!` without noise
truncates them with `maxdim` only.

### Enlarging one link

[`subspace_expand!`](@ref) is the step that `fullsweep!` takes at every node but the central
one while the noise is on (see
[How the links grow during DMRG](#How-the-links-grow-during-DMRG)). It enlarges the link
between the orthogonality center `node` and a neighbor `nextnode`. The tensors of both nodes
are padded with random tensors whose norm, relative to the tensor, is `noise`. Afterwards:

 - the environments of the link are out of date and must be discarded, with
   [`invalidate_env!`](@ref invalidate_env!(::ProjLFTNO, ::LFTNLink));
 - the network has no orthogonality center, since neither tensor is an isometry anymore.
   `nextnode` is declared the center. The next update, at `node`, then moves the center back
   by orthogonalizing only the tensor of `nextnode`, which restores the canonical form;
 - the two nodes are updated alternately. As in `fullsweep!`, the link keeps the added states
   during the first updates and is truncated back to `maxdim` by the last one.

```julia
node = (2, 1)
nextnode = (3, 1)  # a neighbor of node
maxadd = 16        # at most this many states are added to the link
noiselevel = 1e-4
chi = 64           # final bond dimension of the link

move_center!(sysenv, node)
subspace_expand!(sysenv.psi, node, nextnode, maxadd, noiselevel)

# the tensors on both sides of the link have changed
link = LFTNLink(node, nextnode)
invalidate_env!(sysenv.PH, link)
sysenv.psi.orthocenter = nextnode

# alternate updates of the two nodes, starting with node, as in fullsweep!
update_position!(sysenv, eig_solver, node;
                 maxdim = chi + maxadd, cutoff = 1e-12)
update_position!(sysenv, eig_solver, nextnode;
                 maxdim = chi + maxadd ÷ 2, cutoff = 1e-12)
update_position!(sysenv, eig_solver, node;
                 maxdim = chi + maxadd ÷ 2, cutoff = 1e-12)
update_position!(sysenv, eig_solver, nextnode;
                 maxdim = chi, cutoff = 1e-12)
```

### Time evolution by hand

`tdvpsweep!(engine, time_step)` runs `fullsweep!` on the `StateEnvs` of the engine, with
[`exp_solver`](@ref) and half of `time_step`. `fullsweep!` with a `time_step` is a TDVP sweep.
Called directly, it accepts a solver of your own, and its options can change from sweep to
sweep:

```julia
sysenv = StateEnvs(psi0, H)
swdata = SweepData()

for step = 1 : 100
    fullsweep!(sysenv, exp_solver, swdata; time_step = -0.5im * dt, outputlevel = 0)
end
```

A `TDVPEngine` can be made from an existing `StateEnvs`, for example one with an environment
of your own, to continue the calculation:

```julia
engine = TDVPEngine(sysenv)
```

### Options of the solvers

As for an MPS, the options of the solvers can be given at every level, from `dmrg1` and
`tdvpsweep!` down to `update_position!`. These options are `ishermitian` and those that start
with `solver_`. Most of them are passed to KrylovKit.jl (see
[the options of the built-in solvers](../start/settings.md#Options-of-the-built-in-solvers)).
