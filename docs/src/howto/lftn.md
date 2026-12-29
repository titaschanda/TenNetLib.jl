# Tasks with loop-free networks

Short recipes for loop-free networks, one task per section. They build on the tutorials
[DMRG on loop-free networks](../tutorials/lftn_dmrg.md) and
[Time evolution on loop-free networks](../tutorials/lftn_tdvp.md), and do not repeat what those
explain.

!!! info "Assumes"
    The binary tree tensor network of the tutorial
    [DMRG on loop-free networks](../tutorials/lftn_dmrg.md): `N`, the number of sites;
    `sites`, the site indices; `os`, the `OpStrings` of the Hamiltonian; `H`, the
    Hamiltonian as a `BTTNO`; `psi0`, an initial network; `params`, a `DMRGParams`; `psi`, a
    converged ground state. For time evolution, also `dt`, the time step of the tutorial
    [Time evolution on loop-free networks](../tutorials/lftn_tdvp.md).

## Running DMRG on another graph

On any other loop-free graph, only the construction of the network and of the operator
changes. [`random_lftn`](@ref) takes the structure explicitly, and [`LFTNO`](@ref) is the
operator of an `LFTN`. For example, the same chain on a fork tensor network with two arms of 16
sites (see [Fork tensor networks](../tutorials/lftn_networks.md#Fork-tensor-networks)):

```julia
graph, site_to_node = fork_graph([16, 16])
phi0 = random_lftn(sites, graph, site_to_node; linkdims = 8, qn = QN("Sz", 0))
Hf = LFTNO(os, phi0)
energy, phi = dmrg1(phi0, Hf, params)
```

The operator can also be built from the structure alone, before the network exists:

```julia
Hf = LFTNO(os, sites, graph, site_to_node)
```

A [`CouplingModel`](@ref) can be used in place of an `LFTNO` or a `BTTNO`. It applies the terms
one at a time, which can be faster when few terms cross each link; see
[Writing Hamiltonians](operators.md).

## Finding excited states

As for an MPS, the next excited state is the ground state of
$H + w \sum_k |\psi_k\rangle\langle\psi_k|$, where $|\psi_k\rangle$ are the states found
before. The `weight` $w$ must be larger than the energy difference between the state we look
for and the ground state:

```julia
energy1, psi1 = dmrg1(psi0, H, [psi], params; weight = 10.0)
overlap = inner(psi, psi1)        # close to zero
```

With QNs, the penalty states must be in the symmetry sector of `psi0`.

## Continuing a calculation with other parameters

As for an MPS, `dmrg1` starts from scratch at every call. Build the [`StateEnvs`](@ref) yourself
and call [`dmrg!`](@ref dmrg!(::StateEnvs{<:AbstractLFTNProjEnv}, ::DMRGParams)) on it as often
as you like; [`getpsi`](@ref getpsi(::StateEnvs)) returns a copy of the network:

```julia
sysenv = StateEnvs(psi0, H)
dmrg!(sysenv, params)
dmrg!(sysenv, DMRGParams(; maxdim = [64], nsweeps = [4], cutoff = 1e-12))
psi = getpsi(sysenv)
```

## Leaving a local minimum with the Global Subspace Expansion

With few states per link, the sweeps can get stuck in a local minimum, as for an MPS. The noise
of the sweeps enlarges one link at a time, with directions found at that link only.
[`krylov_extend!`](@ref krylov_extend!(::StateEnvs{<:AbstractLFTNProjEnv})), the Global
Subspace Expansion (GSE) of M. Yang and S. R. White, [Phys. Rev. B **102**, 094315
(2020)](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.102.094315), enlarges every link
at once, with the directions of the Krylov vectors $H|\psi\rangle$, $H^2|\psi\rangle$, and so
on, computed for the whole network. It does not change the state: the new basis states have
zero weight until the sweeps that follow use them. `dmrg1` never calls it by itself.

Run DMRG at a small bond dimension, expand, and run DMRG again at the final bond dimension:

```julia
sysenv = StateEnvs(psi0, H)
dmrg!(sysenv, DMRGParams(; maxdim = [16, 32], nsweeps = [5, 5], cutoff = 1e-12,
                         noise = [1e-3, 1e-5], noisedecay = 2.0,
                         disable_noise_after = [4, 4]))

# about 16 new states on each link
krylov_extend!(sysenv; extension_applyH_maxdim = 64, extension_maxdim = 16)

dmrg!(sysenv, DMRGParams(; maxdim = [64], nsweeps = [5], cutoff = 1e-12,
                         noise = [1e-5], disable_noise_after = [3]))
psi = getpsi(sysenv)
```

`extension_applyH_maxdim` is the largest bond dimension of the Krylov vectors, and
`extension_maxdim` the largest number of states added to each link. The last stage still has
noise: the expansion added about 16 states, and the links grow further to `maxdim` only by the
subspace expansion of the sweeps.

A network that is not inside a `StateEnvs` is expanded with
[`krylov_extend!(psi, H)`](@ref krylov_extend!(::AbstractLFTN, ::Any)). This prepares, for
instance, a network of small bond dimension for single-site TDVP:

```julia
phi = copy(psi)
krylov_extend!(phi, H; extension_applyH_maxdim = 64, extension_maxdim = 16)
```

!!! warning "Set extension_maxdim"
    Without it, a link can grow by up to about `extension_krylovdim * extension_applyH_maxdim`
    states, and the next sweeps can become far slower or run out of memory (see
    [Choosing the parameters](parameters.md#Global-Subspace-Expansion)).

For a `CouplingModel`, the expansion first builds an `LFTNO` from the terms, with the structure
of the state, and the environment keeps it for the next expansions; with
`extension_applyH_cache_operator = false`, it is not kept.

## Following the ground state while the Hamiltonian changes

[`updateH!`](@ref updateH!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any)) replaces the
Hamiltonian of a `StateEnvs` by one of the same form, e.g., a `BTTNO` by a `BTTNO`, and
recomputes the environments. Start each run from the ground state of the previous value; this
usually needs only a few sweeps:

```julia
# Hs: a vector of BTTNOs, one for each value of the parameter
params_follow = DMRGParams(; maxdim = [64], nsweeps = [4], cutoff = 1e-12)

sysenv = StateEnvs(psi0, Hs[1])
dmrg!(sysenv, params)                   # full DMRG for the first value
for Hp in Hs[2 : end]
    updateH!(sysenv, Hp)
    dmrg!(sysenv, params_follow)        # a few sweeps from the previous ground state
    psi = getpsi(sysenv)
    # measure psi here
end
```

## Evolving in imaginary time

A negative real time step, `time_step` $= -\beta$, makes a sweep apply $e^{-\beta H}$ and
normalize the state. Repeated sweeps converge to the lowest state, within the bond dimensions
of the network and the sector of the initial state:

```julia
engine = TDVPEngine(psi0, H)
for step = 1 : 50
    tdvpsweep!(engine, -0.1; outputlevel = 0)
end
E = getenergy(engine)
```

Like single-site DMRG without noise, it cannot enlarge the links: start from a network with the
bond dimensions you want, or call `krylov_extend!` between the steps. For ground states, DMRG
is usually faster.

## Evolving with a time-dependent Hamiltonian

[`updateH!(engine, H)`](@ref updateH!(::TDVPEngine{<:AbstractLFTNProjEnv}, ::Any)) replaces
the Hamiltonian of the engine by one of the same form and recomputes the environments. For a
Hamiltonian $H(t)$, call it before each step with $H$ at the middle of the step:

```julia
# hamiltonian(t): a function that returns the BTTNO of H(t)
engine = TDVPEngine(psi, hamiltonian(0.0))
for step = 1 : 100
    updateH!(engine, hamiltonian((step - 0.5) * dt))
    tdvpsweep!(engine, -im * dt; outputlevel = 0)
end
```

## Applying a Trotter step

[`apply`](@ref ITensors.product(::ITensor, ::AbstractLFTN)) applies a gate (an `ITensor` on any
number of sites) or a list of gates to a network, and returns a new network with the same
structure. A gate acts on the nodes on the paths between its sites, so a gate on sites that are
far apart in the tree costs more than one on sites of the same node. TDVP needs no gates (see
[Time evolution on loop-free networks](../tutorials/lftn_tdvp.md)), but a Trotter evolution can be
simpler to set up. One second-order Trotter step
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

For a gate that spans several nodes, `apply` first splits the gate by SVD, then applies
the pieces and truncates the updated links. The two steps have separate cutoffs.
`gate_cutoff` controls the split and defaults to the smaller of `cutoff` and
[`Float64_threshold()`](@ref Float64_threshold) (normally $10^{-15}$). The links use
`cutoff` and `maxdim`.

To keep weak components of the gate while still truncating the state, set
`gate_cutoff = 0.0`. Setting only `cutoff = 0.0` turns off truncation by weight in both
steps. A finite `maxdim` can still limit the result. These options apply to each gate
in a list.

## Applying a gate that changes the symmetry sector

A gate with a QN flux, such as $S^+$, moves the network to another symmetry sector. The result
is not normalized unless `normalize = true` is given:

```julia
psi_up = apply(op("S+", sites, 5), psi; normalize = true)
```

## Computing the entanglement across a link

A link is given by its two nodes. To cut the network between two nodes that are not
neighbors, for instance the node of site 5 and the node of site 12, take the first link on the
path between them, found with `nextnode_in_path`:

```julia
node = sitenode(psi, 5)
toward = nextnode_in_path(getgraph(psi), node, sitenode(psi, 12))
S = entanglement_entropy(psi, LFTNLink(node, toward))
spec = bond_spectrum(psi, LFTNLink(node, toward); by_charge = true)
```

With `by_charge = true`, each eigenvalue is labeled by the QN of the sites on the side of the
first node of the link. `entanglement_entropy(psi)` and `bond_spectrum(psi)` return a `Dict` with every
link; a link can be looked up with its nodes in either order.

## Computing the energy variance

A `BTTNO` or an `LFTNO` is applied to a network with `apply`. For a normalized state `psi`, the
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

## Inspecting a network

```julia
numsites(psi)                  # number of sites
getgraph(psi)                  # the graph
sitenode(psi, 5)               # the node of site 5
nodesites(psi, (1, 1))         # the sites on node (1, 1)
psi[(2, 1)]                    # the tensor on node (2, 1)
linkind(psi, (2, 1), (3, 1))   # the link index between two neighboring nodes
maxlinkdim(psi)                # the largest bond dimension
orthocenter(psi)               # the orthogonality center
qnnode(psi)                    # the node of the QN index
```

## Moving the orthogonality center

All tensors except the one at the orthogonality center are isometries pointing toward it.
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

The symmetry sector of a network with QNs is fixed by an extra index, tagged `"QN"`, the QN
index, on the node `qnnode(psi)`.
[`move_qnnode!`](@ref move_qnnode!(::AbstractLFTN, ::LFTNNode)) moves it to another node
without changing the state, the bond dimensions or the orthogonality center.
`+` does this by itself when the networks to be added have it on different nodes. For the
network of a `StateEnvs`, `move_qnnode!(sysenv, node)` also discards the environments that
change.

```julia
move_qnnode!(psi, (1, 1))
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

## Drawing a network

[`draw_network`](@ref draw_network(::AbstractLFTN)) draws a network, an operator or a graph.
It returns a `NetworkDrawing`, an SVG image, which Jupyter, Pluto and VS Code show when it is
the value of a cell; inside a loop or a function, show it with `display`. The REPL prints only
a one-line summary. The examples below draw a small fork network with QNs:

```julia
s = siteinds("S=1/2", 12; conserve_qns = true)
phi = random_lftn(s, fork_graph([4, 4, 4])...; linkdims = 8, qn = QN("Sz", 0))

draw_network(phi)
```

![Drawing of a network with QNs](../assets/figures/draw_fork.svg)
*`draw_network(phi)` for a fork network with QNs: the orthogonality center is red, and the
dashed red leg marked QN is the QN index.*

Each node shows its label `(ll, nn)`, each leg the number of its site, and each link its bond
dimension; with QNs, a bond dimension can be smaller than `linkdims`, since a link holds only
the sectors that the sites on its two sides can form. With QNs, an arrowhead on each link and
leg gives the direction of its index: it points away from the tensor in which the index is
`Out` (`ITensors.dir`). Here the site indices point out of their nodes, the links point away
from the orthogonality center, and the QN index points into its node `qnnode(phi)`.

The layout depends only on the graph. Moving the orthogonality center moves the red node and
changes the directions of the links on the way, while the nodes stay in place:

```julia
orthogonalize!(phi, (3, 3); cutoff = 0.0)
draw_network(phi)
```

![The same network after moving its orthogonality center](../assets/figures/draw_fork_moved.svg)
*The same network after `orthogonalize!(phi, (3, 3))`. The links on the path from `(2, 1)` to
`(3, 3)` have reversed direction, and the QN index is still on `(2, 1)`.*

### Checking a graph before building a network

A graph can be drawn before a network is built on it, to check a structure made with
`attach_node!`, `insert_node!` or `attach_chain!`:

```julia
graph, site_to_node = binary_tree_graph(8)
attach_node!(graph, site_to_node, (1, 5), (2, 2); sites = [9, 10])
attach_chain!(graph, site_to_node, (2, 1), [11, 12, 13, 14]; layer = 4)

draw_network(graph, site_to_node)
```

![Drawing of a graph made by hand](../assets/figures/draw_graph.svg)
*A binary tree of 8 sites with a new node and a new chain: no graph function makes this
graph, so it is drawn as a tree with its central node on top.*

The graphs of `binary_tree_graph`, `chain_graph`, `fork_graph` and `star_graph` are recognized,
even when they are built by hand, and drawn with the layouts of the figures in
[Building loop-free networks](../tutorials/lftn_networks.md). Any other graph is drawn as a
tree: its central node ([`find_eccentric_central_node`](@ref)) is on top, each node is one row
below its neighbor toward the top, and the sites go from left to right in increasing order as
far as the graph allows. No two links or legs cross. Another node can be put on top, and any
graph can be drawn as a tree:

```julia
draw_network(graph, site_to_node; root = (2, 1))
draw_network(fork_graph([4, 4, 4])...; layout = :tree)
```

### Operators

An `LFTNO` or a `BTTNO` is drawn with squares and double legs, and the bond dimensions of the
operator on its links:

```julia
draw_network(H)
```

![Drawing of an operator](../assets/figures/draw_bttno.svg)
*The `BTTNO` of the Heisenberg chain of 8 sites: squares for the tensors, a double leg for the
two indices of each site, and the bond dimensions of the operator on its links.*

### Large networks and files

For a large network, the labels can be left out and the drawing made smaller. `write` saves
the drawing as an SVG file:

```julia
draw_network(psi; nodelabels = false, sitelabels = false, linkdims = false, scale = 0.6)
draw_network(psi; arrows = false)          # without the directions of the indices

write("psi.svg", draw_network(psi))
```

## Fermions on a loop-free network

Fermions on a loop-free network are handled as for an MPS (see
[Fermions: the Hubbard chain](../tutorials/fermions.md)). The Hubbard chain on a binary tree
tensor network, with its own sites and Hamiltonian:

```julia
N = 32
t = 1.0
U = 4.0
sites = siteinds("Electron", N; conserve_qns = true)

os = OpStrings()
for j = 1 : N - 1
    os += -t, "Cdagup" => j, "Cup" => j + 1
    os += -t, "Cdagup" => j + 1, "Cup" => j
    os += -t, "Cdagdn" => j, "Cdn" => j + 1
    os += -t, "Cdagdn" => j + 1, "Cdn" => j
end
for j = 1 : N
    os += U, "Nupdn" => j
end

# half filling: N electrons, S^z = 0
psi0 = random_bttn(sites; linkdims = 8, qn = QN(("Nf", N, -1), ("Sz", 0)))
H = BTTNO(os, psi0)

params = DMRGParams(; maxdim = [32, 64, 128],
                    nsweeps = [5, 5, 5],
                    cutoff = 1e-12,
                    noise = [1e-3, 1e-5, 1e-7],
                    noisedecay = 2.0,
                    disable_noise_after = [4, 4, 3])
energy, psi = dmrg1(psi0, H, params)
```

In `QN(("Nf", N, -1), ("Sz", 0))`, the `-1` marks `"Nf"` as a fermionic quantum number, as in
the QNs of the `"Electron"` sites of ITensors; `("Sz", 0)` is the sector $S^z = 0$.

The strings follow the numbering of the sites, not the structure of the network. Sites 16
and 17, for example, are neighbors in the numbering and need no string between them, even
though in the tree they are connected only through the two top nodes.
