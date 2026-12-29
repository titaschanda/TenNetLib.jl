# How-to guides for loop-free networks

Short recipes for loop-free networks, one task per section. They build on the tutorials
[building networks](tutorial_networks.md), [DMRG on a binary tree](tutorial_dmrg.md) and
[time evolution on a binary tree](tutorial_tdvp.md), and do not repeat what those explain. A
self-contained example, the Hubbard chain on a binary tree, closes the page.

!!! info "Assumes"
    The binary tree tensor network of the tutorial [DMRG on a binary tree](tutorial_dmrg.md):
    `N`, the number of sites; `sites`, the site indices; `os`, the `OpStrings` of the
    Hamiltonian; `H`, the Hamiltonian as a `BTTNO`; `psi0`, an initial network; `params`, a
    `DMRGParams`; `psi`, a converged ground state. For time evolution, also `dt`, the time step
    of the tutorial [time evolution on a binary tree](tutorial_tdvp.md).

## Running DMRG on another graph

On any other loop-free graph, only the construction of the network and of the operator
changes. [`random_lftn`](@ref) takes the structure explicitly, and [`LFTNO`](@ref) is the
operator of an `LFTN`. Here is the same chain on a fork tensor network with two arms of 16
sites (see [Fork tensor networks](tutorial_networks.md#Fork-tensor-networks)):

```julia
graph, site_to_node = fork_graph([16, 16])
phi0 = random_lftn(sites, graph, site_to_node; linkdims = 8, qn = QN("Sz", 0))

Hf = LFTNO(os, phi0)

energy, phi = dmrg1(phi0, Hf, params)
```

A [`CouplingModel`](@ref) can be used in place of an `LFTNO` or a `BTTNO`. It applies the terms
one at a time, which can be faster when few terms cross each link (see
[Writing Hamiltonians](../start/hamiltonians.md)).

## Finding excited states

As for an MPS, give the states found before, and a `weight` larger than the energy difference
between the state you look for and the ground state (see
[excited states](../start/parameters.md#Excited-states)):

```julia
energy1, psi1 = dmrg1(psi0, H, [psi], params; weight = 10.0)
overlap = inner(psi, psi1)  # close to zero
```

With QNs, these penalty states must be in the symmetry sector of `psi0`.

## Continuing a calculation with other parameters

As for an MPS, `dmrg1` starts from scratch at every call. Build the [`StateEnvs`](@ref)
yourself and call [`dmrg!`](@ref dmrg!(::StateEnvs{<:AbstractLFTNProjEnv}, ::DMRGParams)) on
it as often as you like. [`getpsi`](@ref getpsi(::StateEnvs)) returns a copy of the network:

```julia
sysenv = StateEnvs(psi0, H)
dmrg!(sysenv, params)

params1 = DMRGParams(; maxdim = [64], nsweeps = [4], cutoff = 1e-12)
dmrg!(sysenv, params1)

psi = getpsi(sysenv)
```

## Leaving a local minimum with the Global Subspace Expansion

With few states per link, the sweeps can get stuck in a local minimum, as for an MPS. The noise
of the sweeps enlarges one link at a time, with directions found at that link only.

The Global Subspace Expansion of M. Yang and S. R. White,
[Phys. Rev. B **102**, 094315 (2020)](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.102.094315),
enlarges every link at once. It takes the new directions from the Krylov vectors of the whole
network, and does not change the state (see
[the same task for an MPS](../mps/howto.md#Leaving-a-local-minimum-with-the-Global-Subspace-Expansion)).
[`krylov_extend!`](@ref krylov_extend!(::StateEnvs{<:AbstractLFTNProjEnv})) runs it. `dmrg1`
never calls it by itself.

Run DMRG at a small bond dimension, expand, and run DMRG again at the final bond dimension:

```julia
sysenv = StateEnvs(psi0, H)

# DMRG at a small bond dimension
params_small = DMRGParams(; maxdim = [16, 32],
                          nsweeps = [5, 5],
                          cutoff = 1e-12,
                          noise = [1e-3, 1e-5],
                          noisedecay = 2.0,
                          disable_noise_after = [4, 4])

dmrg!(sysenv, params_small)

# Global Subspace Expansion: at most about 16 new states on each link
krylov_extend!(sysenv; extension_applyH_maxdim = 64, extension_maxdim = 16)

# DMRG at the final bond dimension
params_final = DMRGParams(; maxdim = [64],
                          nsweeps = [5],
                          cutoff = 1e-12,
                          noise = [1e-5],
                          disable_noise_after = [3])

dmrg!(sysenv, params_final)

psi = getpsi(sysenv)
```

The last stage still has noise. The expansion added at most about 16 states to each link, and
the links grow further, up to `maxdim`, only by the subspace expansion of the sweeps.

!!! warning "Set extension_maxdim"
    Without it, a link can grow by up to about `extension_krylovdim` times
    `extension_applyH_maxdim` states, and the next sweeps can become far slower or run out of
    memory (see [Choosing the parameters](../start/parameters.md#Global-Subspace-Expansion)).

A network that is not inside a `StateEnvs` is expanded with
[`krylov_extend!(psi, H)`](@ref krylov_extend!(::AbstractLFTN, ::Any)). This prepares, for
instance, a network of small bond dimension for single-site TDVP:

```julia
phi = copy(psi)
krylov_extend!(phi, H; extension_applyH_maxdim = 64, extension_maxdim = 16)
```

With a `CouplingModel`, the expansion builds an operator from the terms. The environment of a
`StateEnvs` keeps this operator for the next expansions (see
[a `CouplingModel` and a loop-free network](advanced.md#A-CouplingModel-and-a-loop-free-network)).
With `extension_applyH_cache_operator = false`, it is not kept. `krylov_extend!(psi, H)` with
a `CouplingModel` has no environment, so it builds the operator at every call.

## Following the ground state while the Hamiltonian changes

To follow the ground state through a range of a parameter of the Hamiltonian, start each run
from the ground state of the previous value. This usually needs only a few sweeps.
[`updateH!`](@ref updateH!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any)) replaces the
Hamiltonian of a `StateEnvs` by one of the same form, e.g., a `BTTNO` by a `BTTNO`, and
recomputes the environments:

```julia
# Hs: a vector of BTTNOs, one for each value of the parameter
sysenv = StateEnvs(psi0, Hs[1])
dmrg!(sysenv, params)  # full DMRG for the first value

params_follow = DMRGParams(; maxdim = [64], nsweeps = [4], cutoff = 1e-12)
for Hp in Hs[2 : end]
    updateH!(sysenv, Hp)
    dmrg!(sysenv, params_follow)  # a few sweeps from the previous ground state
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

Like single-site DMRG without noise, the TDVP sweeps cannot enlarge the links. Start from a
network with the bond dimensions you want, or call `krylov_extend!` between the steps. For
ground states, DMRG is usually faster.

## Evolving with a time-dependent Hamiltonian

[`updateH!(engine, H)`](@ref updateH!(::TDVPEngine{<:AbstractLFTNProjEnv}, ::Any)) replaces
the Hamiltonian of the engine by one of the same form and recomputes the environments. For a
Hamiltonian $H(t)$, call it before each step with $H$ at the middle of the step:

```julia
# hamiltonian(t): a function that returns the BTTNO of H(t)
H0 = hamiltonian(0.0)
engine = TDVPEngine(psi, H0)
for step = 1 : 100
    t = (step - 0.5) * dt
    Ht = hamiltonian(t)
    updateH!(engine, Ht)
    tdvpsweep!(engine, -im * dt; outputlevel = 0)
end
```

## Applying a Trotter step

A Trotter step applies $e^{-i H \delta t}$ to the network as a product of small gates. TDVP
needs no gates (see [time evolution on a binary tree](tutorial_tdvp.md)), but a Trotter
evolution can be simpler to set up. One second-order Trotter step of the Heisenberg chain is
made of the two-site gates $e^{-i h_j \delta t / 2}$, applied forward and then backward, with
```math
h_j = \vec{S}_j \cdot \vec{S}_{j+1}
    = S^z_j S^z_{j+1} + \tfrac{1}{2} \left( S^+_j S^-_{j+1} + S^-_j S^+_{j+1} \right) .
```
The gates are built with `op` and `exp` of ITensors:

```julia
gates = ITensor[]
for j = 1 : N - 1
    hj = op("Sz", sites, j) * op("Sz", sites, j + 1) +
         0.5 * op("S+", sites, j) * op("S-", sites, j + 1) +
         0.5 * op("S-", sites, j) * op("S+", sites, j + 1)
    gate = exp(-0.5im * dt * hj)
    push!(gates, gate)
end

append!(gates, reverse(gates))  # forward and backward: second order

psi_t = apply(gates, psi; maxdim = 64, cutoff = 1e-12)
```

[`apply`](@ref ITensors.product(::ITensor, ::AbstractLFTN)) applies a gate or a list of gates
to a network, and returns a new network with the same structure. A gate is an `ITensor` on any
number of sites. It acts on the nodes on the paths between its sites. A gate on sites that are
far apart in the tree therefore costs more than one on sites of the same node.

A gate that spans several nodes is applied in two steps, each with its own cutoff:
 1. the gate is split by SVDs into one piece for each node. These SVDs are truncated with
    `gate_cutoff`, which defaults to the smaller of `cutoff` and
    [`Float64_threshold()`](@ref Float64_threshold) (normally $10^{-15}$);
 2. each node is multiplied by its piece, and the updated links are truncated with `cutoff`
    and `maxdim`.

To keep weak components of the gate while still truncating the state, set
`gate_cutoff = 0.0`. With `cutoff = 0.0` alone, neither step truncates by weight, and only
`maxdim` limits the result. These options apply to each gate in a list.

## Computing the entanglement across a link

To cut the network between two nodes that are not neighbors, take the first link on the path
between them, found with `nextnode_in_path`. Here the two nodes are those of sites 5 and 12:

```julia
graph = getgraph(psi)
node = sitenode(psi, 5)
target = sitenode(psi, 12)
toward = nextnode_in_path(graph, node, target)
link = LFTNLink(node, toward)

S = entanglement_entropy(psi, link)
spec = bond_spectrum(psi, link; by_charge = true)
```

With `by_charge = true`, each eigenvalue is labeled by the QN of the sites on the side of the
first node of the link. `entanglement_entropy(psi)` and `bond_spectrum(psi)` return a `Dict`
with every link. A link can be looked up in it with its nodes in either order. With
`by_charge = true`, the labels in this `Dict` are those of the side of the smaller node.

## Computing the energy variance

The energy variance $\langle H^2\rangle - \langle H\rangle^2$ vanishes for an eigenstate. For
a normalized state `psi` and a Hermitian $H$,
$\langle\psi|H^2|\psi\rangle = \| H|\psi\rangle \|^2$, so the variance needs only
$H|\psi\rangle$. `apply` computes it for a `BTTNO` or an `LFTNO`:

```julia
E = real(inner(psi, H, psi))
Hpsi = apply(H, psi; maxdim = 256, cutoff = 1e-12)
variance = norm(Hpsi)^2 - E^2
```

For a more accurate product, `alg = "naive"` forms the exact product before truncating it, at
a much larger cost in memory (see
[applying an operator to a network](advanced.md#Applying-an-operator-to-a-network)). For a
`CouplingModel`, [`applyH`](@ref applyH(::CouplingModel, ::AbstractLFTN)) returns
$H|\psi\rangle$ directly from the terms:

```julia
Hc = CouplingModel(os, sites)
Hpsi = applyH(Hc, psi; maxdim = 256, cutoff = 1e-12)
```

## Inspecting a network

These functions return the parts and the properties of a network:

```julia
numsites(psi)                 # number of sites
getgraph(psi)                 # the graph
sitenode(psi, 5)              # the node of site 5
nodesites(psi, (1, 1))        # the sites on node (1, 1)
psi[(2, 1)]                   # the tensor on node (2, 1)
linkind(psi, (2, 1), (3, 1))  # the link index between two neighboring nodes
maxlinkdim(psi)               # the largest bond dimension
orthocenter(psi)              # the orthogonality center
qnnode(psi)                   # the node of the QN index
```

## Moving the orthogonality center

[`orthogonalize!`](@ref ITensorMPS.orthogonalize!(::AbstractLFTN, ::LFTNNode)) moves the
orthogonality center to another node. With `cutoff = 0.0`, it does not truncate. All tensors
except the one at the center are then isometries pointing toward it, so the norm of the
network is the norm of the tensor at the center:

```julia
orthogonalize!(psi, (1, 3); cutoff = 0.0)  # move the center to the node (1, 3)
nrm = norm(psi)
normalize!(psi)
```

For the network held by a `StateEnvs`, use `move_center!` instead (see
[keeping the environments valid](advanced.md#Keeping-the-environments-valid)).

## Moving the index that fixes the symmetry sector

The QN index is the extra index that fixes the symmetry sector of a network with QNs (see
[Random networks](tutorial_networks.md#Random-networks)).
[`move_qnnode!`](@ref move_qnnode!(::AbstractLFTN, ::LFTNNode)) moves it to another node,
without changing the state, the bond dimensions or the orthogonality center:

```julia
move_qnnode!(psi, (1, 1))
```

[Adding networks](#Adding-networks) with `+` does this by itself when the networks have the QN
index on different nodes. For the network of a `StateEnvs`, `move_qnnode!(sysenv, node)` also
discards the environments that change.

## Adding networks

Networks with the same graph, the same sites on each node and the same symmetry sector can be
added, subtracted and multiplied by numbers. The tensors are joined into block-diagonal
tensors, which is exact. Every link is then truncated with `maxdim` and `cutoff`. The sum is
not normalized. Here `psi1` is the excited state of
[Finding excited states](#Finding-excited-states):

```julia
phi = psi + psi1                                       # cutoff = Float64_threshold()
phi = +(psi, 0.5 * psi1; maxdim = 64, cutoff = 1e-12)  # truncated
phi = -(psi, psi1; maxdim = 64, cutoff = 1e-12)
add!(phi, psi1; maxdim = 64, cutoff = 1e-12)           # in place: phi = phi + psi1
normalize!(phi)
```

Without truncation, a link of the sum can have up to the sum of the bond dimensions of the
terms. Networks in different sectors raise an error.

## Drawing a network

[`draw_network`](@ref draw_network(::AbstractLFTN)) returns a `NetworkDrawing`, an SVG image.
Jupyter, Pluto and VS Code show it when it is the value of a cell. Inside a loop or a
function, show it with `display`. The REPL prints only a one-line summary. The examples below
draw a small fork network with QNs:

```julia
s = siteinds("S=1/2", 12; conserve_qns = true)

graph_fork, site_to_node_fork = fork_graph([4, 4, 4])
phi = random_lftn(s, graph_fork, site_to_node_fork; linkdims = 8, qn = QN("Sz", 0))

draw_network(phi)
```

![Drawing of a network with QNs](../assets/figures/draw_fork.svg)
*`draw_network(phi)` for a fork network with QNs: the orthogonality center is red, and the
dashed red leg marked QN is the QN index.*

Each node shows its label `(ll, nn)`, each leg the number of its site, and each link its bond
dimension. A bond dimension can be smaller than `linkdims`: a link has fewer states if the
sites on one side of it form fewer. With QNs:
 - a link holds only the sectors that the sites on its two sides can form, so its bond
   dimension can be smaller still;
 - an arrowhead on each link and leg gives the direction of its index. It points away from
   the tensor in which the index is `Out` (`ITensors.dir`). Here the site indices point out
   of their nodes, the links point away from the orthogonality center, and the QN index
   points into its node `qnnode(phi)`.

The layout depends only on the graph. Moving the orthogonality center makes another node red,
and changes the directions of the links on the way. The nodes stay in place:

```julia
orthogonalize!(phi, (3, 3); cutoff = 0.0)
draw_network(phi)
```

![The same network after moving its orthogonality center](../assets/figures/draw_fork_moved.svg)
*The same network after `orthogonalize!(phi, (3, 3))`. The links on the path from `(2, 1)` to
`(3, 3)` have reversed direction, and the QN index is still on `(2, 1)`.*

### Checking a graph before building a network

A graph can be drawn before a network is built on it, to check a structure made with
`attach_node!`, `insert_node!` or `attach_chain!`. The code below draws the graph of
[Adding nodes](tutorial_networks.md#Adding-nodes). The figure of that section shows the
result:

```julia
graph, site_to_node = binary_tree_graph(8)
attach_node!(graph, site_to_node, (1, 5), (2, 2); sites = [9, 10])
attach_chain!(graph, site_to_node, (2, 1), [11, 12, 13, 14]; layer = 4)

draw_network(graph, site_to_node)
```

The graphs of `binary_tree_graph`, `chain_graph`, `fork_graph` and `star_graph` are
recognized, even when they are built by hand. They are drawn with the layouts of the figures
in [building networks](tutorial_networks.md). Any other graph is drawn as a tree:
 - its central node ([`find_eccentric_central_node`](@ref)) is on top;
 - each node is one row below its neighbor toward the top;
 - the sites go from left to right in increasing order, as far as the graph allows;
 - no two links or legs cross.

With `root`, another node is put on top of the tree layout. With `layout = :tree`, any graph
is drawn as a tree:

```julia
draw_network(graph, site_to_node; root = (2, 1))
draw_network(graph_fork, site_to_node_fork; layout = :tree)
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
draw_network(psi; nodelabels = false, sitelabels = false, linkdims = false,
             scale = 0.6)
draw_network(psi; arrows = false)  # without the directions of the indices

drawing = draw_network(psi)
write("psi.svg", drawing)
```

## Example: the Hubbard chain on a binary tree

This example computes the ground state of the Hubbard chain
```math
H = -t \sum_{j=1}^{N-1} \sum_{\sigma = \uparrow, \downarrow}
    \left(c^\dagger_{j\sigma} c_{j+1,\sigma} + c^\dagger_{j+1,\sigma} c_{j\sigma}\right)
    + U \sum_{j=1}^{N} n_{j\uparrow} n_{j\downarrow}
```
on a binary tree tensor network, at half filling and $S^z = 0$, with $t = 1$ and $U = 4$.
Fermions on a loop-free network are handled as for an MPS (see
[fermions in the Hubbard chain](../mps/tutorial_fermions.md)).

```julia
using ITensors, ITensorMPS, TenNetLib

let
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
    psi0 = random_bttn(sites; linkdims = 32, qn = QN(("Nf", N, -1), ("Sz", 0)))

    H = BTTNO(os, psi0)

    params = DMRGParams(; maxdim = [32, 64, 128],
                        nsweeps = [5, 5, 5],
                        cutoff = 1e-12,
                        noise = [1e-3, 1e-5, 1e-7],
                        noisedecay = 2.0,
                        disable_noise_after = [4, 4, 3])

    energy, psi = dmrg1(psi0, H, params)
end
```

In `QN(("Nf", N, -1), ("Sz", 0))`, the `-1` marks `"Nf"` as a fermionic quantum number, as in
the QNs of the `"Electron"` sites of ITensors. `("Sz", 0)` is the sector $S^z = 0$. With these
QNs, a small `linkdims` often gives a node without sites whose links all have dimension 1.
The sweeps cannot enlarge such links (see
[the initial state](tutorial_dmrg.md#The-initial-state) of the DMRG tutorial).
`linkdims = 32` makes this less likely.

The Jordan-Wigner strings follow the numbering of the sites, not the structure of the network.
Sites 16 and 17, for example, are neighbors in the numbering and need no string between them,
even though in the tree they are connected only through the two top nodes.
