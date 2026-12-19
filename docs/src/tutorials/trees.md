# Tree tensor networks

A tree tensor network is a tensor network whose graph has no loops. Compared with an MPS, any
two sites are connected through only $O(\log N)$ tensors, so tree tensor networks capture
long-range correlations better, and systems with periodic boundary conditions cost about as
much as those with open boundaries. They are used for long-range interactions, and for 2D or
quasi-2D systems (ladders, cylinders) where an MPS is not enough.

TenNetLib.jl implements the variational search of ground and excited states (single-site DMRG
with subspace expansion) of
[Phys. Rev. B **90**, 125154 (2014)](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.90.125154)
and [SciPost Phys. Lect. Notes 8 (2019)](https://scipost.org/10.21468/SciPostPhysLectNotes.8),
on two types of networks:
 - `BTTN`: a binary tree tensor network, built automatically for any number of sites. This
   page.
 - `LFTN`: a network on **any** loop-free graph. See [Networks on any loop-free graph](graphs.md).

Both are subtypes of `AbstractLFTN`, and every function on this page works for both. All the
examples on this page can be run one after the other.

```julia
using ITensors, ITensorMPS, TenNetLib
```

## The binary tree

Each tensor of the network sits on a **node** `(ll, nn)`: `ll` is the layer, counted from the
bottom, and `nn` the position in the layer, counted from the left. The sites hang from the
nodes of the lowest layer, two per node. The two top nodes `(numlayers, 1)` and
`(numlayers, 2)` are joined by a link.

![BTTN of 16 sites](../assets/figures/bttn_16.svg)

When the number of sites is not a power of 2, some nodes of the lowest layer are removed, and
their sites hang directly from the layer above (dashed circles), so that every node keeps
three legs:

| 12 sites | 14 sites |
|:---:|:---:|
| ![BTTN of 12 sites](../assets/figures/bttn_12.svg) | ![BTTN of 14 sites](../assets/figures/bttn_14.svg) |

The graph and the node of each site are given by `binary_tree_graph`:

```julia
graph, sitenodes = binary_tree_graph(12)
sitenodes[1], sitenodes[2], sitenodes[3]   # ((2, 1), (1, 2), (1, 2))
```

## Ground state

As an example, we take $N = 16$ spins with long-range interactions decaying as $1/r^2$:

```julia
N = 16
sites = siteinds("S=1/2", N; conserve_qns = true)
os = OpStrings()
for i = 1 : N - 1, j = i + 1 : N
    os += 1.0 / (j - i)^2, "Sz" => i, "Sz" => j
    os += 0.5 / (j - i)^2, "S+" => i, "S-" => j
    os += 0.5 / (j - i)^2, "S-" => i, "S+" => j
end
```

`random_bttn` makes a random network with the bond dimension `linkdims`, in the symmetry
sector `qn`. The Hamiltonian is a `BTTNO`, a tree tensor network operator with the structure of
the network, or a `CouplingModel` (see [Hamiltonians and operators](hamiltonians.md)):

```julia
psi0 = random_bttn(sites; linkdims = 8, qn = QN("Sz", 0))
H = BTTNO(os, psi0)

params = DMRGParams(; maxdim = [16, 32, 64], nsweeps = [4, 4, 6], cutoff = 1e-14,
                    noise = [1e-3, 1e-4, 1e-5], noisedecay = 2.0,
                    disable_noise_after = [3, 3, 4])
en, psi = dmrg1(psi0, H, params; outputlevel = 0)
```

The updates are single-site. The bonds grow by **subspace expansion**, which is done only while
the noise is on: at each step, the bond toward the next node is enlarged with directions
chosen at random, with a weight set by `noise`, and the two nodes are then optimized in turn.
**A stage that raises `maxdim` needs some noise**, otherwise the bonds cannot reach the new
`maxdim` (a warning is printed). The expansion is controlled by three options:
 - `expand_dim`: dimension added on top of `maxdim` (default 20 with noise),
 - `max_expand_dim`: dimension added at the first expansion of a bond (default
   `2 * expand_dim`),
 - `expand_numiter`: number of alternate updates of the two nodes (default 4).

The `cutoff` truncates the bonds only during the subspace expansion; without noise, only
`maxdim` does.

A `CouplingModel` is used in the same way, `dmrg1(psi0, CouplingModel(os, sites), params)`,
and gives the same energy; with these long-range interactions it is much slower than the
`BTTNO`. The options are given to `dmrg1` together with the others, e.g.,
`dmrg1(psi0, H, params; expand_dim = 10, outputlevel = 0)`.

## Excited states

As for MPS, penalty states with a `weight` larger than the gap give the excited states:

```julia
en_1, psi_1 = dmrg1(psi0, H, [psi], params; weight = 10.0, outputlevel = 0)
en, en_1
abs(inner(psi, psi_1))   # ≈ 0
```

## The symmetry sector

All the tensors of a network have zero flux. The sector of the whole network is fixed by a
dummy index of dimension one, tagged `"QN"`, on one node, usually the central one (`qnnode`):

```julia
qnnode(psi)                                     # (3, 1)
only(filter(hastags("QN"), inds(psi[qnnode(psi)])))
```

The dummy index moves with the state when gates change its sector (see
[Gates and operators](apply.md)).

## Measurements

`measure` computes expectation values, as for MPS. Jordan-Wigner strings are added for
fermionic operators. The result is divided by the norm of the network.

```julia
measure(psi, "Sz", 3)                       # <Sz_3>
measure(psi, "Sz")                          # for every site
measure(psi, ["Sz" => 1, "Sz" => 16])       # <Sz_1 Sz_16>
measure(psi, ["S+" => 4, "S-" => 13])
measure(Float64, psi, ["Sz" => 1, "Sz" => 2])

# Operators as ITensors without QNs, also on a QN network
s = removeqns.(sites)
measure(psi, [op("Sx", s[2]), op("Sx", s[9])])
```

Overlaps and norms:

```julia
inner(psi, psi)      # 1.0
inner(psi, H, psi)   # ≈ en
norm(psi)
```

## Inside the network

The network can be inspected with lookup functions:

```julia
numlayers(psi)            # 4
numsites(psi)             # 16
orthocenter(psi)          # the orthogonality center
psi[(2, 1)]               # the tensor at node (2, 1)
sitenode(psi, 5)          # the node of site 5
nodesites(psi, (1, 3))    # the sites of node (1, 3): [5, 6]
getgraph(psi)             # the graph
linkind(psi, (1, 1), (2, 1))
maxlinkdim(psi)
```

`orthogonalize!` moves the orthogonality center, and `LFTN(psi)` converts a `BTTN` to an
`LFTN` with the same tensors.

## More control: `StateEnvs`, sweeps and local updates

As for MPS, `dmrg1` is the highest level of a stack of functions (see
[Layers of abstraction](../concepts/layers.md)). `StateEnvs` holds the network and the
environments of all its links, `dmrg!` runs the stages of `DMRGParams`, `fullsweep!` performs
one sweep, and `update_position!` one local update:

```julia
sysenv = StateEnvs(psi0, H)
swdata = dmrg!(sysenv, params; outputlevel = 0)
swdata.energy[end]
```

A sweep visits the nodes in the order `sweeppath` (by default `default_sweeppath(psi)`, a
depth-first path from the top node), then in the reverse order. The orthogonality center moves
along the path:

![Sweep path of a BTTN of 8 sites](../assets/figures/sweeppath.svg)

```julia
path = default_sweeppath(psi0)
sysenv = StateEnvs(psi0, H)
swdata = SweepData()
for sweep = 1 : 6
    fullsweep!(sysenv, eig_solver, swdata; sweeppath = path, maxdim = 32,
               noise = sweep <= 4 ? 1e-3 : 0.0, outputlevel = 0)
end
swdata.energy[end]
```

`update_position!` moves the orthogonality center to a node and optimizes the tensor there;
`move_center!` only moves the center (and discards the environments that are no longer valid):

```julia
energy = 0.0
for node in [path; reverse(path)]
    energy = update_position!(sysenv, eig_solver, node; maxdim = 32)
end
energy
move_center!(sysenv, (1, 1))
orthocenter(getpsi(sysenv))
```

## 2D systems

For a 2D lattice, the sites are numbered along a path through the lattice, and the binary tree
groups them in blocks. A path that keeps nearby sites close in the numbering, such as a
Hilbert curve, works best, see
[Quantum **5**, 556 (2021)](https://quantum-journal.org/papers/q-2021-09-29-556/). Here is the
Heisenberg model on a $4 \times 4$ torus, with the sites numbered row by row:

```julia
L = 4
site(x, y) = mod(y - 1, L) * L + mod(x - 1, L) + 1
os2d = OpStrings()
for x = 1 : L, y = 1 : L, (dx, dy) in ((1, 0), (0, 1))
    i, j = site(x, y), site(x + dx, y + dy)
    os2d += 1.0, "Sz" => i, "Sz" => j
    os2d += 0.5, "S+" => i, "S-" => j
    os2d += 0.5, "S-" => i, "S+" => j
end
psi0_2d = random_bttn(sites; linkdims = 8, qn = QN("Sz", 0))
en2d, psi2d = dmrg1(psi0_2d, BTTNO(os2d, psi0_2d), params; outputlevel = 0)
en2d / L^2     # energy per site
```
