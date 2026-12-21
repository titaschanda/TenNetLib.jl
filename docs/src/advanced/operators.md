# Operators and their application

The algorithms of TenNetLib.jl need the Hamiltonian, or any other operator, as a tensor
network with the same structure as the state:

| State | Operator | Built by |
|:------|:---------|:---------|
| `MPS` | `MPO` | [`MPO(os, sites)`](@ref ITensorMPS.MPO(::OpStrings{Float64}, ::Vector{Index{Int}})) |
| [`BTTN`](@ref) | [`BTTNO`](@ref) | [`BTTNO(os, psi)`](@ref BTTNO) |
| [`LFTN`](@ref) | [`LFTNO`](@ref) | [`LFTNO(os, psi)`](@ref LFTNO) or [`LFTNO(os, sites, graph, site_to_node)`](@ref LFTNO) |

All of them are built from the same [`OpStrings`](../base/opstrings.md). A
[`CouplingModel`](@ref), which keeps the terms of the Hamiltonian apart instead, is described
in [Writing Hamiltonians](../howto/operators.md).

The examples on this page use the Heisenberg chain of 16 sites,
```math
H = \sum_{j=1}^{N-1} \vec{S}_j \cdot \vec{S}_{j+1}
  = \sum_{j=1}^{N-1} \left[ S^z_j S^z_{j+1} + \tfrac{1}{2} \left( S^+_j S^-_{j+1} + S^-_j S^+_{j+1} \right) \right] :
```

```julia
N = 16
sites = siteinds("S=1/2", N; conserve_qns = true)

os = OpStrings()
for j = 1 : N - 1
    os += 1.0, "Sz" => j, "Sz" => j + 1
    os += 0.5, "S+" => j, "S-" => j + 1
    os += 0.5, "S-" => j, "S+" => j + 1
end
```

## Matrix product operators

A matrix product operator (MPO) has one tensor on each site. Each tensor carries the two
indices of its site, the incoming and the outgoing one (drawn as a double leg), and is joined
to its neighbors by the links of the operator:

![A matrix product operator](../assets/figures/op_mpo_alone.svg)
*A matrix product operator. The double lines are the pairs of site indices; the links have dimension $D$.*

The dimension $D$ of a link depends on the number of terms that cross it. When the MPO is
built, the coefficients of these terms are arranged in a matrix for each link, and the matrix
is compressed by an SVD; singular values that are numerically zero are dropped. `cutoff` and
`maxdim` compress the MPO further, at the price of an approximate operator:

```julia
H = MPO(os, sites)
H = MPO(os, sites; cutoff = 1e-12)
```

The result is equivalent to `MPO(::OpSum, sites)` of ITensorMPS, and works with all the
functions of ITensorMPS.

## Operators on loop-free networks

The operator of a loop-free network has one tensor on each node of the network. Each tensor
carries the two indices of every site on its node, and one link for every link of the node.
A `BTTNO` is the operator of a binary tree tensor network:

![A binary tree tensor network operator](../assets/figures/op_bttno.svg)
*A `BTTNO` on the binary tree of 8 sites.*

and an `LFTNO` the operator of a network on any loop-free graph, here a fork tensor network with
three arms of three sites:

![An operator on a fork tensor network](../assets/figures/op_fork.svg)
*An `LFTNO` on a fork tensor network with three arms of three sites.*

They are compressed in the same way as an MPO, link by link, with the named arguments
`cutoff` and `maxdim`. The structure is taken from a network, from the sites alone for a
binary tree, or given directly by a graph (see
[Building loop-free networks](../tutorials/lftn_networks.md)):

```julia
H = BTTNO(os, psi)          # psi: a BTTN
H = BTTNO(os, sites)        # on the tree of binary_tree_graph(length(sites))
H = LFTNO(os, psi)          # psi: an LFTN or a BTTN
H = LFTNO(os, sites, graph, site_to_node)
```

With QNs, every term of the operator of a loop-free network must conserve them, i.e., have zero
flux. The terms of an MPO must all have the same flux.

## Applying an operator to a state

The product $H|\psi\rangle$ is a tensor network with the same structure as $|\psi\rangle$. On
every site, or on every node, the tensor of the operator and the tensor of the state are
contracted over the site indices. Each pair of links, one of the state with dimension $\chi$
and one of the operator with dimension $D$, becomes one link of dimension $\chi D$. In the
figures of this section, the state is drawn on top with its sites pointing down, the operator
below it, and each single vertical line is one site index. At a node with three links and one
site:

![The product of an operator and a network at one node](../assets/figures/op_node.svg)
*The product of an operator and a network at one node: the links of dimension $\chi$ and $D$ merge into links of dimension $\chi D$.*

The links of the product are then compressed by SVDs, to the bond dimension set by `maxdim` and
`cutoff`.

### An MPO and an MPS

For an MPS, the operator is an MPO, and the product is again an MPS:

![An MPO applied to an MPS](../assets/figures/op_mpo.svg)
*An MPO applied to an MPS. The product is an MPS with links of dimension $\chi D$.*

The product is computed by `apply` of ITensorMPS. Its default algorithm,
`alg = "densitymatrix"`, compresses the product without forming it; `alg = "naive"` forms the
exact product and compresses it afterwards.

```julia
H = MPO(os, sites)
neel = [isodd(n) ? "Up" : "Dn" for n = 1 : N]
psi_mps = random_mps(sites, neel; linkdims = 16)

Hpsi = apply(H, psi_mps; maxdim = 64, cutoff = 1e-12)

# <psi|H|psi>, without forming H|psi>
E = real(inner(psi_mps', H, psi_mps))
```

### A `BTTNO` and a `BTTN`

For a binary tree tensor network, the operator is a `BTTNO`, and the product is computed node by
node:

![A BTTNO applied to a BTTN](../assets/figures/op_apply_bttno.svg)
*A `BTTNO` applied to a `BTTN`, node by node.*

The product is computed by [`apply`](@ref ITensors.product(::AbstractLFTNO, ::AbstractLFTN)) of
TenNetLib.jl, which returns a new `BTTN`:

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

### An `LFTNO` and an `LFTN`

The same `apply` works on any loop-free graph, here a fork tensor network:

![An LFTNO applied to an LFTN on a fork tensor network](../assets/figures/op_apply_fork.svg)
*An `LFTNO` applied to an `LFTN` on a fork tensor network with three arms of three sites.*

The figure shows a small fork tensor network with three arms of three sites; the code uses a
fork with two arms of 8 sites, for the 16 sites of the chain:

```julia
graph, site_to_node = fork_graph([8, 8])
psi = random_lftn(sites, graph, site_to_node; linkdims = 16, qn = QN("Sz", 0))
H = LFTNO(os, psi)

Hpsi = apply(H, psi; maxdim = 64, cutoff = 1e-12)
```

### A `CouplingModel` and an MPS

A `CouplingModel` has no tensor network of its own.
[`applyH`](@ref applyH(::CouplingModel, ::MPS)) computes an approximation of $H|\psi\rangle$
directly from the terms, by a randomized method, and returns it as an MPS. Its accuracy is set
by `maxdim` and by the number `oversample` of extra random states:

```julia
H = CouplingModel(os, sites)
Hpsi = applyH(H, psi_mps; maxdim = 64)
```

### A `CouplingModel` and a loop-free network

For a loop-free network, the randomized method would need tensors too large: at a node with
$k$ links, its tensors grow as a power $k + 1$ of the number of random states.
[`applyH`](@ref applyH(::CouplingModel, ::AbstractLFTN)) instead joins the terms into an
`LFTNO` with the structure of the state, with the same channels as `LFTNO(os, psi)` on each
link: the identity, a completed term, and the parts of the terms that cross the link. It
compresses this operator by SVDs with `operator_cutoff`, as `MPO(os, sites)` compresses an
MPO, and applies it with `apply`. Every tensor of a term must have zero flux, as the tensors
that `CouplingModel` builds have:

```julia
H = CouplingModel(os, sites)
Hpsi = applyH(H, psi; maxdim = 64, cutoff = 1e-12, operator_cutoff = 1e-12)
```

The environment of a `CouplingModel` in a `StateEnvs` keeps the operator that `applyH`
builds, so that the Global Subspace Expansion does not build it again at every call.

### Gates

A gate is an `ITensor` on a few sites. For an MPS, gates are applied by `apply` of
ITensorMPS. For a loop-free network, [`apply`](@ref ITensors.product(::ITensor, ::AbstractLFTN))
of TenNetLib.jl acts on the nodes on the paths between the sites of the gate:

```julia
# exp(-i h dt) for the bond between sites 3 and 4
h = op("Sz", sites, 3) * op("Sz", sites, 4) +
    0.5 * op("S+", sites, 3) * op("S-", sites, 4) +
    0.5 * op("S-", sites, 3) * op("S+", sites, 4)
gate = exp(-0.05im * h)

psi_mps = apply(gate, psi_mps; cutoff = 1e-12)     # MPS
psi = apply(gate, psi; cutoff = 1e-12)             # BTTN or LFTN
```

A list of gates, such as a Trotter circuit, is applied in the same way; see the
how-to guide [Tasks with loop-free networks](../howto/lftn.md#Applying-a-Trotter-step).
