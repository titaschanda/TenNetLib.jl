# Glossary

The terms used in this documentation, in alphabetical order.

### Bond dimension

The dimension of the index that two neighboring tensors share: a bond of
an MPS, or a link of a loop-free network. `maxdim` limits it.

### Canonical form

A form of an MPS or a loop-free network in which every tensor except one
is an isometry pointing towards that one, the orthogonality center. The norm and local
expectation values then follow from the tensors around the center alone.

### Central node

The node of a loop-free graph whose largest distance to any other node is
smallest ([`find_eccentric_central_node`](@ref)). The default sweep path of an `LFTN` starts
there; for a `BTTN` it starts at the top node `(numlayers, 1)`.

### Cutoff

The largest total weight that a truncation may discard: the sum of the discarded
squared singular values, relative to their total sum. See
[Choosing the parameters](howto/parameters.md#Cutoff).

### Effective Hamiltonian

The Hamiltonian $H_{\mathrm{eff}}$ seen by the tensors of one
update: the network $\langle\psi|H|\psi\rangle$ with these tensors taken out. It is made of the
environments and the operator tensors at the place of the update. See
[Environments](advanced/environments.md).

### Environment

A part of the network $\langle\psi|H|\psi\rangle$ on one side of a bond or
link, contracted into one tensor. A [`StateEnvs`](@ref) keeps the environments from one update
to the next. See [Environments](advanced/environments.md).

### Flux

The change of the quantum numbers caused by a tensor or an operator. In a
loop-free network, all tensors have zero flux, and the sector is fixed by an extra index on
one node. Operators of loop-free networks must have zero flux.

### Global Subspace Expansion (GSE)

Adds to every bond of an MPS, or every link of a loop-free network, new basis states taken from
the Krylov vectors $H|\psi\rangle$, $H^2|\psi\rangle$ and so on, without changing the state
([`krylov_extend!`](@ref krylov_extend!(::StateEnvs{<:ProjEnv}))). Used in DMRG to leave a local
minimum, and in TDVP to let single-site updates grow the bonds.

### Half sweep

One pass of a sweep: from left to right (or right to left) for an MPS, along
the sweep path (or back) for a loop-free network.

### Jordan-Wigner string

The product of parity operators $F = (-1)^n$ on all sites before a
fermionic operator, which turns fermionic operators into local ones.
`OpStrings` and `measure` add the strings automatically; gates must contain them. See
[Fermions](tutorials/fermions.md).

### Link

The connection between two neighboring nodes of a loop-free network, and the index
that their tensors share ([`LFTNLink`](@ref)).

### Local minimum

A state that no local update improves, although it is not the ground state.
Noise and the Global Subspace Expansion help DMRG to leave it.

### Local update

The update of the tensors of one place: two neighboring sites, one site, or
one node ([`update_position!`](@ref update_position!(::StateEnvs{<:ProjEnv}, ::Any, ::Int, ::Int, ::String))).

### Loop-free tensor network (LFTN)

A tensor network whose graph has no loops, such as a
chain, a tree, a fork or a star. TenNetLib.jl has [`LFTN`](@ref) for any loop-free graph and
[`BTTN`](@ref) for binary trees. See [Building loop-free networks](tutorials/lftn_networks.md).

### Node

A tensor of a loop-free network, labeled by a pair of integers `(ll, nn)`
([`LFTNNode`](@ref)). A node can carry any number of sites.

### Noise

For an MPS, a small perturbation of the reduced density matrix in each truncation.
For a loop-free network, the norm, relative to the tensor, of the random tensors by which the
subspace expansion pads the tensors of a link. In both, it helps DMRG to leave local minima
and lets single-site updates grow the bonds. See
[Choosing the parameters](howto/parameters.md#Noise).

### Orthogonality center

The one tensor of a canonical form that is not an isometry. Local
updates happen at the orthogonality center.

### Penalty states

States projected out of the Hamiltonian, $H + w \sum_k |\psi_k\rangle\langle\psi_k|$,
to find excited states. The `weight` $w$ must be larger than the gap to the state sought.

### Sector

The set of states with given quantum numbers, e.g., total $S^z = 0$. With
QN-conserving sites, DMRG stays in the sector of its initial state.

### Site

A physical degree of freedom, such as a spin or an electron orbital, with its site
index made by `siteinds` of ITensors.

### Stage

A group of sweeps with the same `maxdim`, `cutoff` and noise, set by one entry of
the vectors of [`DMRGParams`](@ref).

### Subspace expansion

The enlargement of one link of a loop-free network by new basis
states ([`subspace_expand!`](@ref)), done in the sweeps while the noise is on.

### Sweep

A pass through the whole network and back: for an MPS from left to right and back,
for a loop-free network along the sweep path and back
([`fullsweep!`](@ref fullsweep!(::StateEnvs{<:ProjEnv}, ::Any, ::Int, ::SweepData))).

### Sweep path

The order in which the nodes of a loop-free network are updated in the first
half of a sweep ([`default_sweeppath`](@ref)).

### Truncation

Keeping only the largest singular values of a bond after an update, as set by
`maxdim` and `cutoff`. The discarded weight is the truncation error.
