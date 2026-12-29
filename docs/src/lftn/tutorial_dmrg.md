# Tutorial: DMRG on a binary tree

DMRG works on a loop-free tensor network as it does on an MPS: it sweeps through the network
and replaces the tensor of one node at a time by the lowest eigenvector of an effective
Hamiltonian. In this tutorial, we find the ground state of the Heisenberg chain of the
[DMRG tutorial](../mps/tutorial_dmrg.md),
```math
H = \sum_{j=1}^{N-1} \vec{S}_j \cdot \vec{S}_{j+1}
  = \sum_{j=1}^{N-1} \left[ S^z_j S^z_{j+1} + \tfrac{1}{2} \left( S^+_j S^-_{j+1} + S^-_j S^+_{j+1} \right) \right] ,
```
with a binary tree tensor network in the sector $S^z = 0$. The structure of the networks and
the graphs provided by the library are explained in
[building networks](tutorial_networks.md).

## The code

```julia
using ITensors, ITensorMPS, TenNetLib

let
    N = 32
    sites = siteinds("S=1/2", N; conserve_qns = true)

    os = OpStrings()
    for j = 1 : N - 1
        os += 1.0, "Sz" => j, "Sz" => j + 1
        os += 0.5, "S+" => j, "S-" => j + 1
        os += 0.5, "S-" => j, "S+" => j + 1
    end

    psi0 = random_bttn(sites; linkdims = 8, qn = QN("Sz", 0))

    H = BTTNO(os, psi0)

    params = DMRGParams(; maxdim = [16, 32, 64],
                        nsweeps = [5, 5, 5],
                        cutoff = 1e-12,
                        noise = [1e-3, 1e-5, 1e-7],
                        noisedecay = 2.0,
                        disable_noise_after = [4, 4, 3])

    energy, psi = dmrg1(psi0, H, params)
end
```

The same script is in
[`examples/lftn_dmrg.jl`](https://github.com/titaschanda/TenNetLib.jl/blob/main/examples/lftn_dmrg.jl)
of the repository.

## Step by step

The snippets below use the variables of the code above (`N`, `sites`, `os`, `psi0`, `H`,
`params`, `psi`) as if they were defined at the top level. The sites and the `OpStrings` are
the same as for an MPS.

### The initial state

[`random_bttn`](@ref) returns a `BTTN` with random tensors on the graph of
`binary_tree_graph(N)`. Its links have dimension up to `linkdims`, and it is in the sector
`qn`, here $S^z = 0$ (see [Random networks](tutorial_networks.md#Random-networks)):

```julia
psi0 = random_bttn(sites; linkdims = 8, qn = QN("Sz", 0))
```

!!! warning "Initial bond dimension"
    Start from a network whose links have dimension at least 2. The sweeps cannot make a link
    larger than the product of the dimensions of the other legs of either of its two tensors.
    A binary tree has nodes without sites. If all the links of such a node have dimension 1,
    they therefore stay at dimension 1. The
    [Global Subspace Expansion](howto.md#Leaving-a-local-minimum-with-the-Global-Subspace-Expansion)
    can enlarge them.

    With QNs, `random_bttn` can give links of dimension 1 even for a larger `linkdims`, and
    does so more often for a small one. Check the bond dimensions of the initial network,
    e.g., with [`draw_network`](howto.md#Drawing-a-network). If a node without sites has only
    links of dimension 1, make a new network.

### The Hamiltonian

The Hamiltonian is converted to a [`BTTNO`](@ref), an operator with the same binary tree as the
network (see [the Hamiltonian](tutorial_networks.md#The-Hamiltonian) in building networks):

```julia
H = BTTNO(os, psi0)
```

### The parameters

[`DMRGParams`](@ref) sets the stages of the sweeps, as in the
[MPS tutorial](../mps/tutorial_dmrg.md#The-parameters):

```julia
params = DMRGParams(; maxdim = [16, 32, 64],
                    nsweeps = [5, 5, 5],
                    cutoff = 1e-12,
                    noise = [1e-3, 1e-5, 1e-7],
                    noisedecay = 2.0,
                    disable_noise_after = [4, 4, 3])
```

What differs from an MPS is how the links grow. Updating one node at a time cannot enlarge a
link. While the noise is on, the links grow instead by subspace expansion. The tensors of two
neighboring nodes are padded with random tensors, which enlarges the link between them. The
two nodes are then updated alternately. For the parameters, this means:
 - every stage that raises `maxdim` needs noise. Here every stage has noise, switched off
   before the end of the stage;
 - `noise` is the norm of the random tensors, relative to the tensors they pad. It differs
   from the noise of MPS DMRG (see [Noise](../start/parameters.md#Noise));
 - `cutoff` truncates the links only during the expansion.

[How the links grow during DMRG](advanced.md#How-the-links-grow-during-DMRG) describes the
named arguments that set how many states the expansion adds. The subspace expansion is based
on that of C. Hubig et al.,
[Phys. Rev. B **91**, 155115 (2015)](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.91.155115),
which pads with a term built from the Hamiltonian instead of random tensors. For tree tensor
networks, see P. Silvi et al., *The Tensor Networks Anthology*,
[SciPost Phys. Lect. Notes **8** (2019)](https://scipost.org/10.21468/SciPostPhysLectNotes.8).

### Running DMRG

[`dmrg1`](@ref dmrg1(::AbstractLFTN, ::AbstractLFTNO, ::DMRGParams)) runs DMRG with one node
updated at a time, and returns the energy and the final network:

```julia
energy, psi = dmrg1(psi0, H, params)
```

After each sweep, the same summary as for an MPS is printed, without the entanglement
entropy, since the sweeps of a network do not record one. For the same reason, a stage can
end early with `energy_err_goal`, but not with `entropy_err_goal` (see
[ending a stage early](../start/parameters.md#Ending-a-stage-early)).

## Measuring the ground state

[`measure`](measure.md) computes the expectation value of one operator on every site, or of a
product of operators on any sites.
[`inner(y, H, x)`](@ref ITensors.inner(::AbstractLFTN, ::AbstractLFTNO, ::AbstractLFTN))
computes the matrix element $\langle y|H|x\rangle$:

```julia
sz = measure(Float64, psi, "Sz")                      # <Sz_j> for every j
czz = measure(Float64, psi, ["Sz" => 1, "Sz" => 20])  # <Sz_1 Sz_20>
energy = real(inner(psi, H, psi))
```

A link is given by its two nodes. The two top nodes of a `BTTN` are `(top, 1)` and
`(top, 2)`, where `top` is the number of layers, given by
[`numlayers`](@ref numlayers(psi::BTTN)). The link between them cuts the chain into two
halves. The link between a node of the lowest layer and its parent separates the sites of
that node from the rest.

[`entanglement_entropy`](@ref entanglement_entropy(::AbstractLFTN, ::LFTNLink)) gives the
entanglement entropy across a link.
[`bond_spectrum`](@ref bond_spectrum(::AbstractLFTN, ::LFTNLink)) gives the eigenvalues of
the reduced density matrix, grouped by symmetry sector with `by_charge = true`:

```julia
# the link between the two top nodes: sites 1 to N/2 against the rest
top = numlayers(psi)
link = LFTNLink((top, 1), (top, 2))

S_half = entanglement_entropy(psi, link)
S_all = entanglement_entropy(psi)  # a Dict: the entropy of every link
spec = bond_spectrum(psi, link; by_charge = true)
```

## Where to go next

This tutorial covered one complete calculation on a binary tree. The
[how-to guides for loop-free networks](howto.md) build on it, one task per section:

 - [running DMRG on another graph](howto.md#Running-DMRG-on-another-graph),
 - [finding excited states](howto.md#Finding-excited-states),
 - [continuing a calculation with other parameters](howto.md#Continuing-a-calculation-with-other-parameters),
 - [leaving a local minimum with the Global Subspace Expansion](howto.md#Leaving-a-local-minimum-with-the-Global-Subspace-Expansion),
 - [following the ground state while the Hamiltonian changes](howto.md#Following-the-ground-state-while-the-Hamiltonian-changes).

How the sweeps visit the nodes, and how to write them yourself, is explained in
[How it works](advanced.md).

**Next:** [Tutorial: time evolution on a binary tree](tutorial_tdvp.md).
