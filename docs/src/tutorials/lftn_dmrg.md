# DMRG on loop-free networks

DMRG works on a loop-free tensor network as it does on an MPS: it sweeps through the network,
and replaces the tensor of one node at a time by the lowest eigenvector of an effective
Hamiltonian. In this tutorial, we find the ground state of the Heisenberg chain of the
[DMRG tutorial](dmrg.md),
```math
H = \sum_{j=1}^{N-1} \vec{S}_j \cdot \vec{S}_{j+1}
  = \sum_{j=1}^{N-1} \left[ S^z_j S^z_{j+1} + \tfrac{1}{2} \left( S^+_j S^-_{j+1} + S^-_j S^+_{j+1} \right) \right] ,
```
with a binary tree tensor network in the sector $S^z = 0$. The structure of the networks and
the graphs provided by the library are explained in
[Building loop-free networks](lftn_networks.md).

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

The same script is in [`examples/lftn_dmrg.jl`](https://github.com/titaschanda/TenNetLib.jl/blob/main/examples/lftn_dmrg.jl) of the repository.

## Step by step

The snippets in the rest of this tutorial use the variables of the code above (`N`, `sites`,
`os`, `psi0`, `H`, `params`, `psi`) as if they were defined at the top level. The sites and
the `OpStrings` are the same as for an MPS.

### The network

[`random_bttn`](@ref) returns a `BTTN` with random tensors on the graph of
`binary_tree_graph(N)`, with links of dimension `linkdims`, in the sector `qn`, here $S^z = 0$
(see [Networks and operators](lftn_networks.md#Networks-and-operators)):

```julia
psi0 = random_bttn(sites; linkdims = 8, qn = QN("Sz", 0))
```

### The Hamiltonian

The Hamiltonian is converted to a [`BTTNO`](@ref), an operator with the same binary tree as the
network (see [Operators and their application](../advanced/operators.md)):

```julia
H = BTTNO(os, psi0)
```

### The sweeps and the subspace expansion

[`dmrg1`](@ref dmrg1(::AbstractLFTN, ::AbstractLFTNO, ::DMRGParams)) runs DMRG with one node
updated at a time, with the stages of sweeps set by [`DMRGParams`](@ref) as for an MPS. Of the
convergence criteria, only `energy_err_goal` is available for networks; the entanglement entropy
is not recorded.

Updating one node at a time does not change the bond dimension of the links. The links grow by
subspace expansion (C. Hubig et al.,
[Phys. Rev. B **91**, 155115 (2015)](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.91.155115);
for tree tensor networks, P. Silvi et al., *The Tensor Networks Anthology*,
[SciPost Phys. Lect. Notes 8 (2019)](https://scipost.org/10.21468/SciPostPhysLectNotes.8)).
In this expansion, the link between two neighboring nodes is enlarged by new basis states, and
the two nodes are then updated alternately. It is done only while the noise is on, so a stage
that raises `maxdim` needs noise. `cutoff` truncates the links only during the expansion.

In the expansion, the tensors of both nodes are padded with random tensors of relative norm
`noise`. This `noise` differs from the noise of MPS DMRG (see
[Choosing the parameters](../howto/parameters.md#Noise)).

Four named arguments of `dmrg1` control the expansion:
 - `expand_dim` (default `20` when the noise is on): the updates after the first keep up to
   `maxdim + expand_dim` states, and the last one truncates back to `maxdim`;
 - `max_expand_dim` (default `2 * expand_dim`): at most this many states are added to the link;
   the first update after the expansion keeps up to `maxdim + max_expand_dim` states;
 - `expand_numiter` (default `4`): the number of alternate updates of the two nodes;
 - `linkwise_maxdim`: a smaller `maxdim` for some links, e.g.,
   `Dict(LFTNLink((2, 1), (3, 1)) => 16)`, used only while the noise is on (see
   [`fullsweep!`](@ref fullsweep!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any, ::SweepData))).

!!! warning "Initial bond dimension"
    Start from a network whose links have dimension at least 2. The subspace expansion of the
    sweeps cannot enlarge links of dimension 1; the
    [Global Subspace Expansion](../howto/lftn.md#Leaving-a-local-minimum-with-the-Global-Subspace-Expansion) can. With QNs, `linkdims = 2` can
    still give links of dimension 1; ask for `linkdims` of 4 or more.

## Measuring the ground state

[`measure`](../lftn/measure.md) computes the expectation value of one operator on every site,
or of a product of operators on any sites, and
[`inner(y, H, x)`](@ref ITensors.inner(::AbstractLFTN, ::AbstractLFTNO, ::AbstractLFTN)) the
matrix element $\langle y|H|x\rangle$:

```julia
sz = measure(Float64, psi, "Sz")                      # <Sz_j> for every j
czz = measure(Float64, psi, ["Sz" => 1, "Sz" => 20])  # <Sz_1 Sz_20>
energy = real(inner(psi, H, psi))
```

[`entanglement_entropy`](@ref entanglement_entropy(::AbstractLFTN, ::LFTNLink)) gives the entanglement entropy
across a link, given by its two nodes. In a `BTTN`, the link between the two top nodes cuts the
chain into two halves; the link between a node of the lowest layer and its parent separates the
sites of that node from the rest.
[`bond_spectrum`](@ref bond_spectrum(::AbstractLFTN, ::LFTNLink)) gives the eigenvalues of the
reduced density matrix, by symmetry sector with `by_charge = true`:

```julia
top = numlayers(psi)
S_half = entanglement_entropy(psi, LFTNLink((top, 1), (top, 2)))   # sites 1 to N/2 against the rest
S_all = entanglement_entropy(psi)                                  # a Dict: the entropy of every link
spec = bond_spectrum(psi, LFTNLink((top, 1), (top, 2)); by_charge = true)
```

`measure`, `entanglement_entropy` and `bond_spectrum` move the orthogonality center of the network that
they are given.

## Where to go next

This tutorial covered one complete calculation on a binary tree. The how-to guide
[Tasks with loop-free networks](../howto/lftn.md) builds on it, one task per section:

 - [running DMRG on another graph](../howto/lftn.md#Running-DMRG-on-another-graph),
 - [finding excited states](../howto/lftn.md#Finding-excited-states),
 - [continuing a calculation with other parameters](../howto/lftn.md#Continuing-a-calculation-with-other-parameters),
 - [leaving a local minimum with the Global Subspace Expansion](../howto/lftn.md#Leaving-a-local-minimum-with-the-Global-Subspace-Expansion),
 - [following the ground state while the Hamiltonian changes](../howto/lftn.md#Following-the-ground-state-while-the-Hamiltonian-changes).

How the sweeps visit the nodes, and how to write them yourself, is explained in
[Sweeps of loop-free networks](../advanced/lftn_sweeps.md).

**Next:** [Time evolution on loop-free networks](lftn_tdvp.md).
