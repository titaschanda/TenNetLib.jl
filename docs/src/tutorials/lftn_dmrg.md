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
convergence criteria, only `energyErrGoal` is available for networks; the entanglement entropy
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
    [Global Subspace Expansion](#Global-Subspace-Expansion) can. With QNs, `linkdims = 2` can
    still give links of dimension 1; ask for `linkdims` of 4 or more.

## Other graphs

On any other loop-free graph, only the construction of the network and of the operator
changes. [`random_lftn`](@ref) takes the structure explicitly, and [`LFTNO`](@ref) is the
operator of an `LFTN`. For example, the same chain on a fork tensor network with two arms of
16 sites (see [Fork tensor networks](lftn_networks.md#Fork-tensor-networks)):

```julia
graph, site_to_node = fork_graph([16, 16])
psi0 = random_lftn(sites, graph, site_to_node; linkdims = 8, qn = QN("Sz", 0))
H = LFTNO(os, psi0)
energy, psi = dmrg1(psi0, H, params)
```

The operator can also be built from the structure alone, before the network exists:

```julia
H = LFTNO(os, sites, graph, site_to_node)
```

A [`CouplingModel`](@ref) can be used in place of an `LFTNO` or a `BTTNO`. It applies the
terms one at a time, which can be faster when few terms cross each link; see the
how-to guide [Writing Hamiltonians](../howto/operators.md).

## Excited states

As for an MPS, the next excited state is the ground state of
$H + w \sum_k |\psi_k\rangle\langle\psi_k|$, where $|\psi_k\rangle$ are the states found
before. The `weight` $w$ must be larger than the energy difference between the state we look
for and the ground state:

```julia
energy1, psi1 = dmrg1(psi0, H, [psi], params; weight = 10.0)
```

With QNs, the penalty states must be in the symmetry sector of `psi0`.

## Measurements

[`measure`](../lftn/measure.md) computes expectation values of one operator on every site, or
of a product of operators on any sites.
[`inner`](@ref ITensors.inner(::AbstractLFTN, ::AbstractLFTN)) returns the overlap of two
networks, and
[`inner(y, H, x)`](@ref ITensors.inner(::AbstractLFTN, ::AbstractLFTNO, ::AbstractLFTN)) the
matrix element $\langle y|H|x\rangle$:

```julia
sz = measure(Float64, psi, "Sz")                      # <Sz_j> for every j
czz = measure(Float64, psi, ["Sz" => 1, "Sz" => 20])  # <Sz_1 Sz_20>

overlap = inner(psi, psi1)
energy = real(inner(psi, H, psi))
```

[`entropy`](@ref TenNetLib.entropy(::AbstractLFTN, ::LFTNLink)) gives the entanglement entropy
across a link, given by its two nodes. In a `BTTN`, the link between the two top nodes cuts the
chain into two halves; the link between a node of the lowest layer and its parent separates the
sites of that node from the rest.
[`bond_spectrum`](@ref bond_spectrum(::AbstractLFTN, ::LFTNLink)) gives the eigenvalues of the
reduced density matrix, by symmetry sector with `by_charge = true`:

```julia
top = numlayers(psi)
S_half = entropy(psi, LFTNLink((top, 1), (top, 2)))   # sites 1 to N/2 against the rest
S_all = entropy(psi)                                  # a Dict: the entropy of every link
spec = bond_spectrum(psi, LFTNLink((top, 1), (top, 2)); by_charge = true)
```

`measure`, `entropy` and `bond_spectrum` move the orthogonality center of the network that
they are given.

## Continuing a calculation: `StateEnvs` and `dmrg!`

As for an MPS, `dmrg1` builds a [`StateEnvs`](@ref), which holds the network and its
environments, and calls
[`dmrg!`](@ref dmrg!(::StateEnvs{<:AbstractLFTNProjEnv}, ::DMRGParams)) on it. Called
directly, `dmrg!` can continue a calculation with other parameters, and
[`getpsi`](@ref getpsi(::StateEnvs)) returns a copy of the network:

```julia
sysenv = StateEnvs(psi0, H)
dmrg!(sysenv, params)
dmrg!(sysenv, DMRGParams(; maxdim = [64], nsweeps = [4], cutoff = 1e-12))
psi = getpsi(sysenv)
```

## Global Subspace Expansion

With few states per link, the sweeps can get stuck in a local minimum, as for an MPS. The noise
of the sweeps enlarges one link at a time, with directions found at that link only.
[`krylov_extend!`](@ref krylov_extend!(::StateEnvs{<:AbstractLFTNProjEnv})), the Global
Subspace Expansion (GSE) of M. Yang and S. R. White, [Phys. Rev. B **102**, 094315
(2020)](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.102.094315), enlarges every link
at once, with the directions of the Krylov vectors $H|\psi\rangle$, $H^2|\psi\rangle$ and so
on, computed for the whole network. It does not change the state: the new basis states have
zero weight until the sweeps that follow use them.

A calculation can therefore run DMRG at a small bond dimension, expand, and run DMRG again at
the final bond dimension. `dmrg1` does not perform a Global Subspace Expansion by itself:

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
`extension_maxdim` the largest number of states added to each link: those that carry the
largest weight of the Krylov vectors outside the present basis. The last stage still has
noise: the expansion added about 16 states, and the links grow further to `maxdim` only by
the subspace expansion of the sweeps.

!!! warning "Set extension_maxdim"
    Without it, a link can grow by up to about `extension_krylovdim * extension_applyH_maxdim`
    states, and the next sweeps can become far slower or run out of memory (see
    [Choosing the parameters](../howto/parameters.md#Global-Subspace-Expansion)).

For a `CouplingModel`, the expansion first builds an `LFTNO` from the terms, with the
structure of the state; the environment keeps it for the next expansions. With
`extension_applyH_cache_operator = false`, it is not kept.

## Changing the Hamiltonian

[`updateH!`](@ref updateH!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any)) replaces the
Hamiltonian of a `StateEnvs` by one of the same form, e.g., a `BTTNO` by a `BTTNO`, and
recomputes the environments. To follow the ground state while a parameter of the Hamiltonian
changes, start each DMRG run from the ground state of the previous value; this usually needs
only a few sweeps:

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

## Sweeps and local updates

`dmrg!` is a loop over
[`fullsweep!`](@ref fullsweep!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any, ::SweepData)). A
sweep updates the nodes in the order of a path, then in the reverse order. The default path,
returned by [`default_sweeppath`](@ref), starts at the top node `(numlayers, 1)` of a `BTTN`.
For an `LFTN`, it starts at the central node of the graph: the node whose largest distance to
any other node is smallest (of two such nodes, the smaller one; see
[`find_eccentric_central_node`](@ref)). The path goes depth-first, finishing each branch
before the next. For a `BTTN` of 16 sites:

![Sweep path](../assets/figures/sweeppath.svg)
*The default sweep path of a `BTTN` of 16 sites.*

The numbers give the order in which the nodes are updated during the first half sweep. The
orange arrows show how the orthogonality center moves from one update to the next. After node
4, for example, the center moves back through nodes 2 and 1 to reach node 5. Nodes that the
center only passes through are not updated again. Without noise, each node is therefore updated
once in each half sweep.

With noise, a node other than the central node of the graph (for a `BTTN`, one of the two top
nodes) is not updated on its own. Instead, the link from it toward the central node is
enlarged, and the two nodes of that link are then updated alternately `expand_numiter` times.

`dmrg1` and `dmrg!` sweep along the default path. Calling `fullsweep!` directly is needed
only to change the path or to vary the parameters from sweep to sweep. Any path that contains
exactly the nodes of the network can be given with the named argument `sweeppath`:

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

A sweep is a loop over
[`update_position!`](@ref update_position!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any, ::LFTNNode)),
which moves the orthogonality center to a node and replaces its tensor by the lowest
eigenvector of the effective Hamiltonian there, and [`subspace_expand!`](@ref), which enlarges
a link. The how-to guide [Tasks with loop-free networks](../howto/lftn.md) writes a sweep by
hand.

**Next:** [Time evolution on loop-free networks](lftn_tdvp.md).
