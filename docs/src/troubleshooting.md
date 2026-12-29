# Troubleshooting

Common problems, with their causes and solutions. Error messages and warnings are quoted as
TenNetLib.jl prints them, with `...` in place of the parts that vary.

## Results that look wrong

### DMRG stops above the ground state

DMRG can get stuck in a local minimum: a state that no local update improves. Typical signs
are an energy that converges to different values from different initial states, or a
correlation function that breaks a symmetry of the Hamiltonian. Remedies, from the cheapest:
 - switch on the noise in the first sweeps of each stage (see
   [Choosing the parameters](howto/parameters.md#Noise));
 - for an MPS, use two-site DMRG (`dmrg2`) instead of single-site DMRG;
 - run a Global Subspace Expansion after DMRG at a small bond dimension, and continue DMRG
   afterwards (see [Tasks with MPS](howto/mps.md#Leaving-a-local-minimum-with-the-Global-Subspace-Expansion) and
   [Tasks with loop-free networks](howto/lftn.md#Leaving-a-local-minimum-with-the-Global-Subspace-Expansion)).

### The bond dimension does not grow

Without noise, single-site updates cannot enlarge the bond dimension. In single-site DMRG of
an MPS (`dmrg1`) and in DMRG of a loop-free network, the bonds grow only while the noise is on:
every stage that raises `maxdim` needs noise. `dmrg!` (and so `dmrg1`) warns about such a
stage:

```text
`dmrg!()`: Stage ... raises `maxdim` to ... without noise. The bonds cannot grow without noise !!
```

For a loop-free network, also start from links of dimension at least 2 (`linkdims` of
`random_bttn` and `random_lftn`), since links of dimension 1 cannot be enlarged by the subspace
expansion of the sweeps; `krylov_extend!` can enlarge them.

With QNs, `random_bttn` and `random_lftn` can give links smaller than `linkdims`: a link
carries only the symmetry sectors that the sites on each side of it can form. `linkdims = 2`
can then give links of dimension 1; ask for `linkdims` of 4 or more.

### Single-site TDVP does not evolve the state

Single-site TDVP keeps the bond dimension of the initial state, so it cannot create
entanglement in a product state, whose bonds have dimension one. With QNs, such a state does
not change at all apart from a phase; without QNs, it stays a product state. Use the default
`nsite = "dynamic"`, two-site TDVP, or expand the state with `krylov_extend!` before single-site
sweeps (see
[Evolving with single-site TDVP](howto/mps.md#Evolving-with-single-site-TDVP)).
For a loop-free network, TDVP is always single-site: call `krylov_extend!(engine)` every few
steps (see [Time evolution on loop-free networks](tutorials/lftn_tdvp.md#Enlarging-the-links)).

### Sweeps are very slow after a Global Subspace Expansion

Without `extension_maxdim`, `krylov_extend!` can enlarge a bond by up to about
`extension_krylovdim * extension_applyH_maxdim` states. Give `extension_maxdim`, the largest
number of states that the next sweeps can afford (see
[Choosing the parameters](howto/parameters.md#Global-Subspace-Expansion)).

### Results change after a measurement

`measure`, `entanglement_entropy` and `bond_spectrum` move the orthogonality center of the state they are
given. Measuring `sysenv.psi` of a `StateEnvs` therefore leaves its environments out of date.
Measure a copy, `getpsi(sysenv)`, instead (see
[Environments](advanced/environments.md#Keeping-the-environments-valid)).

For a loop-free network, measure a copy also right after `krylov_extend!(phi, H)`. Moving the
orthogonality center of `phi` drops the added states in the symmetry sectors that have no
weight yet, before any sweep can use them.

### Fermionic signs are wrong after `apply`

The conversion of an `OpStrings` (to an `MPO`, a `CouplingModel`, an `LFTNO` or a `BTTNO`) and
`measure` add the Jordan-Wigner strings of fermionic operators, but `apply` applies a gate as
it is given. A fermionic gate must contain its strings; see [Applying a fermionic operator as a gate](howto/operators.md#Applying-a-fermionic-operator-as-a-gate).

## Errors in options and parameters

### Unknown option

```text
`...()`: Unknown option `...` !!
```

When the solver is a built-in one, the functions that call it check every named argument, so
that a misspelled option does not go unnoticed. Check the spelling against the option lists of
the API reference, e.g., [Sweeps of MPS](mps/sweep.md) and
[Sweeps of loop-free networks](lftn/sweep.md). The options of a user-defined solver are not
checked.

### An option must be given in `DMRGParams`

```text
`dmrg!()`: `maxdim` must be given in `DMRGParams`, not as an option !!
```

`maxdim`, `cutoff` and `noise` change from stage to stage, and are set in
[`DMRGParams`](@ref), not as named arguments of `dmrg1`, `dmrg2` or `dmrg!`.

### Invalid DMRG schedule

```text
`DMRGParams()`: At least one stage is required !!
`DMRGParams()`: Size mismatch in input vectors. Give one entry per stage !!
`DMRGParams()`: `maxdim` must be positive at stage ... !!
`DMRGParams()`: `nsweeps` must be positive at stage ... !!
`DMRGParams()`: `cutoff` must be finite and nonnegative at stage ... !!
`DMRGParams()`: `noise` must be finite and nonnegative at stage ... !!
`DMRGParams()`: `noisedecay` must be finite and positive at stage ... !!
```

Check the indicated stage in [the schedule](howto/parameters.md#Bond-dimension).
`dmrg!` and `clifford_dmrg` check the vectors again when they start, so a schedule
changed after it was built gives the same messages, beginning with `` `dmrg!()` `` or
`` `clifford_dmrg()` ``.

### Options that would have no effect

```text
`dmrg!()`: `extension_maxdim` is an option of `krylov_extend!`, which `dmrg!` does not call !!
`dmrg2()`: `weight` needs penalty states !!
`dmrg!()`: `weight` needs penalty states, which are given to `StateEnvs` !!
`tdvpsweep!()`: `dynamic_threshold` is an option of `nsite = "dynamic"` only !!
`tdvpsweep!()`: `eigthreshold` has no effect with a time step !!
`fullsweep!()`: `extendat` is an option of the dynamic sweeps only !!
```

`dmrg!` never performs a Global Subspace Expansion: call `krylov_extend!(sysenv)` between two
calls of `dmrg!`. `weight` is the weight of the penalty states, which are given as the third
argument of `dmrg1` or `dmrg2`, or to `StateEnvs`, `TDVPEngine` and `updateH!`; the sweeps
(`dmrg!`, `fullsweep!`, `dynamic_fullsweep!`, `tdvpsweep!`, `krylov_extend!`, ...) do not
take it with the built-in solvers. For an MPS, the options of the dynamic sweeps
(`extendat`, `eigthreshold`, `dynamic_threshold`) and of the expansion are used only by
`dynamic_fullsweep!`, i.e., by `tdvpsweep!` with `nsite = "dynamic"`; `fullsweep!` rejects
them, and `eigthreshold` has no effect with a time step. A loop-free network has no dynamic
sweeps: its `fullsweep!` and `tdvpsweep!` reject the options of the expansion.

### Values of `extendat`

```text
`dynamic_fullsweep!()`: `extendat` must be `nothing`, `-1` or positive !!
```

`extendat = nothing` expands only at the first sweep, `extendat = n` also at every $n$-th
sweep, and `extendat = -1` never.

### Missing `weight`

```text
`dmrg2()`: Penalty states need `weight` !!
`...()`: `weight` must be > 0 (value passed was `weight=...`) !!
```

When states are projected out, e.g., `dmrg2(psi0, H, [psi_gs], params)`, the named argument
`weight` must be given; it has no default, and it must be positive and finite. It must be
larger than the energy difference between the state sought and the ground state; see
[Choosing the parameters](howto/parameters.md#Excited-states).

### Penalty states in another symmetry sector

```text
`LFTNProjPenalty()`: The networks are in different symmetry sectors !!
```

For a loop-free network with QNs, the penalty states must be in the symmetry sector of the
network whose excited state is sought. A state in another sector has no overlap with it and
needs no penalty: leave it out of the list.

## Errors in time evolution

### Options of time evolution

```text
`dmrg!()`: `time_step` needs `exp_solver`, not `eig_solver` !!
`fullsweep!()`: `exp_solver` needs a `time_step` !!
`tdvpsweep!()`: `time_step` is set by `tdvpsweep!` and cannot be given !!
```

`time_step` and `reverse_step` belong to the sweeps of TDVP, with `exp_solver`, and
`exp_solver` needs a `time_step`. `tdvpsweep!` sets both itself: give the time step as its
second argument.

### Noise and the backward steps of TDVP

```text
`...()`: `noise` must be zero with `reverse_step = true` !!
```

The backward steps of the TDVP of an MPS cannot be combined with noise of either sign. When a
`time_step` is given to `fullsweep!`, `dynamic_fullsweep!` or `update_position!` of an MPS,
`reverse_step = true` is the default; do not give `noise`. For a loop-free network, see
[TDVP of loop-free networks](#TDVP-of-loop-free-networks).

### Automatic expansion with `nsite = 1` or `2`

```text
`tdvpsweep!()`: `extendat` must be `nothing` or `-1` for `nsite == 2` or `nsite == 1`. ... !!
```

The automatic Global Subspace Expansion is part of the dynamic sweeps only. With `nsite = 1`
or `nsite = 2`, call `krylov_extend!(engine)` yourself, as in
[Evolving with single-site TDVP](howto/mps.md#Evolving-with-single-site-TDVP).

### TDVP of loop-free networks

```text
`tdvpsweep!()`: Only `nsite = 1` is available for loop-free networks (`nsite = ...` was given) !!
`getentropy()`: Not available for loop-free networks; use `entanglement_entropy(getpsi(engine), link)` !!
`fullsweep!()`: `noise` cannot be used with `time_step` !!
`fullsweep!()`: With `time_step`, every node of `sweeppath` after the first must be a neighbor of an earlier node (node ... is not) !!
```

Loop-free networks have only single-site TDVP, and no middle bond whose entropy the sweeps
record. A TDVP sweep cannot use noise, and its path must reach each node from a node already
visited, as the default path does.

### The exponential has not converged

```text
`exp_solver()`: Not converged !!
```

The Krylov exponentiation of a TDVP step did not reach its tolerance. Use a smaller time step,
or raise `solver_krylovdim` or `solver_maxiter` (see [Solvers](advanced/solvers.md)).

## Errors in Hamiltonians and environments

### The environment does not define `applyH`

```text
`krylov_extend!()`: The environment does not define `applyH` !!
```

The Global Subspace Expansion needs $H|\psi\rangle$ for the whole state. All built-in
environments provide it; a user-defined environment must define `applyH` (see
[Environments](advanced/environments.md#User-defined-environments)).

### The new Hamiltonian has another form

```text
`updateH!()`: `StateEnvs` was created with `...`, not with `...` !!
```

`updateH!` replaces the Hamiltonian by one of the same form, e.g., an `MPO` by an `MPO`. For a
Hamiltonian of another form, build a new `StateEnvs`. For a loop-free network, `updateH!` also
needs an orthogonality center, which every sweep leaves:

```text
`updateH!()`: The network does not have an orthogonality center !!
```

### All terms cancel

```text
`CouplingModel()`: No non-zero term in OpStrings !!
```

Check the coefficients of terms on the same sites. Even terms written with different
operator names can cancel. A standalone `CouplingModel(os, sites)` needs at least one
surviving term. In `CouplingModel(os, mpo)`, the MPO remains if all terms in `os` cancel.

### The operator does not conserve the quantum numbers

```text
`...()`: All terms must have the same QN flux !!
`...()`: The terms do not conserve the QNs !!
```

The messages name `LFTNO()` or `BTTNO()` (the first one also `MPO()`). The first is raised
when the terms change the quantum numbers by different amounts, the second when they all
change them by the same nonzero amount.

Every term of the operator of a loop-free network with QNs must have zero flux, i.e., must not
change the quantum numbers. An operator such as $S^x$ changes $S^z$; on QN-conserving sites,
write the Hamiltonian with $S^+$ and $S^-$ (see
[Writing Hamiltonians](howto/operators.md#Writing-the-Heisenberg-chain)).

### Chunks of a `CouplingModel`

```text
`CouplingModel()`: `chunksize` must be at least 2 !!
```

The terms on the same sites are summed and compressed in chunks of `chunksize` terms; a chunk
of one term would never shrink the sum.

### An odd number of fermionic operators

```text
`bosonize()`: Cannot handle odd number of fermionic ops !!
```

A product of an odd number of fermionic operators cannot be written with local operators and
Jordan-Wigner strings alone. Such products cannot be measured or used as terms.

## Errors in loop-free networks

### The sector cannot be reached

```text
`random_lftn()`: The sites cannot form the sector `...` !!
```

The quantum number given as `qn` cannot be formed by the sites, e.g., an odd $2S^z$ for an
even number of spins $1/2$. ITensors stores $2S^z$ in a `QN`, so the sector $S^z = 1$ is
`QN("Sz", 2)`.

### The structure of a network is invalid

```text
`random_lftn()`: Node ... is a leaf without sites !!
`random_lftn()`: `graph` has loops in it !!
`random_lftn()`: The nodes `(0, n)` are reserved for the sites !!
`random_lftn()`: `LFTNNode()` is reserved for an absent node !!
`random_lftn()`: The site indices must be distinct !!
`LFTN()`: More than one tensor has the site ... !!
`LFTN()`: The index ... of node ... is neither a site nor a link (a link joins two neighbors) !!
`LFTN()`: The index ... is shared by more than two tensors !!
`LFTN()`: The index ... joins the nodes ... and ..., which are not neighbors !!
```

A valid structure has no loops, is connected, puts every site on exactly one node, and has at
least one site on every leaf. Reserve `(0, n)` for sites and `LFTNNode()` for an absent
node. When supplying tensors to `LFTN` or `BTTN`, use a distinct index for each site
and one shared index per edge, with no other index except the one tagged `"QN"`. See
[Building loop-free networks](tutorials/lftn_networks.md#The-structure-of-a-network).

### Invalid cutoff for splitting a gate

```text
`apply()`: `gate_cutoff` must be finite and nonnegative !!
```

Use `gate_cutoff = 0.0` to keep weak components when
[splitting a gate](howto/lftn.md#Applying-a-Trotter-step).

### Networks that cannot be added

```text
`+()`: The networks must have the same structure and sites !!
`+()`: The networks are in different symmetry sectors (... and ...) !!
```

Loop-free networks can be added only if they have the same graph, the same sites on each node
and, with QNs, the same symmetry sector. The QN index may be on different nodes.

### A link between nodes that are not neighbors

```text
`entanglement_entropy()`: Nodes ... and ... are not neighbors (the neighbors of a node are `getgraph(psi)[node]`) !!
`entanglement_entropy()`: ... stands for site ..., not for a node: use the node of the site, `sitenode(psi, ...)` !!
```

`entanglement_entropy` and `bond_spectrum` of a loop-free network take a link between two neighboring
nodes. Find the node of a site with `sitenode`, and its neighbors with `getgraph(psi)[node]`.

## Clifford-augmented MPS

### Expectation values that do not match the state

`phi`, the MPS part of a Clifford-augmented MPS $|\Psi\rangle = C^\dagger |\phi\rangle$, is
not the state. `measure(phi, ...)`, `entanglement_entropy(phi, ...)` and `maxlinkdim(phi)` describe
the MPS
part; the expectation values of the state need the circuit, `measure(circuit, phi, ...)` (see
the [overview of CAMPS](camps/overview.md#Things-to-know-before-you-start)).

### CA-DMRG ends above plain DMRG

At the same bond dimension, CA-DMRG can end above plain DMRG when the gates of its first sweeps
were chosen for a poor approximation of the ground state, such as a random MPS. These gates
stay in the circuit. Start the search for gates later, with `clifford_startdim` (see
[Choosing the options](camps/howto.md#Choosing-the-options)).

### The MPO is rebuilt after every sweep

`clifford_dmrg` rebuilds the `MPO` of the rotated Hamiltonian when it has grown beyond the
limit set by `mpo_growth_abs` and `mpo_growth_rel`. When the exact rotated `MPO` is itself
larger than this limit, every sweep that adds gates rebuilds it. Raise `entanglement_rtol`, so
that fewer gates are added, or raise the limits.

### Sites that CAMPS do not support

```text
`...()`: CAMPS works only with "S=1/2" or "Qubit" sites !!
`...()`: CAMPS conserves only Sz ("Sz" or "Number") or its parity ("SzParity" or "Parity") !!
`...()`: Only some of the sites have QNs !!
```

CAMPS work with the `"S=1/2"` and `"Qubit"` sites of ITensors only, all without QNs, or all
conserving $S^z$ or only its parity.

### A circuit that does not fit the sites

```text
`...()`: The gate "..." does not conserve the QNs of the sites !!
`...()`: A gate of the circuit does not fit in ... sites !!
```

The circuit was made for other sites: for sites without QNs (its gates change $S^z$ or its
parity), or for a longer chain. Use the circuit with the kind of sites of the calculation that
made it.

### Overlaps of states from unrelated calculations

```text
`inner()`: One circuit must be the start of the other !!
```

`inner(phi_a, circuit_a, phi_b, circuit_b)` applies only the gates by which one circuit extends
the other. Bring one state into the frame of the other first; for a plain MPS `psi`,
`apply(circuit, psi)` gives its MPS part in the frame of `circuit`.

## Warnings

### A node with two legs or fewer

```text
`random_lftn()`: Node ... has only ... legs. It is redundant and can stop the bonds from growing !!
```

A node with only two legs (links and sites counted together) only passes a link on: its tensor
adds cost but no structure, and it can stop the bonds from growing. Remove it from the graph,
or give it a site.

### An expectation value is complex

```text
`measure(::Float64)`: Got complex number with |imaginary part| > ... !!
```

`measure(Float64, ...)` returns the real part. The warning means that the imaginary part is not
negligible, e.g., because the operator is not Hermitian. Use `measure(psi, ...)` to get the
complex value.

## Other problems

### Variable names that clash with ITensorMPS

ITensorMPS exports functions named `maxdim` and `noise`, among others. Using these names for
your own variables at the top level of a script can clash with them. Choose other names, e.g.,
`chi` and `noiselevel`, as in the examples of this documentation, or put the code in a
function or a `let` block.

### Threads do not speed up the calculation

[`using_threaded_loop(true)`](@ref using_threaded_loop) parallelizes only over the terms of a
`CouplingModel` and over the MPOs of a vector of MPOs. Julia must be started with several
threads, e.g., `julia -t 8`. For a single `MPO`, `LFTNO` or `BTTNO`, use the threads of BLAS and
the block-sparse threading of ITensors instead; see [Threads](advanced/threads.md).
