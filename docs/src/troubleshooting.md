# Troubleshooting

This page lists common problems, with their causes and solutions. Error messages and warnings
are quoted as TenNetLib.jl prints them, with `...` in place of the parts that vary. The
problems are grouped by the kind of state they concern, in the order of the documentation.
The warnings that any kind of state can give, and other problems, come last.

## Every kind of state

### DMRG stuck above the ground state

DMRG can get stuck in a local minimum: a state that no local update improves. Typical signs
are an energy that converges to different values from different initial states, or a
correlation function that breaks a symmetry of the Hamiltonian. Remedies, from the cheapest:
 - switch on the noise in the first sweeps of each stage (see
   [Choosing the parameters](start/parameters.md#Noise));
 - for an MPS, use two-site DMRG (`dmrg2`) instead of single-site DMRG;
 - run a Global Subspace Expansion after DMRG at a small bond dimension, and continue DMRG
   afterwards (see
   [How-to guides for finite MPS](mps/howto.md#Leaving-a-local-minimum-with-the-Global-Subspace-Expansion)
   and
   [How-to guides for loop-free networks](lftn/howto.md#Leaving-a-local-minimum-with-the-Global-Subspace-Expansion)).

### A bond dimension that does not grow

```text
`...()`: Stage ... raises `maxdim` to ... without noise; the bonds cannot grow.
```

Single-site updates enlarge the bond dimension only while the noise is on. This holds for
single-site DMRG of an MPS (`dmrg1`, see
[running single-site DMRG](mps/howto.md#Running-single-site-DMRG)), for DMRG of a loop-free
network and for single-site iDMRG (`idmrg1`). `dmrg!` and `idmrg!` give this warning for a
stage that raises `maxdim` without noise. Give noise to every stage that raises `maxdim`.

For a loop-free network, the links of the initial network must also be able to grow (see
[a node whose links cannot grow](#A-node-whose-links-cannot-grow)).

### Unknown option

```text
`...()`: Unknown option `...` !!
```

With a built-in solver, the functions check every named argument, so that a misspelled option
does not go unnoticed. The options of a user-defined solver are not checked. The functions of
Clifford-augmented MPS and of infinite MPS check their options in the same way, and so does
`measure` of an operator on every site, whose only named argument is `sites`. Check the
spelling against the option lists of the API reference, e.g., [Sweeps of MPS](mps/sweep.md)
and [Sweeps of loop-free networks](lftn/sweep.md).

### Options that must be given in `DMRGParams`

```text
`dmrg!()`: `maxdim` must be given in `DMRGParams`, not as an option !!
```

`maxdim`, `cutoff` and `noise` change from stage to stage. They are set in
[`DMRGParams`](@ref), not as named arguments of the functions that take it: `dmrg1`, `dmrg2`,
`dmrg!`, `clifford_dmrg`, `idmrg1`, `idmrg2` and `idmrg!`.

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

Check the indicated stage in [the schedule](start/parameters.md#Bond-dimension). The
functions that run a schedule check it again when they start, since its vectors can be
changed after it is built. The same messages then begin with the name of that function:
`dmrg!`, `clifford_dmrg`, `idmrg!`, `idmrg1` or `idmrg2`.

### An `OpStrings` whose terms all cancel

```text
`...()`: No non-zero term in OpStrings !!
```

All the terms of the `OpStrings` cancel, but the operator built from it (`MPO`,
`CouplingModel`, `LFTNO`, `BTTNO` or `UnitCellMPO`) needs at least one term that survives.
Check the coefficients of the terms that have the same operators on the same sites. This
includes terms whose sites are written in another order; for fermionic operators, the
reordering changes the sign.

A `CouplingModel` also adds up the tensors of the terms on the same sites. In a
`CouplingModel`, even terms written with different operator names can therefore cancel. With
`merge = false`, it adds up only the terms on a single site. `CouplingModel(os, mpo)` raises
no error when all the terms of `os` cancel, since the MPO remains.

### A term on a site that does not exist

```text
`...()`: Out-of-bounds error in OpStrings !!
```

A term of the `OpStrings` acts on a site outside `1 : N`, e.g., `"Sz" => j + 1` in a loop
that runs up to `j = N`. The operators of a finite chain or of a network (`MPO`,
`CouplingModel`, `LFTNO`, `BTTNO`) take only terms on their own sites. The terms of an
infinite chain may reach beyond the cell; see
[a term that does not start in the cell](#A-term-that-does-not-start-in-the-cell).

### An operator that does not conserve the quantum numbers

```text
`...()`: All terms must have the same QN flux !!
`...()`: The terms do not conserve the QNs !!
`UnitCellMPO()`: The term ... has a non-zero flux ... !!
```

The messages have these causes:
 - the first: the terms change the quantum numbers by different amounts (from `MPO()`,
   `LFTNO()` and `BTTNO()`);
 - the second: they all change them by the same nonzero amount (from `LFTNO()` and
   `BTTNO()`);
 - the third: a term of an infinite chain changes them.

With QNs, every term of the operator of a loop-free network or of an infinite chain must have
zero flux, i.e., must not change the quantum numbers. An operator such as $S^x$ changes $S^z$.
On QN-conserving sites, write the Hamiltonian with $S^+$ and $S^-$ instead (see
[Writing Hamiltonians](start/hamiltonians.md#Writing-the-Heisenberg-chain)).

### An odd number of fermionic operators

```text
`bosonize()`: Cannot handle odd number of fermionic ops !!
```

A product of an odd number of fermionic operators cannot be written with local operators and
Jordan-Wigner strings alone. Such products cannot be measured or used as terms.

### An eigensolver that has not converged

```text
`eig_solver()`: Not converged !!
```

The Krylov eigensolver of a local update did not reach `solver_tol` within `solver_maxiter`
restarts. This error is raised only with `solver_check_convergence = true`. By default, the
update keeps the approximate eigenvector, and the next sweeps improve it. Raise
`solver_krylovdim` or `solver_maxiter` (see
[the options of the built-in solvers](start/settings.md#Options-of-the-built-in-solvers)).

### An exponential that has not converged

```text
`exp_solver()`: Not converged !!
```

The Krylov exponentiation of a TDVP step did not reach its tolerance. Use a smaller time step,
or raise `solver_krylovdim` or `solver_maxiter` (see
[the options of the built-in solvers](start/settings.md#Options-of-the-built-in-solvers)).

## Finite MPS and loop-free networks

### A state that does not evolve under single-site TDVP

Single-site TDVP never raises the bond dimension of the initial state, so it cannot create
entanglement in a product state, whose bonds have dimension 1. With QNs, such a state does
not change at all, apart from a phase. Without QNs, it stays a product state. For an MPS, use
the default `nsite = "dynamic"`, two-site TDVP, or expand the state with `krylov_extend!`
before single-site sweeps (see
[Evolving with single-site TDVP](mps/howto.md#Evolving-with-single-site-TDVP)).
For a loop-free network, TDVP is always single-site: call `krylov_extend!(engine)` every few
steps (see [time evolution on a binary tree](lftn/tutorial_tdvp.md#Enlarging-the-links)).

### Slow sweeps after a Global Subspace Expansion

Without `extension_maxdim`, `krylov_extend!` can enlarge a bond by up to about
`extension_krylovdim * extension_applyH_maxdim` states. Give `extension_maxdim`, the largest
number of states that the next sweeps can afford (see
[Choosing the parameters](start/parameters.md#Global-Subspace-Expansion)).

### Results that change after a measurement

`measure`, `entanglement_entropy` and `bond_spectrum` move the orthogonality center of the
state they are given. Measuring `sysenv.psi` of a `StateEnvs` therefore leaves its
environments out of date. Measure a copy, `getpsi(sysenv)`, instead (see
[keeping the environments valid](mps/advanced.md#Keeping-the-environments-valid)).

With QNs, also measure a copy right after `krylov_extend!(psi, H)`, for an MPS and for a
loop-free network alike. Moving the orthogonality center of `psi` drops the added states in
the symmetry sectors that have no weight yet, before any sweep can use them.

### Wrong fermionic signs after `apply`

The conversion of an `OpStrings` to an `MPO`, a `CouplingModel`, an `LFTNO` or a `BTTNO`
adds the Jordan-Wigner strings of fermionic operators, and so does `measure`. `apply`, however,
applies a gate as it is given. A fermionic gate must therefore contain its strings; see
[Applying a fermionic operator as a gate](start/hamiltonians.md#Applying-a-fermionic-operator-as-a-gate).

### Options that would have no effect

```text
`dmrg!()`: `extension_maxdim` is an option of `krylov_extend!`, which `dmrg!` does not call !!
`dmrg2()`: `weight` needs penalty states !!
`dmrg!()`: `weight` needs penalty states, which are given to `StateEnvs` !!
`tdvpsweep!()`: `dynamic_threshold` is an option of `nsite = "dynamic"` only !!
`tdvpsweep!()`: `eigthreshold` has no effect with a time step !!
`fullsweep!()`: `extendat` is an option of the dynamic sweeps only !!
```

Where each option belongs:
 - `dmrg!` never performs a Global Subspace Expansion: call `krylov_extend!(sysenv)` between
   two calls of `dmrg!`.
 - `weight` is the weight of the penalty states. They are given as the third argument of
   `dmrg1` or `dmrg2`, or to `StateEnvs`, `TDVPEngine` and `updateH!`. With the built-in
   solvers, the sweeps (`dmrg!`, `fullsweep!`, `dynamic_fullsweep!`, `tdvpsweep!`,
   `krylov_extend!`, ...) do not take it.
 - For an MPS, the options of the dynamic sweeps (`extendat`, `eigthreshold`,
   `dynamic_threshold`) are used only by `dynamic_fullsweep!`, i.e., by `tdvpsweep!` with
   `nsite = "dynamic"`. The options of the expansion are used only by `dynamic_fullsweep!`
   and by `krylov_extend!`. `fullsweep!` rejects both kinds, and `eigthreshold` has no effect
   with a time step.
 - A loop-free network has no dynamic sweeps: its `fullsweep!` and `tdvpsweep!` reject the
   options of the expansion.

### Values of `extendat`

```text
`dynamic_fullsweep!()`: `extendat` must be `nothing`, `-1` or positive !!
```

`extendat = nothing` expands only at the first sweep, `extendat = n` also at every $n$-th
sweep, and `extendat = -1` never.

### Missing or invalid `weight`

```text
`dmrg2()`: Penalty states need `weight` !!
`...()`: `weight` must be > 0 (value passed was `weight=...`) !!
```

When states are projected out, e.g., `dmrg2(psi0, H, [psi_gs], params)`, the named argument
`weight` must be given: it has no default. It must be positive and finite, and larger than
the energy difference between the state sought and the ground state; see
[Choosing the parameters](start/parameters.md#Excited-states).

### Options of time evolution

```text
`dmrg!()`: `time_step` needs `exp_solver`, not `eig_solver` !!
`fullsweep!()`: `exp_solver` needs a `time_step` !!
`tdvpsweep!()`: `time_step` is set by `tdvpsweep!` and cannot be given !!
```

`time_step` and `reverse_step` are options of the sweeps of TDVP, which use `exp_solver`.
Conversely, `exp_solver` needs a `time_step`. `tdvpsweep!` sets both options itself: give the
time step as its second argument.

### Noise and the backward steps of TDVP

```text
`tdvpsweep!()`: `noise` cannot be used in time evolution !!
`...()`: `noise` must be zero with `reverse_step = true` !!
```

The backward steps of TDVP cannot be combined with noise. `tdvpsweep!` therefore rejects a
nonzero `noise`, for an MPS, a loop-free network and a Clifford-augmented MPS. The second
message comes from `dynamic_fullsweep!`, or from `update_position!` of an MPS, which
`fullsweep!` calls. With a `time_step`, `reverse_step = true` is their default. In both cases,
leave out `noise`. For the sweeps of a loop-free network, see
[TDVP of loop-free networks](#TDVP-of-loop-free-networks).

### Automatic expansion with `nsite = 1` or `2`

```text
`tdvpsweep!()`: `extendat` must be `nothing` or `-1` for `nsite == 2` or `nsite == 1`. Call `krylov_extend!(engine)` for a Global Subspace Expansion !!
```

The automatic Global Subspace Expansion is part of the dynamic sweeps only. With `nsite = 1`
or `nsite = 2`, call `krylov_extend!(engine)` yourself, as in
[Evolving with single-site TDVP](mps/howto.md#Evolving-with-single-site-TDVP).

### An environment without `applyH`

```text
`krylov_extend!()`: The environment does not define `applyH` !!
```

The Global Subspace Expansion needs $H|\psi\rangle$ for the whole state. All built-in
environments provide it. A user-defined environment must define `applyH` (see
[user-defined environments](developer/extending.md#User-defined-environments)).

### Site indices that do not match

```text
`...()`: The MPS and the `CouplingModel` have different site indices !!
```

The state and the Hamiltonian must be made from the same site indices. Each call of
`siteinds` makes new indices, even with the same arguments: call it once, and build the state,
the Hamiltonian and the operators from its result. With an `MPO` of other site indices,
ITensorMPS raises an error of its own.

### Tensors with and without QNs together

```text
`...()`: Only one of ... has QNs !!
```

The state, the Hamiltonian, the penalty states and the gates of a calculation must all have
QNs, or none of them. Build them all from the same site indices, made with or without
`conserve_qns = true`.

### A new Hamiltonian of another form

```text
`updateH!()`: `StateEnvs` was created with `...`, not with `...` !!
```

`updateH!` replaces the Hamiltonian by one of the same form, e.g., an `MPO` by an `MPO`. For a
Hamiltonian of another form, build a new `StateEnvs`. For a loop-free network, `updateH!` also
needs an orthogonality center, which every sweep leaves:

```text
`updateH!()`: The network does not have an orthogonality center !!
```

### Chunks of a `CouplingModel`

```text
`CouplingModel()`: `chunksize` must be at least 2 !!
```

The terms on the same sites are summed and compressed in chunks of `chunksize` terms. A chunk
of one term would never shrink the sum.

## Loop-free networks

### Penalty states in another symmetry sector

```text
`LFTNProjPenalty()`: The networks are in different symmetry sectors !!
```

For a loop-free network with QNs, the penalty states must be in the symmetry sector of the
network whose excited state is sought. A state in another sector has no overlap with it and
needs no penalty: leave it out of the list.

### TDVP of loop-free networks

```text
`tdvpsweep!()`: Only `nsite = 1` is available for loop-free networks (`nsite = ...` was given) !!
`getentropy()`: Not available for loop-free networks; use `entanglement_entropy(getpsi(engine), link)` !!
`fullsweep!()`: `noise` cannot be used with `time_step` !!
`fullsweep!()`: With `time_step`, every node of `sweeppath` after the first must be a neighbor of an earlier node (node ... is not) !!
```

The four messages, in order, have these causes and fixes:
 - the TDVP of a loop-free network is single-site only: leave out `nsite`, or give
   `nsite = 1`;
 - a network has no middle bond, so the sweeps record no entropy: measure it with
   `entanglement_entropy(getpsi(engine), link)`;
 - a TDVP sweep, `fullsweep!` with a `time_step`, cannot use noise: leave out `noise`;
 - the path must reach each node from a node already visited: in a `sweeppath` of your own,
   every node after the first must be a neighbor of an earlier one, as in the default path.

### A sector that the sites cannot form

```text
`...()`: The sites cannot form the sector `...` !!
```

The quantum number given as `qn` to `random_bttn` or `random_lftn` cannot be formed by the
sites, e.g., an odd $2S^z$ for an even number of spins $1/2$. ITensors stores $2S^z$ in a
`QN`, so the sector $S^z = 1$ is `QN("Sz", 2)`.

### Invalid structure of a network

```text
`random_lftn()`: Node ... is a leaf without sites !!
`random_lftn()`: `graph` has loops in it !!
`random_lftn()`: `graph` is empty or not connected !!
`random_lftn()`: The nodes `(0, n)` are reserved for the sites !!
`random_lftn()`: `LFTNNode()` is reserved for an absent node !!
`random_lftn()`: The site indices must be distinct !!
`LFTN()`: No tensor has the site ... !!
`LFTN()`: More than one tensor has the site ... !!
`LFTN()`: The index ... of node ... is neither a site nor a link (a link joins two neighbors) !!
`LFTN()`: The index ... is shared by more than two tensors !!
`LFTN()`: The index ... joins the nodes ... and ..., which are not neighbors !!
```

A valid structure is connected, has no loops, puts every site on exactly one node, and has at
least one site on every leaf (see
[building networks](lftn/tutorial_networks.md#The-structure-of-a-network)). The labels
`(0, n)` are reserved for the sites, and `LFTNNode()` for an absent node. Tensors given to
`LFTN` or `BTTN` must have a distinct index for each site and one shared index for each link.
They may have no other index, except the one tagged `"QN"`.

### A node with two legs or fewer

```text
`random_lftn()`: Node ... has only ... legs. It is redundant and can stop the bonds from growing.
```

A node with only two legs, links and sites counted together, only passes a link on. Its tensor
adds cost but no structure, and it can stop the bonds from growing. Remove it from the graph,
or give it a site.

### A node whose links cannot grow

```text
`...()`: Nodes [...] have no sites and only links of dimension 1, which the sweeps cannot enlarge.
```

`random_bttn` and `random_lftn` give this warning. The sweeps cannot make a link larger than
the product of the dimensions of the other legs of either of its two tensors. At a node
without sites, such as the nodes above the lowest layer of a binary tree, those other legs are
links. If they all have dimension 1, none of them can grow. This happens with `linkdims = 1`
and, with QNs, usually with `linkdims = 2`: each link then keeps at most two symmetry sectors,
and at a node without sites the symmetry may allow only one combination of them. Make a new
network with a large `linkdims`, such as 32 or 64, or enlarge the links by
[the Global Subspace Expansion](lftn/howto.md#Leaving-a-local-minimum-with-the-Global-Subspace-Expansion)
(`krylov_extend!`). In a symmetry sector with a single state, such as all spins up, the warning
is harmless: no link can be larger.

### Options of the subspace expansion

```text
`fullsweep!()`: `noise` needs `expand_dim > 0` !!
`fullsweep!()`: `expand_numiter=...` cannot be less than 2 for `expand_dim=...` !!
```

While the noise is on, the sweeps of a loop-free network enlarge the links by subspace
expansion, set by `expand_dim`, `max_expand_dim` and `expand_numiter` (see
[how the links grow during DMRG](lftn/advanced.md#How-the-links-grow-during-DMRG)). Noise
therefore needs `expand_dim > 0`, and an expansion needs at least two alternate updates of the
two nodes of a link. For the first message, leave out `expand_dim`, whose default is `20` when
the noise is on, or give a positive value. For the second, set `expand_numiter` to 2 or more.

### Invalid cutoff for splitting a gate

```text
`apply()`: `gate_cutoff` must be finite and nonnegative !!
```

`gate_cutoff` is the cutoff of the SVDs that split a gate across nodes (see
[applying a Trotter step](lftn/howto.md#Applying-a-Trotter-step)). Give a finite value of
zero or more. `gate_cutoff = 0.0` keeps the weak components of the gate.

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

`entanglement_entropy` and `bond_spectrum` of a loop-free network take a link between two
neighboring nodes. Find the node of a site with `sitenode`, and its neighbors with
`getgraph(psi)[node]`.

## Clifford-augmented MPS

### Expectation values that do not match the state

A Clifford-augmented MPS is $|\Psi\rangle = C^\dagger |\phi\rangle$. Its MPS part `phi` is not
the state. `measure(phi, ...)`, `entanglement_entropy(phi, ...)` and `maxlinkdim(phi)`
describe the MPS part. The expectation values of the state need the circuit:
`measure(circuit, phi, ...)` (see the
[overview of CAMPS](camps/overview.md#Things-to-know-before-you-start)).

### A CA-DMRG energy above that of plain DMRG

At the same bond dimension, CA-DMRG can end above plain DMRG. This happens when the gates of
its first sweeps were chosen for a poor approximation of the ground state, such as a random
MPS. These gates stay in the circuit. Start the search for gates later, with
`clifford_startdim` (see [Choosing the options](camps/howto.md#Choosing-the-options)).

### An MPO rebuilt after every sweep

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

CAMPS work only with the `"S=1/2"` and `"Qubit"` sites of ITensors. The sites must all be
without QNs, all conserve $S^z$, or all conserve only its parity.

### A circuit that does not fit the sites

```text
`...()`: The gate "..." does not conserve the QNs of the sites !!
`...()`: A gate of the circuit does not fit in ... sites !!
```

The circuit was made for other sites. Either it was made for sites without QNs, and its gates
change $S^z$ or its parity, or it was made for a longer chain. Use the circuit with the kind of
sites of the calculation that made it.

### Overlaps of states from unrelated calculations

```text
`inner()`: One circuit must be the start of the other !!
```

`inner(phi_a, circuit_a, phi_b, circuit_b)` applies only the gates by which one circuit extends
the other. Bring one state into the frame of the other first. For a plain MPS `psi`,
`apply(circuit, psi)` gives its MPS part in the frame of `circuit`.

## Infinite MPS

### A VUMPS run that does not converge

```text
`vumps!()`: Not converged (Galerkin error ... > ...).
`vumps!()`: Not converged (gauge of the cell not closed).
```

When the Galerkin error stays flat, two causes are known:
 - In a run without QNs, a symmetric state has degenerate singular values. A bond dimension
   that splits such a group keeps VUMPS from converging. Conserve the QNs, or change
   `maxdim`.
 - The parallel update can stall for dense states (without QNs) that break a continuous
   symmetry. Use the sequential update, the default (see
   [the parallel update](ucmps/howto.md#Using-the-parallel-update)).

A stage may also simply have too few iterations. Its `niter[k]` iterations are shared by its
two parts (see [`VUMPSParams`](@ref VUMPSParams)). About half go to the iterations before its
truncation, and the rest to the round after it. A stage whose truncation removes nothing
therefore has at most about `niter[k] / 2` iterations. Raise `niter`.

The second message appears only with `force_regauge = "every_two"` (see
[closing the gauge](ucmps/howto.md#Closing-the-gauge-of-the-cell)). A stage then converges
only in an iteration that closes the gauge. The message says that the Galerkin error fell
below the tolerance, but in an iteration that did not close the gauge.

### Bonds that cannot grow

```text
`vumps!()`: Stage ... not converged; bonds [...] below maxdim could not grow.
`vumps!()`: Stage ... converged with bonds [...] below maxdim, two-site gradient ... >= `galerkin_tol` = ...; may or may not be a problem.
```

The growth adds the directions of the two-site update of a bond, projected onto the complement
of the state. The bond cannot grow when that projection vanishes. This happens in an
eigenstate of the local terms, which some product states are. With QNs, the bond also cannot
grow when the largest degenerate group of the projection does not fit below `maxdim`. Start
from a random state, or allow more growths (`nexpand`).

The second warning says that the state may be stationary only at its present bond
dimensions. Continue with more growths or a larger `maxdim` to find out.

### A state that is not injective

```text
`...()`: State not injective (correlation length ...) !!
`...()`: State not injective (correlation length ...).
```

The state is a superposition of symmetry-broken states. Its transfer matrix has a degenerate
dominant eigenvalue, and the canonical form and the environments are not defined. Fixing the
gauge of a given cell raises the error. `vumps!` and `idmrg!` give the warning at the end of a
run. Use a cell compatible with the broken symmetry, or conserve the corresponding QN.

### A state in the middle of iDMRG sweeps

```text
`...()`: The state is in the middle of iDMRG sweeps; see `getpsi` !!
`...()`: The state is in the middle of an iDMRG sweep !!
```

After `fullsweep!` or `update_position!` by hand, `sysenv` holds the state in the form of the
sweeps, with grown environments. It then serves only further sweeps. Read the state with
`getpsi`, or finish with `idmrg!`, which brings `sysenv` back to the mixed canonical form.
Neither a new sweep nor `getpsi` can start in the middle of a sweep (see
[iDMRG sweeps by hand](ucmps/advanced.md#iDMRG-sweeps)).

### A solver for time evolution in iDMRG

```text
`...()`: iDMRG cannot use `exp_solver`, which needs a time step !!
```

`update_position!` and `fullsweep!` of a `UnitCellEnvs` solve the eigenvalue problem of iDMRG,
which has no time step. Give them `eig_solver`, or a solver of your own (see
[the sweeps and updates of iDMRG](ucmps/idmrg.md#Sweeps-and-updates)).

### A noncanonical cell after the last iDMRG sweep

```text
`idmrg!()`: Norm error ... of the cell of the last sweep > `norm_tol` = ...; the returned state, in canonical form, may differ from the state of the sweeps; may or may not be a problem.
```

The returned state is always in the mixed canonical form, built from the cell of the last
sweep. Far from convergence, it may differ from the state of the sweeps.
`galerkin_error(sysenv)` tells how close it is to a stationary point, and a few `vumps!`
iterations bring it there.

### Erratic energies of iDMRG from a random state

The guesses of the updates of iDMRG are predictions, which are poor far from convergence.
With a weak eigensolver, a poor update gives a poor guess for the next one, and the sweeps can
diverge. Keep the default `solver_krylovdim = 10` or raise it, start with a smaller `maxdim`,
or use two-site sweeps.

### Site indices of a cell

```text
`...()`: Site ... has no cell tag `c=1`; make the site indices with `unitcell_siteinds` !!
`unitcell_siteinds()`: Site ... already has a cell tag !!
`UnitCellMPS()`: The product state does not have the charge per cell given to `unitcell_siteinds` (it differs by ... in the shifted QNs) !!
```

States, Hamiltonians and operators of an infinite chain are made from the indices returned by
`unitcell_siteinds`. A product state must have the charge per cell given to `unitcell_siteinds`
(see [choosing the charge of a cell](ucmps/howto.md#Choosing-the-charge-of-a-cell)).

### A term that does not start in the cell

```text
`UnitCellMPO()`: Every term must start in the cell (sites 1 to ...): ... !!
```

Each term of an infinite chain is written once, with its first site in the cell. Sites beyond
$L$ belong to the next cells. For example, the coupling of the last site of a cell to the
first site of the next one is written `"Sz" => L, "Sz" => L + 1`, not with site 0 (see
[the Hamiltonian](ucmps/tutorial_vumps.md#The-Hamiltonian) in the VUMPS tutorial).

### A cell of one site

```text
`...()`: The cell must have at least 2 sites !!
```

VUMPS and iDMRG need a cell of at least two sites. `enlarge_cell(psi, 2)` and
`enlarge_cell(H, 2)` turn a cell of one site into a cell of two.

### Invalid VUMPS schedule

```text
`VUMPSParams()`: At least one stage is needed !!
`VUMPSParams()`: All the stages must have the same length !!
`VUMPSParams()`: `maxdim` and `galerkin_tol` must be positive !!
`VUMPSParams()`: `niter` must be at least 4 !!
`VUMPSParams()`: `nexpand`, `cutoff` and `expand_cutoff` cannot be negative !!
`VUMPSParams()`: `nexpand` of stage ... must be at most ... (the iterations before the truncation of a stage of ... iterations) !!
```

Check the values given to [`VUMPSParams`](@ref VUMPSParams). Every vector needs one entry per
stage; a number in place of a vector is used for every stage. The growths of a stage happen
during its iterations before the truncation, which are about half of `niter`. `nexpand` can
therefore be at most their number: raise `niter` or lower `nexpand`.

### No state left at a bond

```text
`...()`: No state is left at the bond right of site ...: the cut (bond dimension ..., cutoff ...) splits or removes its largest degenerate group of singular values !!
```

With QNs, ITensors keeps degenerate groups of singular values whole. A `maxdim` that would
split the largest group of a bond therefore leaves no state there. Choose a larger `maxdim`.

### Measurements of an infinite MPS

```text
`measure()`: Only `measure(psi, opstr, pos)` for an infinite MPS; otherwise measure `make_finite_mps(psi, N)`, without its first and last sites (site `j` of the chain is its site `j + 1`) !!
```

`measure` reads only single-site expectation values directly from an infinite MPS. Other
expectation values, such as correlation functions, come from a finite window (see
[measuring through a window](ucmps/howto.md#Measuring-through-a-window)).

### Warnings of the environments and the gauge fixing

```text
`...()`: Environment not converged (residual ...); may be harmless.
`...()`: Complex energy ... (Hamiltonian not Hermitian?).
`...()`: Gauge fixing not converged (residual ...).
```

The linear solve of an environment, or the gauge fixing, reached its iteration limit. Near
convergence, this is usually harmless. A complex energy means that the `OpStrings` lacks the
Hermitian conjugate of a term. The real part of the energy is kept.

## Warnings

### A complex expectation value

```text
`measure(::Float64)`: Got complex number with |imaginary part| > ....
```

`measure(Float64, ...)` returns the real part. The warning means that the imaginary part is not
negligible, e.g., because the operator is not Hermitian. Use `measure(psi, ...)` to get the
complex value.

### An entropy of a state without unit norm

```text
`entanglement_entropy()`: The state does not have unit norm; the eigenvalues are normalized.
```

The entropy is computed from the weights of the Schmidt states of a bond, which add up to the
squared norm of the state. For a state without unit norm, the weights are divided by their
sum, which gives the entropy of the normalized state. Normalize the state with `normalize!`
to avoid the warning. Rounding errors are allowed: the warning appears only when the sum
differs from 1 by more than `10 * Float64_threshold()` times the number of weights, or by more
than `1e-10`.

## Other problems

### Variable names that clash with ITensorMPS

ITensorMPS exports functions named `maxdim` and `noise`, among others. Using these names for
your own variables at the top level of a script can clash with them. Choose other names, e.g.,
`chi` and `noiselevel`, as in the examples of this documentation, or put the code in a
function or a `let` block.

### A loop that fails in a script file

```text
Assignment to `os` in soft scope is ambiguous because a global variable by the same name exists: `os` will be treated as a new local. ...
UndefVarError: `os` not defined in local scope
```

These messages come from Julia. In a script file, an assignment inside a `for` loop at the top
level, such as `os += ...`, makes `os` a new variable local to the loop, which has no value
yet. The REPL uses the global `os` instead, and the snippets of this documentation are written
for it. In a script, put the code inside `let ... end`, as in the complete programs of the
tutorials (see the [conventions](start/first_steps.md#Conventions)).

### Threads that do not speed up the calculation

[`using_threaded_loop(true)`](@ref using_threaded_loop) parallelizes only these loops: over the
terms of a `CouplingModel`, over the MPOs of a vector of MPOs, over the sites of a unit cell
(VUMPS), and over the candidate Clifford gates (CAMPS). Julia must be started with several
threads, e.g., `julia -t 8`. For a single `MPO`, `LFTNO` or `BTTNO`, use the threads of BLAS
and the block-sparse threading of ITensors instead; see
[threads over terms](start/settings.md#Threads-over-terms).
