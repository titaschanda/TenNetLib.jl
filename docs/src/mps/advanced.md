# How it works

This page explains how DMRG and TDVP of an MPS are built: the layers of the algorithms, the
environments that make a local update cheap, and the operators and their application. The
tutorials and how-to guides do not need it. Read it to understand what the functions do
inside, or to change what they do. The page ends with sweeps and local updates written by
hand.

The examples use the chain of the tutorial [ground states with DMRG](tutorial_dmrg.md): `N`,
`sites`, `os`, `H`, `psi0` and `params`, and a time step `dt`.

## Layers of abstraction

TenNetLib.jl is organized in layers. Each layer is public and is built from the layers below
it. A calculation can therefore be run with a single function call, or written step by
step, with any of the steps replaced by your own code. Options are named arguments, and are
passed down from the highest layer to the lowest; see the
[conventions](../start/first_steps.md#Conventions).

![Layers of abstraction](../assets/figures/layers.svg)
*The layers of TenNetLib.jl for MPS (left) and for loop-free networks (right); each layer is
built from the layers below.*

### The layers

From the top down, the layers are the following.

 - **High-level functions.** [`dmrg2`](@ref dmrg2(::MPS, ::MPO, ::DMRGParams)) and `dmrg1`
   take an initial state, a Hamiltonian and a [`DMRGParams`](@ref), and return the energy and
   the final state. For time evolution, a [`TDVPEngine`](@ref) holds the state, its
   environments, the time evolved and the sweep data.
 - **Drivers.** [`dmrg!`](@ref dmrg!(::StateEnvs{<:ProjEnv}, ::DMRGParams, ::Int)) runs the
   stages of a `DMRGParams` on a `StateEnvs`. A stage sets the number of sweeps, the bond
   dimension, the cutoff and the noise. `dmrg!` also checks the criteria for ending a stage
   early.
   [`tdvpsweep!`](@ref tdvpsweep!(::TDVPEngine{<:ProjEnv}, ::Union{Float64, ComplexF64}))
   advances a `TDVPEngine` by one time step, with one TDVP sweep.
 - **Sweeps.**
   [`fullsweep!`](@ref fullsweep!(::StateEnvs{<:ProjEnv}, ::Any, ::Int, ::SweepData))
   calls `update_position!` on every bond or site, first in one direction and then back. It
   records the data of each sweep in a [`SweepData`](@ref): the energy, the largest bond
   dimension, the entanglement entropy of the middle bond and the largest truncation error.
   [`dynamic_fullsweep!`](@ref) chooses between single-site and two-site updates at each bond.
   [`krylov_extend!`](@ref krylov_extend!(::StateEnvs{<:ProjEnv})), the Global Subspace
   Expansion, also acts on the whole state, and belongs to this level.
 - **Local updates.**
   [`update_position!`](@ref update_position!(::StateEnvs{<:ProjEnv}, ::Any, ::Int, ::Int, ::String))
   updates the state at one place with a solver: [`eig_solver`](@ref) for DMRG and
   [`exp_solver`](@ref) for TDVP. Any function with the same signature can be used as a solver;
   see [a solver of your own](../developer/extending.md#A-solver-of-your-own).
 - **State and environments.** A [`StateEnvs`](@ref) holds the state together with its
   environments, the contracted parts of $\langle\psi|H|\psi\rangle$ around the place of the
   update (see [Environments](#Environments)). It is built from the state and the Hamiltonian:
   an `MPO`, a vector of MPOs, a `CouplingModel`, or an environment of your own. The states to
   project out for excited states are added at this level.

### One calculation at several levels

At the highest level, the ground state of the [DMRG tutorial](tutorial_dmrg.md) is a single
call:

```julia
H = MPO(os, sites)

energy, psi = dmrg2(psi0, H, params)
```

One level down, `dmrg2` builds a [`StateEnvs`](@ref) and runs
[`dmrg!`](@ref dmrg!(::StateEnvs{<:ProjEnv}, ::DMRGParams, ::Int)) on it. Written out, the
same calculation reads:

```julia
sysenv = StateEnvs(psi0, H)
swdata = dmrg!(sysenv, params, 2)

energy = swdata.energy[end]
psi = getpsi(sysenv)
```

At this level, the calculation can be continued with other parameters; see
[continuing a calculation](howto.md#Continuing-a-calculation-with-other-parameters).

Below `dmrg!`, single sweeps and single local updates can be called directly, with
[`fullsweep!`](@ref fullsweep!(::StateEnvs{<:ProjEnv}, ::Any, ::Int, ::SweepData)) and
[`update_position!`](@ref update_position!(::StateEnvs{<:ProjEnv}, ::Any, ::Int, ::Int, ::String)),
as shown [below](#Writing-sweeps-and-local-updates-by-hand). The high-level functions do all
of this by themselves. The lower levels are needed only to change what happens inside a
calculation.

## Environments

DMRG and TDVP change the state at one place at a time: two neighboring sites or one site. For
each such update, they need the effective Hamiltonian $H_{\mathrm{eff}}$ at that place. It is
the network $\langle\psi|H|\psi\rangle$ with the tensors being updated taken out. The rest of
the network is contracted into a few tensors, the environments. The environments are kept
from one update to the next, so that an update costs a few contractions instead of a
contraction of the whole network.

For an MPS and an MPO, the network $\langle\psi|H|\psi\rangle$ is cut at site $j$ into three
parts: the sites to the left of $j$, the site $j$, and the sites to the right of $j$. In the
figures of this section, $|\psi\rangle$ is drawn on top with its physical legs pointing down,
$H$ in the middle, and $\langle\psi|$ at the bottom.

![The network cut at site j](../assets/figures/mps_env.svg)
*The network $\langle\psi|H|\psi\rangle$ of an MPS and an MPO, cut at site $j$ into the left
part, site $j$ and the right part.*

The left part, contracted into one tensor, is the left environment $L_{j-1}$. The right part
is the right environment $R_{j+1}$. Each environment has three legs: a link of $|\psi\rangle$,
a link of $H$, and a link of $\langle\psi|$. The effective Hamiltonian at site $j$ consists of
$L_{j-1}$, the MPO tensor $W_j$ and $R_{j+1}$. It is applied to a tensor $v$ (red) that takes
the place of the MPS tensor at site $j$. The result is a new tensor, whose indices are the open
legs at the bottom:

![The effective Hamiltonian at site j](../assets/figures/mps_heff.svg)
*The effective Hamiltonian at site $j$, made of the environments $L_{j-1}$, $R_{j+1}$ and the
MPO tensor $W_j$, applied to the tensor $v$ that replaces the MPS tensor. The open legs at the
bottom are the indices of $H_{\mathrm{eff}}\, v$; the purple lines are the links of the MPO.*

The eigensolver of DMRG and the exponentiation of TDVP only ever need this product
$H_{\mathrm{eff}}\, v$, many times per update. For a two-site update, $v$ spans the sites $j$
and $j+1$, and the product contains $L_{j-1}$, $W_j$, $W_{j+1}$ and $R_{j+2}$.

When the update moves on from site $j$ to site $j+1$, the new left environment is the old one
with the column of site $j$ added:
```math
L_j = L_{j-1} \cdot \left(\psi_j,\, W_j,\, \psi_j^\dagger\right) .
```
This is a single contraction. The right environment $R_{j+2}$ is still known from the sweep in
the other direction. In this way, each environment is computed once per half sweep.

[`StateEnvs`](@ref) chooses the type of environment from the form of the Hamiltonian:

| Hamiltonian | Environment |
|:------------|:------------|
| `MPO` | `ProjMPO` of ITensorMPS |
| `Vector{MPO}` | [`ProjMPOSum2`](@ref): one environment for each MPO |
| `CouplingModel` | [`ProjCouplingModel`](@ref): one environment for each term that crosses the bond |
| with penalty states | [`ProjPenalty`](@ref) around one of the above |

An environment of your own can take the place of these; see
[user-defined environments](../developer/extending.md#User-defined-environments).

## Keeping the environments valid

The sweeps keep the MPS in canonical form: every tensor is an isometry except one, the
orthogonality center. The tensors to its left are left-orthogonal, and those to its right are
right-orthogonal. Norms and local expectation values then need only the tensors around the
center, so `measure`, `entanglement_entropy` and `bond_spectrum` first move the center to
where they need it.

An environment is a contraction of tensors of the state, and it is valid only as long as these
tensors do not change. The functions of TenNetLib.jl keep track of this. A local update
changes only the tensors at the orthogonality center, and moving the center changes only the
tensors on its way. The environments that contain a changed tensor are discarded, and
computed again when they are next needed.

The `StateEnvs` does not track changes made to `sysenv.psi` directly. The rest of this
section shows the safe way to measure the state, to move its orthogonality center, to change
its tensors and to change the Hamiltonian. The snippets assume a `StateEnvs` `sysenv` of the
Heisenberg chain of the [DMRG tutorial](tutorial_dmrg.md), with site indices `sites`.

To measure the state, take a copy with [`getpsi`](@ref getpsi(::StateEnvs)). Measuring
`sysenv.psi` itself moves its orthogonality center, which is a change.

```julia
psi = getpsi(sysenv)
sz = measure(Float64, psi, "Sz")
```

The copy is shallow: it shares its tensors with the state inside. `measure` and
`orthogonalize!` replace tensors, and are safe on it. `normalize!` of an `MPS` rescales a
tensor in place, so call it on a `deepcopy`.

To move the orthogonality center to the site `pos`, use
[`move_center!(sysenv, pos)`](@ref move_center!(::StateEnvs{<:ProjEnv}, ::Int)). It moves the
center and discards the environments that the move invalidates.
`orthogonalize!(sysenv.psi, pos)` would move the center without discarding the outdated
environments.

```julia
move_center!(sysenv, 10)
```

After any other change of `sysenv.psi`, call `move_center!` with `recalc_env = true`. It
discards all environments, which are then computed again at the next update. For example,
the code below changes `sysenv.psi` in place by a single-site gate at the orthogonality
center:

```julia
move_center!(sysenv, 10)

Sz10 = op("Sz", sites, 10)
gate = exp(-0.1im * Sz10)
sysenv.psi[10] = noprime(gate * sysenv.psi[10])

move_center!(sysenv, 10; recalc_env = true)
```

This gate changes only the tensor at the center, which no environment contains, so here
`recalc_env = true` is not strictly needed. It is needed as soon as a tensor away from the
center changes. Usually it is simpler to change a copy, for example with `apply` on
`getpsi(sysenv)`, and build a new `StateEnvs` from it.

To change the Hamiltonian, use
[`updateH!(sysenv, H)`](@ref updateH!(::StateEnvs{<:ProjEnv}, ::Any)). It replaces the
Hamiltonian and recomputes all environments.

## Operators and their application

### Matrix product operators

A matrix product operator (MPO) has one tensor on each site. Each tensor carries the two
indices of its site, the incoming and the outgoing one, drawn as a double leg. It is joined to
its neighbors by the links of the operator:

![A matrix product operator](../assets/figures/op_mpo_alone.svg)
*A matrix product operator. The double lines are the pairs of site indices; the links have
dimension $D$.*

The dimension $D$ of a link depends on the number of terms that cross it.
[`MPO(os, sites)`](@ref ITensorMPS.MPO(::OpStrings{Float64}, ::Vector{Index{Int}})) builds the
MPO from an `OpStrings`. It arranges the coefficients of these terms in a matrix for each
link, and compresses the matrix by an SVD. Singular values that are numerically zero are
dropped. `cutoff` and `maxdim` compress the MPO further, at the price of an approximate
operator (see [compressing an MPO](../start/hamiltonians.md#Compressing-an-MPO)).

The result is equivalent to `MPO(::OpSum, sites)` of ITensorMPS, and works with all the
functions of ITensorMPS. With QNs, the terms of an MPO must all have the same flux.

### Applying an MPO to an MPS

The product $H|\psi\rangle$ is again an MPS. On every site, the tensor of the MPO and the
tensor of the MPS are contracted over the site index. On every bond, the link of the state, of
dimension $\chi$, and the link of the operator, of dimension $D$, become one link of dimension
$\chi D$:

![An MPO applied to an MPS](../assets/figures/op_mpo.svg)
*An MPO applied to an MPS. The product is an MPS with links of dimension $\chi D$.*

The links of the product are then compressed to the bond dimension set by `maxdim` and
`cutoff`. The product is computed by `apply` of ITensorMPS. Its default algorithm,
`alg = "densitymatrix"`, compresses the product without forming it. `alg = "naive"` forms the
exact product and compresses it afterwards.

```julia
neel = [isodd(n) ? "Up" : "Dn" for n = 1 : N]
psi = random_mps(sites, neel; linkdims = 16)

Hpsi = apply(H, psi; maxdim = 64, cutoff = 1e-12)

# <psi|H|psi>, without forming H|psi>
E = real(inner(psi', H, psi))
```

### A `CouplingModel` and an MPS

A `CouplingModel` has no tensor network of its own.
[`applyH`](@ref applyH(::CouplingModel, ::MPS)) computes an approximation of $H|\psi\rangle$
directly from the terms, by a randomized method, and returns it as an MPS. Its accuracy is set
by `maxdim`, by the number `oversample` of extra random states, and by `sketch_cutoff`, the
cutoff of the SVDs that build its basis:

```julia
Hc = CouplingModel(os, sites)
Hpsi = applyH(Hc, psi; maxdim = 64)
```

### Fermionic operators

The conversion of an `OpStrings` to an operator adds the Jordan-Wigner string of every
fermionic operator, and so does `measure` (see
[fermions in the Hubbard chain](tutorial_fermions.md)).
[`bosonize`](../base/opstrings.md#Fermions) makes this transformation explicit. It returns the
sign of the reordering, and the operators with their strings, sorted by site:

```julia
sites8 = siteinds("Electron", 8)
phase, ops = bosonize(["Cup" => 5, "Cdagup" => 2], sites8)
```

Here $c_{5\uparrow} c^\dagger_{2\uparrow} = -c^\dagger_{2\uparrow} c_{5\uparrow}$, and `phase`
is the sign of this reordering. `ops` lists `"Cdagup * F"` on site 2, `"F"` on sites 3 and 4,
and `"Cup"` on site 5. This is the operator $c^\dagger_{2\uparrow} c_{5\uparrow}$ written with
local operators only. A product with an odd number of fermionic operators has no such form.
`bosonize`, `measure` and the conversion of an `OpStrings` raise an error for it.

### Gates

A gate is an `ITensor` on a few sites, applied to an MPS by `apply` of ITensorMPS:

```julia
# exp(-i h dt) for the bond between sites 3 and 4
h = op("Sz", sites, 3) * op("Sz", sites, 4) +
    0.5 * op("S+", sites, 3) * op("S-", sites, 4) +
    0.5 * op("S-", sites, 3) * op("S+", sites, 4)
gate = exp(-im * dt * h)

psi = apply(gate, psi; cutoff = 1e-12)
```

A gate is applied as it is given, so a fermionic gate must contain its Jordan-Wigner strings
(see
[applying a fermionic operator as a gate](../start/hamiltonians.md#Applying-a-fermionic-operator-as-a-gate)).

## Writing sweeps and local updates by hand

### One sweep at a time

`dmrg!` is a loop over
[`fullsweep!`](@ref fullsweep!(::StateEnvs{<:ProjEnv}, ::Any, ::Int, ::SweepData)), which runs
one sweep, from left to right and back. Its second argument is the solver of the local
problems. For DMRG, this is [`eig_solver`](@ref), which finds the lowest eigenvector. The
options of the solver, such as `solver_tol`, are given as named arguments (see
[the options of the built-in solvers](../start/settings.md#Options-of-the-built-in-solvers)).

With `fullsweep!`, the parameters can change from sweep to sweep in any way, including ways
that `DMRGParams` cannot express. Here the noise decreases as the inverse of the sweep number
and is switched off after five sweeps:

```julia
sysenv = StateEnvs(psi0, H)
swdata = SweepData()
for sweep = 1 : 10
    noiselevel = sweep <= 5 ? 1e-4 / sweep : 0.0
    fullsweep!(sysenv, eig_solver, 2, swdata; maxdim = 128, cutoff = 1e-12,
               noise = noiselevel)
end
```

### One local update at a time

A sweep is in turn a loop over
[`update_position!`](@ref update_position!(::StateEnvs{<:ProjEnv}, ::Any, ::Int, ::Int, ::String)),
which updates the bond between sites `j` and `j + 1` (`nsite = 2`) or the site `j`
(`nsite = 1`). The last argument says where the orthogonality center goes after the update.
With `"left"`, the updated tensor on the left becomes left-orthogonal, and the center moves to
the right, as in a sweep from left to right. With `"right"`, the center moves to the left.

Here the sweeps are written out, with a bond dimension that grows from sweep to sweep. `dmrg2`
with one sweep per stage does the same:

```julia
sysenv = StateEnvs(psi0, H)
for sweep = 1 : 10
    chi = min(16 * sweep, 128)

    # from left to right
    for j = 1 : N - 1
        update_position!(sysenv, eig_solver, j, 2, "left";
                         maxdim = chi, cutoff = 1e-12)
    end

    # from right to left
    for j = N - 1 : -1 : 1
        update_position!(sysenv, eig_solver, j, 2, "right";
                         maxdim = chi, cutoff = 1e-12)
    end
end
```

The positions can be updated in any order: if the orthogonality center is somewhere else,
`update_position!` moves it there first.

### Time evolution by hand

`tdvpsweep!` calls `fullsweep!`, or [`dynamic_fullsweep!`](@ref), with the solver
[`exp_solver`](@ref) and half of the time step in each direction.

When a `time_step` is given, these sweeps also perform the backward steps of TDVP. After each
forward update, the tensor that is passed on to the next site is evolved backward in time by
the same step, as the projector-splitting integrator of TDVP requires. The named argument
`reverse_step` switches these backward steps on. With a `time_step`, it is `true` by default.
Noise cannot be used together with the backward steps.

Written by hand, the evolution of the [TDVP tutorial](tutorial_tdvp.md) reads:

```julia
sysenv = StateEnvs(psi0, H)
swdata = SweepData()
for step = 1 : 100
    # each half sweep evolves by time_step: half of the full step
    fullsweep!(sysenv, exp_solver, 2, swdata; time_step = -0.5im * dt, maxdim = 128,
               cutoff = 1e-12)
end

psi = getpsi(sysenv)
```

A `TDVPEngine` can also be made from an existing `StateEnvs`, for example one with an
environment of your own, to continue the calculation:

```julia
engine = TDVPEngine(sysenv)
```
