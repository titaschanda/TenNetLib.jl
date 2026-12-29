# Choosing the parameters

The parameters of a calculation trade accuracy against time. No set of values fits every
model. This page explains what each parameter does and how to check that a result does not
depend on it. The values used in the tutorials are a reasonable start for a chain of a few
tens of sites. The schedule [`DMRGParams`](@ref) is shared by the DMRG of every kind of state:
finite MPS, loop-free networks, Clifford-augmented MPS and infinite MPS.

!!! info "Assumes"
    The chain of the tutorial [ground states with DMRG](../mps/tutorial_dmrg.md): `H`, the
    Hamiltonian; `psi0`, an initial MPS.

## Bond dimension

`maxdim` is the largest number of states kept on a bond. It sets the accuracy and the cost of
a calculation: the cost of an MPS update grows as the cube of the bond dimension. A result is
converged only when it no longer changes as `maxdim` is raised.

DMRG is faster and more stable when the bond dimension is raised in stages, from a small value
to the final one, than when it starts at the final value. Each entry of the vectors of
[`DMRGParams`](@ref) is one stage:

```julia
params = DMRGParams(; maxdim = [32, 64, 128, 256],
                    nsweeps = [4, 4, 4, 4],
                    cutoff = 1e-12)
```

Give at least one stage. All vectors must have one entry per stage, with positive
`maxdim` and `nsweeps`. Use finite, nonnegative values for `cutoff` and `noise`, and a
finite, positive divisor for `noisedecay`.

A few sweeps per stage are usually enough. To check the convergence, compare the energies and
the observables at the end of the last stages, and look at the largest truncation error of each
sweep, `swdata.maxtruncerr`, in the [`SweepData`](@ref) returned by `dmrg!`.

## Cutoff

`cutoff` is the largest total weight that a truncation may discard, i.e., the sum of the
discarded squared singular values divided by the sum of all of them. A bond keeps the smallest
number of states that respects `cutoff`, but never more than `maxdim`. A small `cutoff`, such
as `1e-12`, lets `maxdim` decide; a larger one keeps fewer states where the state is weakly
entangled. Without a `cutoff`, the value of [`Float64_threshold`](@ref), $10^{-15}$, is used.

In DMRG of a loop-free network, `cutoff` acts only during the subspace expansion, i.e., while
the noise is on.

## Noise

The noise helps DMRG leave a local minimum, and lets the bonds of single-site updates grow.
It is set per stage in `DMRGParams`:
 - `noise`: the strength at the start of the stage;
 - `noisedecay`: the noise is divided by this number after each sweep;
 - `disable_noise_after`: the noise is switched off after this many sweeps of the stage.
   Any value below `1` leaves it on.

The last sweeps of a calculation must run without noise, since the noise changes the state. A
common choice switches the noise off one sweep before the end of each stage, and runs the last
stage without noise:

```julia
params = DMRGParams(; maxdim = [32, 64, 128],
                    nsweeps = [4, 4, 4],
                    cutoff = 1e-12,
                    noise = [1e-4, 1e-6, 0.0],
                    noisedecay = 2.0,
                    disable_noise_after = [3, 3, -1])
```

The noise has a different meaning for an MPS and for a loop-free network, so the useful
values differ:
 - **MPS**: the noise is a perturbation of the reduced density matrix of each truncation. It is
   needed in single-site DMRG (`dmrg1`) for every stage that raises `maxdim`. Two-site DMRG
   (`dmrg2`) grows the bonds without it, but a small noise in the first sweeps can still help.
   The same holds for single-site and two-site iDMRG (`idmrg1`, `idmrg2`) of an infinite MPS.
 - **Loop-free network**: the noise is the norm, relative to the tensor, of the random tensors
   by which the subspace expansion pads the two tensors of a link. The links grow only while
   the noise is on, so every stage that raises `maxdim` needs noise. The named arguments
   `expand_dim`, `max_expand_dim` and `expand_numiter` set how many states the expansion adds;
   see [DMRG on a binary tree](../lftn/tutorial_dmrg.md#The-sweeps-and-the-subspace-expansion).

## Ending a stage early

With `energy_err_goal`, a stage can end early when the energy changes by less than the
given value between **two consecutive sweeps without noise in that stage**. The first
sweep without noise supplies the reference energy. For example, if the first sweep is
noisy and `disable_noise_after = 1`, the first comparison is between sweeps two and
three. A new stage starts a new comparison even if `maxdim` stays the same.

The same rule applies to CA-DMRG. For an MPS, `entropy_err_goal` tests the entanglement
entropy of the middle bond. If both goals are given, both conditions must hold.
Without a goal, each stage runs all its sweeps. iDMRG tests its goals in another way, every
`nsweeps_check` sweeps; see [the checks](../ucmps/tutorial_idmrg.md#The-checks) in the iDMRG
tutorial.

```julia
energy, psi = dmrg2(psi0, H, params; energy_err_goal = 1e-10)
```

## Excited states

The $k$-th excited state is the ground state of $H + w \sum_{i<k} |\psi_i\rangle\langle\psi_i|$.
The `weight` $w$ must be larger than $E_k - E_0$; otherwise DMRG finds one of the states
$|\psi_i\rangle$ again. `weight` has no default and must be given whenever states are
projected out.

## Time step

TDVP integrates the Schrödinger equation with a second-order method: halving the time step
`dt` reduces the error of the integration by about a factor of four. Choose `dt` so that the
results do not change when it is halved. The truncation adds a second error, controlled by
`maxdim` and `cutoff`. In real time, the entanglement usually grows with time. Once the bond
dimension reaches `maxdim`, the truncation error grows, and the results can be trusted only as
long as it stays small. The sum of the truncation errors so far,
[`totalerror(engine)`](@ref totalerror), shows when this happens.

Imaginary-time evolution toward a ground state does not need an accurate time integration,
and works with larger steps.

The single-site TDVP of a loop-free network does not truncate: `totalerror` stays zero, and the
error comes instead from the bond dimensions that the state is confined to. Check the results
against a run with larger bond dimensions, obtained with a larger `extension_maxdim` or more
frequent expansions (see
[time evolution on a binary tree](../lftn/tutorial_tdvp.md#Enlarging-the-links)). The
parameters of dynamic TDVP, which mixes single-site and two-site updates, are explained with
it in [Evolving with dynamic TDVP](../mps/howto.md#Evolving-with-dynamic-TDVP).

## Global Subspace Expansion

[`krylov_extend!`](@ref krylov_extend!(::StateEnvs{<:ProjEnv})) has four main options:
 - `extension_krylovdim` (default `3`): the number of Krylov vectors
   $H|\psi\rangle$, $H^2|\psi\rangle$ and so on;
 - `extension_applyH_maxdim` (default: the largest bond dimension of the state plus 2): the
   largest bond dimension of each Krylov vector;
 - `extension_cutoff` (default `1e-7`): the largest total weight of the Krylov vectors that
   may be left out at each bond;
 - `extension_maxdim` (default: no limit): the largest number of states added to each bond. A
   group of degenerate states is never split, so a few more or fewer states can be added.

Without `extension_maxdim`, a bond can grow by up to about `extension_krylovdim` times
`extension_applyH_maxdim` states before the next truncation, and the next sweeps become
expensive. Always give it. This matters most for a loop-free network. An update at a node
with $k$ links of bond dimension $m$ costs $m^{k+1}$ ($m^4$ in a binary tree, $m^3$ in an MPS);
the sweeps without noise bring a link back only to `maxdim`; and the sweeps of TDVP never
truncate. When to expand:
 - in DMRG: once, after the sweeps at a small bond dimension, to leave a local minimum (see
   the how-to guides of
   [finite MPS](../mps/howto.md#Leaving-a-local-minimum-with-the-Global-Subspace-Expansion) and
   of [loop-free networks](../lftn/howto.md#Leaving-a-local-minimum-with-the-Global-Subspace-Expansion));
 - in single-site TDVP of an MPS, every few time steps, followed by one sweep with
   `cutoff = 0.0` (see
   [Evolving with single-site TDVP](../mps/howto.md#Evolving-with-single-site-TDVP));
 - in TDVP of a loop-free network, every few time steps, since only the expansion enlarges the
   bonds (see [time evolution on a binary tree](../lftn/tutorial_tdvp.md#Enlarging-the-links)).

## Parameters of the other algorithms

VUMPS has its own schedule, [`VUMPSParams`](@ref VUMPSParams); see
[choosing the parameters](../ucmps/howto.md#Choosing-the-parameters) of infinite MPS. The
options of Clifford-augmented MPS, such as when the search for gates starts, are explained in
[choosing the options](../camps/howto.md#Choosing-the-options).
