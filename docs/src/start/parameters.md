# Choosing the parameters

This page explains what each parameter does, and how to check that a result does not depend
on it. Read it before you set up a calculation of your own. The parameters trade accuracy
against time, and no set of values fits every model. The values used in the tutorials are a
reasonable start for a chain of a few tens of sites.

The schedule [`DMRGParams`](@ref) is shared by the DMRG of every kind of state: finite MPS,
loop-free networks, Clifford-augmented MPS and infinite MPS.

!!! info "Assumes"
    The chain of [a first calculation](first_steps.md#A-first-calculation): `H`, the
    Hamiltonian; `psi0`, an initial MPS.

## Bond dimension

`maxdim` is the largest number of states kept on a bond. It sets the accuracy and the cost of
a calculation: the cost of an MPS update grows as the cube of the bond dimension. A result is
converged only when it no longer changes as `maxdim` is raised.

Raising the bond dimension in stages, from a small value to the final one, makes DMRG faster
and more stable than starting at the final value. Each entry of the vectors of
[`DMRGParams`](@ref) is one stage:

```julia
params = DMRGParams(; maxdim = [32, 64, 128, 256],
                    nsweeps = [4, 4, 4, 4],
                    cutoff = 1e-12)
```

`maxdim` and `nsweeps` are vectors with one positive entry per stage, and there must be at
least one stage. The other parameters are either one number for all stages or a vector with
one entry per stage. `cutoff` and `noise` must be finite and nonnegative, and `noisedecay`
finite and positive.

A few sweeps per stage are usually enough. To check the convergence, compare the energies and
the observables at the end of the last stages. Look also at the largest truncation error of
each sweep. It is printed after each sweep, and stored in the field `maxtruncerr` of the
[`SweepData`](@ref) that [`dmrg!`](@ref dmrg!(::StateEnvs{<:ProjEnv}, ::DMRGParams, ::Int))
returns.

## Cutoff

`cutoff` is the largest total weight that a truncation may discard: the sum of the discarded
squared singular values, divided by the sum of all of them. A bond keeps the smallest number
of states that respects `cutoff`, but never more than `maxdim`. A small `cutoff`, such as
`1e-12`, lets `maxdim` decide. A larger one keeps fewer states where the state is weakly
entangled. Without a `cutoff`, the default is [`Float64_threshold`](@ref), $10^{-15}$.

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
common choice for two-site DMRG switches the noise off one sweep before the end of each stage,
and runs the last stage without noise:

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
 - **Loop-free network**: the subspace expansion pads the two tensors of a link with random
   tensors. The noise is the norm of each random tensor, relative to the tensor it pads. The
   links grow only while the noise is on, so every stage that raises `maxdim` needs noise. The
   added states carry only a small weight, which the truncation with `cutoff` can remove right
   away: with `cutoff = 1e-12`, a noise of `1e-7` lets no link grow, while a noise of `1e-5`
   does. The named arguments `expand_dim` and `max_expand_dim` set how many states the
   expansion adds. `expand_numiter` sets the number of alternate updates of the two nodes of
   the link. See
   [how the links grow during DMRG](../lftn/advanced.md#How-the-links-grow-during-DMRG).

## Ending a stage early

With `energy_err_goal`, a stage ends early once the energy changes by less than the given
value between **two consecutive sweeps without noise in that stage**:

```julia
energy, psi = dmrg2(psi0, H, params; energy_err_goal = 1e-10)
```

The first sweep without noise supplies the reference energy. For example, if the first sweep
is noisy and `disable_noise_after = 1`, the first comparison is between sweeps two and three.
A new stage starts a new comparison, even if `maxdim` stays the same. Without a goal, each
stage runs all its sweeps.

For an MPS, `entropy_err_goal` tests the entanglement entropy of the middle bond in the same
way. If both goals are given, both conditions must hold. CA-DMRG follows the same rule for
`energy_err_goal`. It does not accept `entropy_err_goal`, since its gates lower the entropy
from sweep to sweep. iDMRG tests its goals in another way, every `nsweeps_check` sweeps (see
[the checks](../ucmps/tutorial_idmrg.md#The-checks) in the iDMRG tutorial).

## Excited states

The $k$-th excited state is the ground state of
$H + w \sum_{i<k} |\psi_i\rangle\langle\psi_i|$. The `weight` $w$ must be larger than
$E_k - E_0$. Otherwise, DMRG finds one of the states $|\psi_i\rangle$ again. `weight` has no
default and must be given whenever states are projected out (see
[finding excited states](../mps/howto.md#Finding-excited-states)).

## Time step

TDVP integrates the Schrödinger equation with a second-order method: halving the time step
`dt` reduces the error of the integration by about a factor of four. Choose `dt` so that the
results do not change when it is halved. Imaginary-time evolution toward a ground state does
not need an accurate time integration, and works with larger steps.

The truncation adds a second error, controlled by `maxdim` and `cutoff`. In real time, the
entanglement usually grows with time. Once the bond dimension reaches `maxdim`, the truncation
error grows, and the results can be trusted only as long as it stays small.
[`totalerror(engine)`](@ref totalerror) shows when this happens: it is the sum of the largest
truncation error of each sweep so far.

The single-site TDVP of a loop-free network does not truncate, so `totalerror` stays zero. Its
error comes instead from the bond dimensions that the state is confined to. Only the
[Global Subspace Expansion](#Global-Subspace-Expansion) enlarges them. Check the results
against a run with larger bond dimensions, obtained with a larger `extension_maxdim` or more
frequent expansions (see
[time evolution on a binary tree](../lftn/tutorial_tdvp.md#Enlarging-the-links)).

The parameters of dynamic TDVP, which mixes single-site and two-site updates, are explained
with it in [Evolving with dynamic TDVP](../mps/howto.md#Evolving-with-dynamic-TDVP).

## Global Subspace Expansion

The Global Subspace Expansion,
[`krylov_extend!`](@ref krylov_extend!(::StateEnvs{<:ProjEnv})), adds new basis states to
every bond without changing the state. It is used in three places:
 - in DMRG: once, after the sweeps at a small bond dimension, to leave a local minimum (see
   the how-to guides of
   [finite MPS](../mps/howto.md#Leaving-a-local-minimum-with-the-Global-Subspace-Expansion) and
   of [loop-free networks](../lftn/howto.md#Leaving-a-local-minimum-with-the-Global-Subspace-Expansion));
 - in single-site TDVP of an MPS, every few time steps, followed by one sweep with
   `cutoff = 0.0` (see
   [Evolving with single-site TDVP](../mps/howto.md#Evolving-with-single-site-TDVP));
 - in TDVP of a loop-free network, every few time steps, since only the expansion enlarges the
   bonds (see [time evolution on a binary tree](../lftn/tutorial_tdvp.md#Enlarging-the-links)).

It has four main options:
 - `extension_krylovdim` (default `3`): the number of Krylov vectors
   $H|\psi\rangle$, $H^2|\psi\rangle$ and so on, from which the new states are taken;
 - `extension_applyH_maxdim` (default: the largest bond dimension of the state plus 2): the
   largest bond dimension of each Krylov vector;
 - `extension_cutoff` (default `1e-7`): the largest total weight of the Krylov vectors that
   may be left out at each bond;
 - `extension_maxdim` (default: no limit): the largest number of states added to each bond.
   With QNs, a group of degenerate states is never split, so a few more or fewer states can be
   added.

Without `extension_maxdim`, a bond can grow by up to about `extension_krylovdim` times
`extension_applyH_maxdim` states before the next truncation, and the next sweeps become
expensive. Always give it. This matters most for a loop-free network, for three reasons:
 - an update at a node with $k$ links of bond dimension $m$ costs $m^{k+1}$: $m^4$ in a binary
   tree, against $m^3$ in an MPS;
 - the sweeps without noise truncate a link only down to `maxdim`;
 - the sweeps of TDVP never truncate.

## Parameters of the other algorithms

VUMPS has its own schedule, [`VUMPSParams`](@ref VUMPSParams); see
[choosing the parameters](../ucmps/howto.md#Choosing-the-parameters) of infinite MPS. The
options of Clifford-augmented MPS, such as when the search for gates starts, are explained in
[choosing the options](../camps/howto.md#Choosing-the-options).
