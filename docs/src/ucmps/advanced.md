# How it works

This page explains the layers of the algorithms, how the infinite MPS of TenNetLib.jl are
stored, how the Hamiltonian is written as an infinite MPO, how the environments are computed,
what VUMPS and iDMRG do at each step, and how to write their loops by hand. The tutorials and
how-to guides do not need it.

The examples use the chain of the tutorial [ground states with VUMPS](tutorial_vumps.md):
`L`, the size of the cell; `H`, the Heisenberg chain as a `UnitCellMPO`; and `psi0`, an
initial state.

## Layers of abstraction

The functions of infinite MPS, for VUMPS and for iDMRG, form the same layers as those of a
finite MPS (see [How it works for MPS](../mps/advanced.md#Layers-of-abstraction)). From the
top down, the layers are the following.

 - **High-level functions.** `vumps`, `idmrg2` and `idmrg1` return the energy per site and
   the final state.
 - **Drivers.** [`vumps!`](@ref vumps!(sysenv::UnitCellEnvs, params::VUMPSParams)) runs the
   stages of a `VUMPSParams`, and
   [`idmrg!`](@ref idmrg!(sysenv::UnitCellEnvs, params::DMRGParams, nsite::Int)) runs the
   stages of a `DMRGParams`.
 - **Iterations and sweeps.**
   [`vumps_iteration!`](@ref vumps_iteration!(sysenv::UnitCellEnvs)) is one iteration of
   VUMPS over the cell. Between iterations, `subspace_expand!` and `truncate!` grow and
   truncate the bonds.
   [`fullsweep!`](@ref fullsweep!(sysenv::UnitCellEnvs, solver, nsite::Int, swdata::SweepData))
   is one sweep of iDMRG.
 - **Local updates.**
   [`vumps_update_site`](@ref vumps_update_site(sysenv::UnitCellEnvs, pos::Int)) gives the
   new tensors of one site, and
   [`update_position!`](@ref update_position!(sysenv::UnitCellEnvs, solver, pos::Int, nsite::Int, ortho::String))
   makes one update of iDMRG.
 - **State and environments.** A [`UnitCellEnvs`](@ref UnitCellEnvs) holds a `UnitCellMPS`
   together with its environments for a `UnitCellMPO`.

## The state

The tensors of a cell are stored in the *mixed canonical form*: the left-canonical
tensors $A_L^i$, the right-canonical tensors $A_R^i$, and the bond tensors $C^i$ on the bond
right of each site $i$, with
```math
A_L^i C^i = C^{i-1} A_R^i \equiv A_C^i , \qquad \lVert C^i \rVert = 1 .
```
Here $A_C^i$ is the *center* tensor of site $i$. The state can be written with its
orthogonality center on any site $i$, as $\cdots A_L A_L\, A_C^i\, A_R A_R \cdots$, or on any
bond $i$, as $\cdots A_L\, C^i\, A_R \cdots$. The singular values of $C^i$ are the Schmidt
coefficients of the cut at that bond, so the entanglement of the half-infinite chain is read
off directly from the state.

![The mixed canonical form](../assets/figures/ucmps_canonical.svg)
*The conditions of the mixed canonical form: the left-canonical $A_L$ (green), the
right-canonical $A_R$ (blue), and the center $A_C$ (red), written with the bond tensor $C$
(orange) on either side. A bar is the complex conjugate.*

The *transfer matrix* of one cell is the product of $A_L \otimes \bar A_L$ over the sites of
the cell. It has the eigenvalue 1, with the identity as its left eigenvector. A state is
*injective* when this eigenvalue is not degenerate and no other eigenvalue has magnitude 1.
The next eigenvalue $\lambda_2$ then gives the correlation length $\xi = -L / \ln |\lambda_2|$
in sites.

A state that is not injective, a superposition of symmetry-broken states, has no unique
canonical form or environments. When TenNetLib.jl fixes the gauge of a given cell, it raises
an error for such a state. At the end of a run, it gives a warning instead.

Only the tensors of cell 1 are stored. Every site and link index carries the tag `"c=n"` of
its cell. The tensors of any other cell are obtained by changing the cell tags, keeping the
index ids. The fields `AL`, `AR` and `C` of a [`UnitCellMPS`](@ref UnitCellMPS) are
[`CellVector`](@ref CellVector)s, which do this on access. `psi.AL[n]` is the tensor of site
`n` of the chain, for any integer `n`: `psi.AL[0]` is the last tensor of cell 0, and
`psi.AL[L + 1]` the first tensor of cell 2.

The link right of site $i$ in cell $n$ is tagged `"Link,c=n,l=i"`. Every bond has two links
with different ids:
 - one in the basis of $A_L$, shared by $A_L^i$ and $C^i$;
 - one in the basis of $A_R$, shared by $C^i$ and $A_R^{i+1}$.

Link indices are always found as the indices shared by two tensors, never by their tags
alone.

With QNs, the tensor left of a bond holds its link with the arrow `In`, and all tensors have
zero flux. A cell with a nonzero charge is made neutral by shifting the QN labels of the site
indices, which `unitcell_siteinds` does.

**Gauge fixing.** Given the tensors $A^i$ of a cell in any gauge, the left-canonical tensors
follow from positive QR decompositions, $C^{i-1} A^i = A_L^i C^i$, iterated around the cell
until $C^\dagger C$ at the cell edge no longer changes. Each round after the first restarts
from the dominant eigenvector of the transfer matrix that mixes $A$ and $A_L$. This
eigenvector is found by an Arnoldi method, which makes the iteration fast also for critical
states. The right-canonical tensors and the bond tensors then follow in the same way from LQ
decompositions. The default tolerance is `10 * Float64_threshold()`.

**Truncation.** `truncate!` cuts the singular values of every bond tensor
$C^i = U^i S^i V^{i\dagger}$ with `cutoff` and `maxdim`. It then projects the cell onto the
kept states, $A^i = U^{i-1\,\dagger} A_L^i U^i$, and fixes the gauge again.

## The infinite MPO

A translation-invariant Hamiltonian is written as an infinite MPO whose links carry
*channels*:
 - the identity channel: no term has started yet;
 - the complete channel: a term has been completed to the left;
 - the part channels: a term has started to the left of the bond and continues to its right.

On each bond, the terms that cross it define a coefficient matrix, the same in every cell. It
has one row per distinct left part and one column per distinct right part. Its singular value
decomposition gives the part channels of the bond, as for the finite `MPO` built from
`OpStrings` (see [operators](../mps/advanced.md#Operators-and-their-application)). The
decomposition is done per QN block, and truncated with the `cutoff` and `maxdim` of
[`UnitCellMPO`](@ref UnitCellMPO(os::OpStrings{T}, sites::Vector{I}) where {T <: Number, I <: Index}).

The identity and complete channels are never mixed with the parts. Compressing long-range
couplings with a cutoff, for example exponentially decaying ones, produces part channels that
return to themselves.

## Environments

The left environment $G_L^i$ on the bond right of site $i$ is the contraction of the whole
left half of $\langle\psi|H|\psi\rangle$ with $A_L$. The right environment $G_R^i$ is that of
the right half with $A_R$. For an infinite chain, they are fixed points of the transfer matrix
with the MPO, up to the energy, which grows by the energy per cell with every transfer.

![The fixed-point equation of the left environment](../assets/figures/ucmps_envs.svg)
*The fixed-point equation of the left environment at the cell edge ($L = 2$): one transfer
through the cell with the MPO gives it back, plus the energy per cell $e$ in the complete
channel.*

The channel structure turns this into a sequence of small problems. In the left environment,
the identity channel is the identity matrix, since $A_L$ is left-canonical. The part channels
are exact after a few transfers, since a part never returns to itself in an MPO compressed
without loss. With a compressed tail, they come from a linear solve. The complete channel $x$
solves
```math
x - T_L(x) + \mathrm{tr}(x \rho)\, \mathbb{1} = Y - e\, \mathbb{1} ,
```
where $T_L$ is the transfer matrix of $A_L$, $\rho = C^L C^{L\dagger}$ its right fixed point,
$Y$ the complete channel of one transfer of the other channels, and $e = \mathrm{tr}(Y \rho)$
the energy per cell. The rank-one term removes the fixed point of $T_L$, which makes the
system nonsingular. The system is solved by GMRES, started from the previous environment.

The right environments are the mirror image. The effective Hamiltonians of a site, of a bond
and of two sites are built from these environments as for a finite MPS (see
[environments](../mps/advanced.md#Environments)).

## One iteration of VUMPS

VUMPS looks for a stationary point of the energy. At such a point, the center tensor $A_C^i$
of every site and the bond tensor $C^i$ of every bond are the lowest eigenvectors of their
effective Hamiltonians, built from the environments above. They also agree with the canonical
tensors:
```math
H_{A_C}^i A_C^i = E_{A_C} A_C^i , \qquad H_C^i C^i = E_C C^i , \qquad
A_C^i = A_L^i C^i = C^{i-1} A_R^i .
```
An iteration solves these eigenvalue problems for every site, with the current environments,
starting from the current tensors. The new $A_C$ and $C$ are not exactly consistent. The new
canonical tensors are made from them, ideally as the closest ones:
```math
A_L^i = \operatorname*{argmin}_{A_L^\dagger A_L = \mathbb{1}} \lVert A_C^i - A_L C^i \rVert ,
\qquad
A_R^i = \operatorname*{argmin}_{A_R A_R^\dagger = \mathbb{1}} \lVert A_C^i - C^{i-1} A_R \rVert .
```
The option `regauge_alg` chooses how the canonical tensors are made. With `"polar"`,
$A_L = U_{A_C} U_C^\dagger$ comes from polar decompositions. The default, `"qr"`, is cheaper:
$A_L = Q_{A_C} Q_C^\dagger$ comes from positive QR decompositions. Both are equal to the
minimizer at convergence. Each eigenvector gets the phase that makes its overlap
with the previous tensor real and positive, so that the tensors of the cell agree.

The sequential update, the default, updates the sites one after the other, with new
environments before each. The parallel update solves all the sites with the same
environments, and then fixes the gauge of the whole cell.

**The Galerkin error.** The distance from a stationary point is measured by the Galerkin
error, which [`galerkin_error`](@ref galerkin_error(sysenv::UnitCellEnvs)) computes:
```math
\varepsilon_G = \max_i \, \lVert (\mathbb{1} - A_L^i A_L^{i\dagger})\, H_{A_C}^i A_C^i \rVert .
```
It is the norm of the part of $H_{A_C} A_C$ outside the span of $A_L$, the largest over the
sites of the cell. This part is the gradient of the energy in the tangent space, and it
vanishes at a stationary point. The Galerkin error is absolute, in units of energy: it scales
with the Hamiltonian, and does not change when a constant is added to it.

**Tolerances.** Inside `vumps!`, the tolerances of an iteration follow two numbers: the
Galerkin error $\varepsilon_G$ of the state it starts from, and the number $n$ of iterations
so far in the run,
```math
\mathrm{tol} = \mathrm{clamp}\!\left( f \frac{\varepsilon_G}{\sqrt{\max(n, 1)}},\ 10\,\theta,\ 10^{-4} \right) ,
```
with $\theta$ = [`Float64_threshold()`](@ref Float64_threshold). The factor $f$ is $10^{-3}$
for the eigensolver, $10^{-4}$ for the environments and $10^{-6}$ for the gauge fixing. A
given `solver_tol`, `envs_tol` or `gauge_tol` replaces the formula. Far from convergence,
solving the local problems to machine precision is wasted effort. A fixed loose tolerance, on
the other hand, stalls the Galerkin error near that tolerance.

**Growth.** At a fixed bond dimension, VUMPS converges to a stationary point at that bond
dimension. `subspace_expand!` adds new directions to every bond, with zero weight. They are
the dominant singular vectors $U$, $V$ of $X$: the two-site effective Hamiltonian applied to
the current two-site tensor and projected onto the complement of the state on both sides,
```math
X = (\mathbb{1} - A_L^i A_L^{i\dagger})\, H_2^i \left( A_C^i A_R^{i+1} \right)
    (\mathbb{1} - A_R^{i+1\,\dagger} A_R^{i+1}) .
```
The state, its canonical form and its energy do not change, and the next iterations fill the
new directions. A bond does not grow where $X$ vanishes, for example in an eigenstate of the
local terms.

## The schedule of `vumps!`

[`vumps!`](@ref vumps!(sysenv::UnitCellEnvs, params::VUMPSParams)) runs the stages of a
[`VUMPSParams`](@ref VUMPSParams). The `niter[k]` iterations of stage $k$ are split in two:
 - at most $n_B$, about half of them, before the truncation of the stage;
 - at most $n_R$, the rest, in the round after the truncation. This round follows only a
   truncation that removed states.

A bond is *cut* when the truncation of the stage removed states there and left it below
`maxdim[k]`. Only a cut shows that the state needs fewer states than `maxdim[k]`.

![One stage of vumps!](../assets/figures/ucmps_schedule.svg)
*One stage of `vumps!`. The run ends after the last stage, or earlier when the truncation
removed states, the round after it converged, and every bond is cut.*

`vumps!` warns when:
 - the iterations of a stage before its truncation have not converged, and a bond below
   `maxdim[k]` got nothing from its last growth;
 - these iterations have converged, but a bond below `maxdim[k]` has a projected two-site
   gradient of at least the tolerance: the state may be stationary only at its present bond
   dimensions;
 - the stage where the run ends has not converged;
 - the final state is not injective.

## The sweeps of iDMRG

During the sweeps, the state has a moving center: the bond tensor of one bond, with $A_L$ left
of it and $A_R$ right of it, in every cell. A single-site sweep updates the sites
$1, \ldots, L$ to the right, and then $L, \ldots, 1$ to the left. A two-site sweep updates the
bonds $1, \ldots, L$ to the right, bond $L$ being the bond between two cells. To the left, it
updates the bonds $L - 1, \ldots, 1$, and finally $L$. Every update moves the environment
across the updated sites. Each sweep therefore adds one cell to each side of the system (two
cells with two-site updates on a cell of two sites).

The two-site update of the bond between two cells starts from a guess built from the other
side of the cell, with the inverse of the bond tensor:
```math
A_L^L \approx C^{L-1} A_R^L (C^L)^{-1} , \qquad
\phi_0 = C^{L-1} A_R^L (C^L)^{-1} A_L^1 C^1 .
```
After that bond has changed, the tensor on the other side of the cell is made consistent with
it in the same way. Far from convergence, these guesses are poor. This is why iDMRG uses more
Krylov vectors than the finite DMRG by default.

The eigenvalue of an update is the energy of the whole grown system, up to a constant. Between
two updates at the same position, the system grows from $N_1$ to $N_2$ sites, and the
eigenvalue changes from $E_1$ to $E_2$. The energy per site of the sweep is then
$e = (E_2 - E_1) / (N_2 - N_1)$. It is `NaN` for a single-site sweep that starts from
fixed-point environments: the first and last updates of such a sweep do not share the
constant.

**The end of a run.** The cell left by the sweeps is not exactly an infinite MPS in canonical
form. Its last right-canonical tensor is the prediction $A_R^L = (C^{L-1})^{-1} A_L^L C^L$,
which is an exact isometry only at convergence. `idmrg!` therefore ends a run in four steps:
 1. It tests the canonical form of the cell, with a warning if the cell is farther from it
    than `norm_tol`.
 2. It builds the final state from the right-canonical tensors of the last sweep. The last of
    them is kept with `regauge_alg = "inverse"`, or replaced by the right isometry of the
    regauge of VUMPS with `"qr"` or `"polar"`.
 3. It fixes the gauge of the final state.
 4. It computes the fixed-point environments.

## Writing the loops by hand

### VUMPS iterations

`vumps!` is a loop over the public layers. Written by hand, with growths at chosen points:

```julia
sysenv = UnitCellEnvs(psi0, H)

# iterations at fixed bond dimensions
for n = 1 : 50
    err = vumps_iteration!(sysenv; solver_tol = 1e-10)
    err < 1e-6 && break
end

# then a growth of the bonds
added = subspace_expand!(sysenv; expand_dim = 32, maxdim = 64)
```

`vumps_iteration!` returns the Galerkin error after the iteration. `vumps_update_site` gives
the new tensors of one site, without changing `sysenv`. `vumps!` does all this with the
schedule above and the tolerances that follow the Galerkin error.

### iDMRG sweeps

`idmrg!` is a loop over the same layers as the finite DMRG: `fullsweep!` and
`update_position!`. Their second argument is the solver of the local problems,
[`eig_solver`](@ref) for DMRG. Written by hand, with two-site sweeps:

```julia
sysenv = UnitCellEnvs(psi0, H)
swdata = SweepData()

for n = 1 : 20
    fullsweep!(sysenv, eig_solver, 2, swdata; maxdim = 64, cutoff = 1e-12)
end

psi = getpsi(sysenv)
```

The updates of a sweep can themselves be written with `update_position!`:

```julia
# to the right: the bonds 1, ..., L (L is the bond between two cells)
for p = 1 : L
    update_position!(sysenv, eig_solver, p, 2, "left"; maxdim = 64, cutoff = 1e-12)
end

# to the left: the bonds L - 1, ..., 1, then L
for p in [L - 1 : -1 : 1; L]
    update_position!(sysenv, eig_solver, p, 2, "right"; maxdim = 64, cutoff = 1e-12)
end
```

Between such sweeps, `sysenv` holds the state in the form of the sweeps. Its environments
have grown with the sweeps, instead of being fixed points. `sysenv` then serves only further
sweeps, and the functions of VUMPS raise an error on it. In the middle of a sweep written with
`update_position!`, neither a new sweep nor `getpsi` can start: complete the sweep first.

`getpsi(sysenv)`, as at the end of the first block above, builds the state in the mixed
canonical form from the tensors of the last sweep. It does not change `sysenv`, so the sweeps
can go on. To continue with VUMPS, start from `UnitCellEnvs(psi, H)`, or finish the sweeps
with `idmrg!`. `idmrg!` adds the checks and the environment sweeps, and brings `sysenv` itself
back to the mixed canonical form at the end.
