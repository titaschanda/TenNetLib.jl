# How it works

This page explains how the infinite MPS of TenNetLib.jl are stored, how their environments are
computed, what VUMPS and iDMRG do at each step, and how to write their loops by hand. The
tutorials and how-to guides do not need it.

## The state

The tensors are stored for cell 1. Every site and link index carries the tag `"c=n"` of its
cell, and a copy of the cell in another cell is obtained by changing the cell tags, keeping the
index ids. The fields `AL`, `AR` and `C` of a [`UnitCellMPS`](@ref UnitCellMPS) are
[`CellVector`](@ref CellVector)s, which do this on access: `psi.AL[n]` is the tensor of site
`n` of the chain for any integer `n`, so `psi.AL[0]` is the last tensor of cell 0 and
`psi.AL[L + 1]` the first of cell 2.

The link right of site $i$ in cell $n$ is tagged `"Link,c=n,l=i"`. Every bond has two links
with different ids: one in the basis of $A_L$, shared by $A_L^i$ and $C^i$, and one in the basis
of $A_R$, shared by $C^i$ and $A_R^{i+1}$. Link indices are always found as the indices shared
by two tensors, never by their tags alone. With QNs, the tensor left of a bond holds its link
with the arrow `In`, all tensors have zero flux, and a cell with a non-zero charge is made
neutral by shifting the QN labels of the site indices (`unitcell_siteinds`).

**Gauge fixing.** Given the tensors $A^i$ of a cell in any gauge, the left-canonical tensors
follow from positive QR decompositions iterated around the cell,
$C^{i-1} A^i = A_L^i C^i$, until the bond tensor at the cell edge no longer changes. Each round
after the first restarts from the dominant eigenvector of the transfer matrix that mixes $A$
and $A_L$, found by an Arnoldi method, which makes the iteration fast also for critical states.
The right-canonical tensors and the bond tensors then follow in the same way from LQ
decompositions. The default tolerance is `10 * Float64_threshold()`.

**Truncation.** `truncate!` cuts the singular values of every bond tensor $C^i = U^i S^i
V^{i\dagger}$ with `cutoff` and `maxdim`, projects the cell onto the kept states,
$A^i = U^{i-1\,\dagger} A_L^i U^i$, and fixes the gauge again.

## The infinite MPO

A translation-invariant Hamiltonian is written as an infinite MPO whose links carry
*channels*: the identity channel (no term has started yet), the complete channel (a term has
been completed to the left) and the part channels (a term has started to the left of the bond
and continues to its right). On each bond, the terms that cross it define a coefficient matrix
with one row per distinct left part and one column per distinct right part, the same in every
cell. Its singular value decomposition, per QN block and truncated with the `cutoff` and
`maxdim` of [`UnitCellMPO`](@ref UnitCellMPO(os::OpStrings{T}, sites::Vector{I}) where {T <: Number, I <: Index}),
gives the part channels of the bond, as for the finite `MPO` built from `OpStrings` (see
[operators](../mps/advanced.md#Operators-and-their-application)). The identity and complete channels are never mixed with
the parts. A compression with a cutoff of long-range couplings, decaying exponentially for
example, produces part channels that return to themselves.

## The environments

The left environment $G_L^i$ on the bond right of site $i$ is the contraction of the whole
left half of $\langle\psi|H|\psi\rangle$ with $A_L$, and the right environment $G_R^i$ that of
the right half with $A_R$. For an infinite chain they are fixed points of the transfer matrix
with the MPO, up to the energy, which grows by the energy per cell with every transfer.

![The fixed-point equation of the left environment](../assets/figures/ucmps_envs.svg)
*The fixed-point equation of the left environment at the cell edge ($L = 2$): one transfer
through the cell with the MPO gives it back, plus the energy per cell $e$ in the complete
channel.*

The channel structure turns this into a sequence of small problems. In the left environment,
the identity channel is the identity matrix, since $A_L$ is left-canonical. The part channels
are exact after a few transfers, since a part never returns to itself in an MPO compressed
without loss; with a compressed tail they come from a linear solve. The complete channel $x$
solves
```math
x - T_L(x) + \mathrm{tr}(x \rho)\, \mathbb{1} = Y - e\, \mathbb{1} ,
```
where $T_L$ is the transfer matrix of $A_L$, $\rho = C^L C^{L\dagger}$ its right fixed point,
$Y$ the complete channel of one transfer of the other channels, and $e = \mathrm{tr}(Y \rho)$
the energy per cell. The rank-one term removes the fixed point of $T_L$, which makes the
system non-singular; it is solved by GMRES, started from the previous environment. The right
environments are the mirror image. The effective Hamiltonians of a site, of a bond and of two
sites are built from these environments as for a finite MPS (see
[environments](../mps/advanced.md#Environments)).

## One iteration of VUMPS

An iteration solves, for every site, the eigenvalue problems of the centre tensor $A_C^i$ and
of the bond tensor $C^i$ with the current environments, started from the current tensors, and
makes canonical tensors out of the new $A_C$ and $C$, which are not exactly consistent:
```math
A_L^i = \operatorname*{argmin}_{A_L^\dagger A_L = \mathbb{1}} \lVert A_C^i - A_L C^i \rVert ,
\qquad
A_R^i = \operatorname*{argmin}_{A_R A_R^\dagger = \mathbb{1}} \lVert A_C^i - C^{i-1} A_R \rVert .
```
`regauge_alg = "polar"` takes the minimizer from polar decompositions; the default, `"qr"`,
takes $A_L = Q_{A_C} Q_C^\dagger$ from positive QR decompositions, which is cheaper and equal to
the minimizer at convergence. Each eigenvector gets the phase that makes its overlap with the
previous tensor real and positive, so that the tensors of the cell agree.

The sequential update (the default) updates the sites one after the other, with new
environments before each; the parallel update solves all the sites with the same
environments and then fixes the gauge of the whole cell. Inside `vumps!`, the tolerances of
iteration $n$ follow the Galerkin error $\varepsilon_G$ of the previous one,
```math
\mathrm{tol} = \mathrm{clamp}\!\left( f \frac{\varepsilon_G}{\sqrt{\max(n, 1)}},\ 10\,\theta,\ 10^{-4} \right) ,
```
with $\theta$ = [`Float64_threshold()`](@ref Float64_threshold), and $f = 10^{-3}$ for the
eigensolver, $10^{-4}$ for the environments and $10^{-6}$ for the gauge fixing, unless
`solver_tol`, `envs_tol` or `gauge_tol` is given: solving the local
problems to machine precision far from convergence is wasted effort, while a fixed loose
tolerance stalls the Galerkin error near it.

**Growth.** At a fixed bond dimension VUMPS converges to a stationary point at that bond
dimension. `subspace_expand!` adds new directions to every bond with zero weight: the dominant
singular vectors $U$, $V$ of the two-site effective Hamiltonian applied to the current two-site
tensor and projected onto the complement of the state on both sides,
```math
X = (\mathbb{1} - A_L^i A_L^{i\dagger})\, H_2^i \left( A_C^i A_R^{i+1} \right)
    (\mathbb{1} - A_R^{i+1\,\dagger} A_R^{i+1}) .
```
The state, its canonical form and its energy do not change; the next iterations fill the new
directions. A bond does not grow where $X$ vanishes, for example in an eigenstate of the local
terms.

## The schedule of `vumps!`

[`vumps!`](@ref vumps!(sysenv::UnitCellEnvs, params::VUMPSParams)) runs the stages of a
[`VUMPSParams`](@ref VUMPSParams). The iterations of stage $k$ are split into
$n_B \approx$ `niter[k]` $/ 2$, all the iterations before the truncation of the stage, and
$n_R =$ `niter[k]` $- n_B$, a round after a truncation that removed states. A bond is *cut*
when the truncation of the stage removed states there and left it below `maxdim[k]`: only a
cut shows that the state needs fewer states than `maxdim[k]`.

![One stage of vumps!](../assets/figures/ucmps_schedule.svg)
*One stage of `vumps!`. The run ends after the last stage, or earlier when the truncation
removed states, the round after it converged, and every bond is cut.*

`vumps!` warns when the iterations of a stage have not converged and a bond below the bond
dimension got nothing from its last growth; when they have converged with a bond below the
bond dimension whose projected two-site gradient is above the tolerance (the state may be
stationary only at its present bond dimensions); when the stage where the run ends has not
converged; and when the final state is not injective.

## The sweeps of iDMRG

During the sweeps the state has a moving centre: the bond tensor of one bond, $A_L$ left of it
and $A_R$ right of it, in every cell. A single-site sweep updates the sites $1, \ldots, L$ to
the right and $L, \ldots, 1$ to the left; a two-site sweep updates the bonds $1, \ldots, L$ to
the right, bond $L$ being the bond between two cells, then $L - 1, \ldots, 1$, and finally $L$
to the left. Every update moves the environment across the updated sites, so that each sweep
adds one cell to each side of the system.

The two-site update of the bond between two cells starts from a guess built from the other
side of the cell, with the inverse of the bond tensor:
```math
A_L^L \approx C^{L-1} A_R^L (C^L)^{-1} , \qquad
\phi_0 = C^{L-1} A_R^L (C^L)^{-1} A_L^1 C^1 .
```
After that bond has changed, the tensor on the other side of the cell is made consistent with
it in the same way. Far from convergence these guesses are poor, which is why iDMRG uses more
Krylov vectors than the finite DMRG by default.

The eigenvalue of an update is the energy of the whole grown system. Between two updates at
the same position the system grows by $N_2 - N_1$ sites, and the energy per site of the sweep
is $e = (E_2 - E_1) / (N_2 - N_1)$. It is `NaN` for a single-site sweep that starts from
fixed-point environments.

**The end of a run.** The cell left by the sweeps is not exactly an infinite MPS in canonical
form: its last right-canonical tensor is the prediction $A_R^L = (C^{L-1})^{-1} A_L^L C^L$,
an exact isometry only at convergence. `idmrg!` therefore tests the canonical form of the cell
(a warning above `norm_tol`), builds the final state from the right-canonical tensors of the
last sweep, the last of them kept (`regauge_alg = "inverse"`) or replaced by the nearest
isometry (`"qr"`, `"polar"`), fixes its gauge, and computes the fixed-point environments.

## VUMPS iterations by hand

`vumps!` is a loop over the public layers. Written by hand, with growths at chosen points:

```julia
sysenv = UnitCellEnvs(psi0, H)
for n = 1 : 50
    err = vumps_iteration!(sysenv; solver_tol = 1e-10)
    err < 1e-8 && break
end
added = subspace_expand!(sysenv; expand_dim = 32, maxdim = 64)
```

`vumps_iteration!` returns the Galerkin error after the iteration, and `vumps_update_site`
gives the new tensors of one site without changing `sysenv`. `vumps!` does all this with the
schedule above and the tolerances that follow the Galerkin error.

## iDMRG sweeps by hand

The layers of iDMRG are those of the finite DMRG:

```julia
sysenv = UnitCellEnvs(psi0, H)
swdata = SweepData()
for n = 1 : 20
    fullsweep!(sysenv, eig_solver, 2, swdata; maxdim = 64, cutoff = 1e-12)
end
psi = getpsi(sysenv)
```

and the updates of a sweep can themselves be written with `update_position!`:

```julia
for p = 1 : L
    update_position!(sysenv, eig_solver, p, 2, "left"; maxdim = 64, cutoff = 1e-12)
end
for p in [L - 1 : -1 : 1; L]
    update_position!(sysenv, eig_solver, p, 2, "right"; maxdim = 64, cutoff = 1e-12)
end
```

Between such sweeps `sysenv` serves only further sweeps; `getpsi` returns the state in the
mixed canonical form without changing `sysenv`. `idmrg!` does all this with the checks and the
environment sweeps, and brings `sysenv` back to the mixed canonical form at the end.
