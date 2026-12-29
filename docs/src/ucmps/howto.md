# How-to guides for infinite MPS

Short recipes for infinite MPS with a unit cell, one task per section. They build on the
tutorials [ground states with VUMPS](tutorial_vumps.md) and
[iDMRG, then VUMPS](tutorial_idmrg.md), and do not repeat what those explain. A
self-contained example, the Hubbard chain at half filling, closes the page.

!!! info "Assumes"
    The chain of the tutorial [ground states with VUMPS](tutorial_vumps.md): `L = 2`, the
    size of the cell; `sites`, the site indices of one cell (`"S=1/2"`, $S^z$ conserved);
    `H`, the Heisenberg chain as a `UnitCellMPO`; `psi0`, a random initial state; `params`,
    a `VUMPSParams`; `psi`, the ground state; `sysenv`, the `UnitCellEnvs` after `vumps!`
    (see [the same run with `vumps!`](tutorial_vumps.md#The-same-run-with-vumps!)).

## Choosing the charge of a cell

With QNs, every cell of the infinite state carries the same charge. `unitcell_siteinds` takes
this charge as its second argument, written in the QNs of the sites. For example, a cell of
three spins with $S^z = 1/2$ per cell:

```julia
s3 = siteinds("S=1/2", 3; conserve_qns = true)
charge = QN("Sz", 1)
s3 = unitcell_siteinds(s3, charge)
```

Here `QN("Sz", 1)` is $S^z = 1/2$, in the units of ITensors. The charge can also be given as
a product state of the cell, which is often simpler. For example, two electrons and $S^z = 0$
per cell of two sites, which is half filling:

```julia
se = siteinds("Electron", 2; conserve_qns = true)
se = unitcell_siteinds(se, ["Up", "Dn"])
```

Any product state with the same charge can then start a calculation, for example
`UnitCellMPS(se, ["Dn", "Up"])`. `random_unitcell_mps(se; linkdims = 8)` gives a random state
with this charge.

To make each cell neutral, `unitcell_siteinds` shifts the QN labels of the site indices. Only
these labels change, and the operators keep their names. The shift depends on the charge:
 - A charge without a modulus is spread over all the sites of the cell. If it is not
   divisible by $L$, the labels are first multiplied by $L$.
 - A charge with a modulus, such as a parity, is put on the first site.

The QN labels of the links are in these shifted units, and so are the charges given by
`bond_spectrum(psi, b; by_charge = true)`.

## Starting from a product state or from given tensors

`UnitCellMPS(sites, states)` gives a product state of the cell, with bond dimension 1:

```julia
psi1 = UnitCellMPS(sites, ["Up", "Dn"])
```

VUMPS grows its bonds, but each growth adds at most as many directions as the projected
two-site update of a bond has. A product state therefore needs more growths than a random
state. Their number per stage is set by `nexpand` of [`VUMPSParams`](@ref VUMPSParams).

`UnitCellMPS(A, sites)` takes the tensors of a cell in any gauge, and brings them to the mixed
canonical form. The tensor `A[i]` has the site index `sites[i]` and the links of the bonds on
both sides. The link right of site `i` is tagged `"Link,c=1,l=i"`. The left link of site 1 is
the link right of site `L`, moved to cell 0:

```julia
dsites = siteinds("S=1/2", 2)
dsites = unitcell_siteinds(dsites)

l = [Index(4; tags = "Link,c=1,l=$ii") for ii = 1 : 2]
l0 = replacetags(l[2], "c=1", "c=0")  # the link right of site 2, moved to cell 0

A1 = random_itensor(l0, dsites[1], l[1])
A2 = random_itensor(l[1], dsites[2], l[2])
psiA = UnitCellMPS([A1, A2], dsites)
```

Changing the tensors of a state by hand leaves $A_L$, $A_R$ and $C$ inconsistent.
`mixed_gauge!(psi)` brings the state back to the mixed canonical form. It starts from the
right-canonical tensors, or from the left-canonical ones with `from = "AL"`.

## Enlarging the cell

In a larger cell, VUMPS can break the translation symmetry with a longer period, for example
with a period of four sites in a cell of four sites. `enlarge_cell` repeats the cell of a
state or of a Hamiltonian. The infinite state or operator does not change:

```julia
psi4 = enlarge_cell(psi, 2)
H4 = enlarge_cell(H, 2)

params4 = VUMPSParams(; maxdim = 128,
                      niter = 200,
                      cutoff = 1e-12,
                      galerkin_tol = 1e-6)

energy4, psi4 = vumps(psi4, H4, params4)
```

The indices keep their ids and get the tags of the large cell, so that a state and an MPO
enlarged by the same factor match. The site indices must tell the sites apart by a tag `n=`,
as those made by `siteinds` do.

## Continuing a run and changing the bond dimension

`vumps!` and `idmrg!` change `sysenv` in place and leave it ready for another run, of either
algorithm:

```julia
params2 = VUMPSParams(; maxdim = 256,
                      niter = 400,
                      cutoff = 1e-12,
                      galerkin_tol = 1e-6)

vumps!(sysenv, params2)
```

To continue at a smaller bond dimension, truncate first. `truncate!` also recomputes the
environments:

```julia
truncate!(sysenv; maxdim = 64)

params64 = VUMPSParams(; maxdim = 64,
                       niter = 200,
                       cutoff = 1e-12,
                       galerkin_tol = 1e-6)

vumps!(sysenv, params64)
```

`truncate!(psi; cutoff, maxdim)` truncates a state alone, without environments.
`subspace_expand!(sysenv; expand_dim, maxdim)` grows the bonds by hand, without changing the
state.

## Using the parallel update

By default, VUMPS updates the sites of a cell one after the other, each with new environments
(`update = "sequential"`). The parallel update solves all the sites with the same
environments, and then fixes the gauge of the whole cell:

```julia
energy, psi = vumps(psi0, H, params; update = "parallel")
```

`vumps!` takes the same option. With `using_threaded_loop(true)`, and Julia started with
several threads, the parallel update solves the sites in parallel threads. The sequential
update always solves them one after the other.

!!! warning "Known limitation"
    For now, the parallel update can stall far from the solution for dense states (without
    QNs) that break a continuous symmetry at a finite bond dimension. Whether it stalls
    depends on the start. The sequential update converges for these states. The parallel
    update also needs more iterations. Check the Galerkin error.

## Closing the gauge of the cell

The sequential update leaves the cell consistent, $A_L C = C A_R$, only to the accuracy of
the iteration. `gauge_residual(psi)` shows by how much the cell is inconsistent. The option
`force_regauge` closes the gauge by rebuilding $A_R$ and $C$ from $A_L$:

```julia
energy, psi = vumps(psi0, H, params; force_regauge = "at_convergence")
```

The value of `force_regauge` says when the gauge is closed:
 - `"at_convergence"`: in the iteration where the Galerkin error falls below the tolerance.
 - `"every_two"`: in every second iteration of a stage. With this value, only a state whose
   gauge is closed counts as converged.

`vumps!` takes the same option. It works only with the sequential update.

## Running single-site iDMRG with noise

Single-site sweeps are cheaper than two-site ones, but grow the bonds only with noise, as in
the finite DMRG (see [running single-site DMRG](../mps/howto.md#Running-single-site-DMRG)):

```julia
params1 = DMRGParams(; maxdim = [32, 64, 128],
                     nsweeps = [40, 40, 80],
                     cutoff = 1e-12,
                     noise = 1e-2,
                     noisedecay = 2,
                     disable_noise_after = 20)

energy1, psi1 = idmrg1(psi0, H, params1; energy_err_goal = 1e-10)
```

The noise starts at $10^{-2}$ in every stage. It is halved after every sweep, and switched off
after 20 sweeps. A check ends a stage only if the sweeps before it had no noise (see
[the checks](tutorial_idmrg.md#The-checks)). Here, the first check that can end a stage early
is therefore the one after its 30th sweep. `idmrg!` warns about a stage of single-site sweeps
that raises `maxdim` without noise.

## Measuring through a window

`make_finite_mps(psi, N)` returns the sites $1, \ldots, N$ of the infinite state as an ordinary
`MPS` of $N + 2$ sites. Its orthogonality center is on site `ortho_center` of the chain, by
default $N$:

```julia
phi = make_finite_mps(psi, 20)

czz = measure(Float64, phi, ["Sz" => 2, "Sz" => 11])  # <Sz_1 Sz_10>
sz = measure(phi, "Sz"; sites = 2 : 21)               # chain sites 1, ..., 20
S = entanglement_entropy(phi, 11)                     # the bond right of site 10
```

![The window of make_finite_mps](../assets/figures/ucmps_window.svg)
*The window of `make_finite_mps(psi, 4; ortho_center = 3)`: an MPS of six sites whose end
sites carry the links to the rest of the chain. Site $j$ of the chain is site $j + 1$ of the
window.*

The first and the last site of the window stand for the rest of the chain, and must not be
measured. Site $j$ of the chain is site $j + 1$ of the window, and bond $j$ of the chain is
bond $j + 1$ of the window. Every quantity of the window is exact, and `N` may span many
cells. Products of fermionic operators get their Jordan-Wigner strings from `measure`, as for
any MPS.

Some quantities are also read directly from the state, without a window:
 - `measure(psi, "Sz", j)` gives a single-site expectation value, for any site `j` of the
   chain;
 - `entanglement_entropy(psi)` and `bond_spectrum(psi; by_charge = true)` give the
   entanglement of every bond of the cell, from the singular values of the bond tensors.

The other forms of `measure` raise an error for an infinite MPS, and point to the window.

## Computing correlation lengths

`correlation_length(psi)` gives the correlation length in sites, from the second eigenvalue of
the transfer matrix; the first eigenvalue is 1. `correlation_lengths(psi; n = 4)` gives the
four largest correlation lengths. With QNs, the transfer matrix is block diagonal in the
charge carried by the correlated operators, and the named argument `sector` chooses the
block:

```julia
# neutral operators, e.g., Sz Sz
xi = correlation_length(psi)

# the decay of <S+ S->
sector_pm = QN("Sz", 2)
xi_pm = correlation_length(psi; sector = sector_pm)
```

`transfer_matrix(psi)` returns the transfer matrix itself as a function, together with a
start vector for an eigensolver.

## Computing overlaps per cell

Two different infinite states are orthogonal. For two infinite MPS, `inner` therefore gives
their *overlap per cell* instead. Its magnitude is 1 for the same state and below 1
otherwise, and the overlap of $M$ cells decays as its $M$-th power. With a `UnitCellMPO`
between a state and itself, `inner` gives the value per site of the MPO, for example the
energy per site:

```julia
ovl = inner(psi, psi0)  # overlap per cell of the ground state and the initial state
e = inner(psi, H, psi)  # the energy per site
```

## Choosing the parameters

**VUMPS** ([`VUMPSParams`](@ref VUMPSParams)):

 - Raise `maxdim` over the stages, doubling it for example.
 - To allow about $N$ iterations before the truncation of a stage, give `niter = 2N`. About
   half of the `niter[k]` iterations of a stage come before its truncation, and the rest are
   for the round after it.
 - `galerkin_tol` is absolute, in units of energy: choose it relative to the energy scale of
   the Hamiltonian.
 - A `cutoff` above the default lets the truncation remove the states a bond does not need.
   It also lets the run stop early when every bond needs fewer states than `maxdim`.
 - An `expand_cutoff` below the default keeps the growth adding directions at large bond
   dimensions, as critical states need.
 - Conserve the QNs whenever possible. It is faster, and it avoids the bond dimensions that
   split degenerate groups of singular values.

Like the other parameters, `galerkin_tol` can be given as one value per stage. A loose
tolerance suits the early stages, since their small bond dimension limits the accuracy
anyway. A tight tolerance suits the final bond dimension:

```julia
params = VUMPSParams(; maxdim = [32, 64, 128],
                     niter = [100, 100, 400],
                     cutoff = 1e-12,
                     galerkin_tol = [1e-6, 1e-8, 1e-10])
```

**iDMRG** ([`DMRGParams`](@ref) with `idmrg!`):

 - A stage can end early only at a check, which comes every `nsweeps_check` sweeps (see
   [the checks](tutorial_idmrg.md#The-checks)). The first check of a run has no energy to
   compare with, so it never ends its stage.
 - `energy_err_goal` is a change per sweep of the energy per site.
 - From a random start, keep `solver_krylovdim` at 10 or more. The guesses of iDMRG are poor
   far from convergence, and with fewer Krylov vectors the sweeps can diverge.
 - Finish with a few VUMPS iterations, which reach a stationary point and give its Galerkin
   error (see [from iDMRG to VUMPS](tutorial_idmrg.md#From-iDMRG-to-VUMPS)).

## Example: the Hubbard chain at half filling

This example computes the ground state of the Hubbard chain
```math
H = -\sum_{j, \sigma} \left( c^\dagger_{j\sigma} c_{j+1,\sigma} + \text{h.c.} \right)
    + U \sum_j n_{j\uparrow} n_{j\downarrow}
```
at half filling, with $U = 4$, a cell of two sites and two electrons per cell. `UnitCellMPO`
adds the Jordan-Wigner strings of the hopping across the cell edge.

```julia
using ITensors, ITensorMPS, TenNetLib

let
    L = 2
    sites = siteinds("Electron", L; conserve_qns = true)
    sites = unitcell_siteinds(sites, ["Up", "Dn"])

    os = OpStrings()
    for j = 1 : L
        os += -1.0, "Cdagup" => j, "Cup" => j + 1
        os += -1.0, "Cdagup" => j + 1, "Cup" => j
        os += -1.0, "Cdagdn" => j, "Cdn" => j + 1
        os += -1.0, "Cdagdn" => j + 1, "Cdn" => j
        os += 4.0, "Nupdn" => j
    end

    H = UnitCellMPO(os, sites)

    psi0 = random_unitcell_mps(sites, ["Up", "Dn"]; linkdims = 8)

    params = VUMPSParams(; maxdim = [32, 64, 128],
                         niter = 200,
                         cutoff = 1e-12,
                         galerkin_tol = 1e-6)

    energy, psi = vumps(psi0, H, params)

    n1 = real(measure(psi, "Ntot", 1))  # one electron per site, on average

    phi = make_finite_mps(psi, 30)
    szsz = measure(Float64, phi, ["Sz" => 2, "Sz" => 12])
    green = measure(phi, ["Cdagup" => 2, "Cup" => 12])  # with its string

    sector_spin = QN(("Nf", 0, -1), ("Sz", 2))
    sector_electron = QN(("Nf", 1, -1), ("Sz", 1))
    xi_spin = correlation_length(psi; sector = sector_spin)
    xi_electron = correlation_length(psi; sector = sector_electron)

    println(energy, "  ", xi_spin, "  ", xi_electron)
end
```

The sector of a correlation length selects the charge carried by the correlated operators:
that of $S^+$ for `xi_spin`, and that of a single electron for `xi_electron`. The
correlations of a single electron are short, since the single-particle excitations are gapped
at half filling.
