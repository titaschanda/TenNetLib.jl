# How-to guides for infinite MPS

Short recipes for infinite MPS with a unit cell. Each section answers one question. A
self-contained example, the Hubbard chain at half filling, closes the page.

!!! info "Assumes"
    The chain of the [VUMPS tutorial](tutorial_vumps.md): `L = 2`, the size of the cell;
    `sites`, the site indices of one cell (`"S=1/2"`, $S^z$ conserved); `H`, the Heisenberg
    chain as a `UnitCellMPO`; `psi0`, a random starting state; `sysenv`, the `UnitCellEnvs`
    after `vumps!`; and `psi = getpsi(sysenv)`, its ground state.

## Choosing the charge of a cell

With QNs, every cell of the infinite state carries the same charge, which
`unitcell_siteinds` takes as its second argument, in the QNs of the sites:

```julia
s3 = unitcell_siteinds(siteinds("S=1/2", 3; conserve_qns = true), QN("Sz", 1))
```

gives a cell of three spins with $S^z = 1/2$ per cell, in units where `QN("Sz", 1)` is
$S^z = 1/2$, as in ITensors. The charge can also be given as a product state of the cell, which
is often simpler:

```julia
se = unitcell_siteinds(siteinds("Electron", 2; conserve_qns = true), ["Up", "Dn"])
```

gives two electrons and $S^z = 0$ per cell of two sites: half filling. Any product state with
the same charge can then start a calculation, `UnitCellMPS(se, ["Dn", "Up"])` for example, and
`random_unitcell_mps(se; linkdims = 8)` finds one by itself.

Only the QN labels of the site indices change: a charge without modulus is spread over all
the sites of the cell (the labels are multiplied by $L$ if the charge is not divisible by it),
and a charge with a modulus, such as a parity, is put on the first site. The operators keep
their names. The QN labels of the links, and the charges of `bond_spectrum(psi, b;
by_charge = true)`, are in these shifted units.

## Starting from a product state or from given tensors

A product state of the cell has bond dimension 1:

```julia
psi1 = UnitCellMPS(sites, ["Up", "Dn"])
```

VUMPS grows its bonds; each growth adds at most as many directions as the projected two-site
update of a bond has, so a product state needs more growths than a random state
(`nexpand` of [`VUMPSParams`](@ref VUMPSParams)).

Given tensors of a cell, in any gauge, `UnitCellMPS(A, sites)` brings them to the mixed
canonical form. `A[i]` has the site index `sites[i]` and the links of the bonds on both sides;
the link right of site `i` is tagged `"Link,c=1,l=i"`, and the left link of site 1 is the link
right of site `L`, moved to cell 0:

```julia
l = [Index(4; tags = "Link,c=1,l=$ii") for ii = 1 : 2]
A = [random_itensor(replacetags(l[2], "c=1", "c=0"), dsites[1], l[1]),
     random_itensor(l[1], dsites[2], l[2])]
psiA = UnitCellMPS(A, dsites)
```

with `dsites = unitcell_siteinds(siteinds("S=1/2", 2))`. After tensors of a state are changed
by hand, which leaves $A_L$, $A_R$ and $C$ inconsistent, `mixed_gauge!(psi)` brings the state
back to the mixed canonical form, from its right-canonical tensors (`from = "AL"`: from the
left-canonical ones).

## Continuing a run and changing the bond dimension

`vumps!` and `idmrg!` change `sysenv` in place and leave it ready for another run, of either
algorithm:

```julia
vumps!(sysenv, VUMPSParams(; maxdim = 256, niter = 400, cutoff = 1e-12, galerkin_tol = 1e-9))
```

To continue at a smaller bond dimension, truncate first; `truncate!` also recomputes the
environments:

```julia
truncate!(sysenv; maxdim = 64)
vumps!(sysenv, VUMPSParams(; maxdim = 64, niter = 200, galerkin_tol = 1e-10))
```

`truncate!(psi; cutoff, maxdim)` truncates a state alone. The bonds can also be grown by hand,
without changing the state, with `subspace_expand!(sysenv; expand_dim, maxdim)`.

## Single-site iDMRG with noise

Single-site sweeps are cheaper than two-site ones, but grow the bonds only with noise:

```julia
params = DMRGParams(; maxdim = [32, 64, 128], nsweeps = [40, 40, 80], cutoff = 1e-12,
                    noise = 1e-2, noisedecay = 2, disable_noise_after = 20)
energy1, psi1 = idmrg1(psi0, H, params; energy_err_goal = 1e-10)
```

The noise starts at $10^{-2}$ in every stage, is halved after every sweep and is switched off
after 20 sweeps. A check ends a stage only if the `nsweeps_check = 10` sweeps before it had no
noise, so here the checks from sweep 30 on can end the stages early. `idmrg!` warns about a
stage of single-site sweeps that raises `maxdim` without noise.

## Reading the state after iDMRG sweeps by hand

The layers of iDMRG are public, as those of the finite DMRG (see
[the sweeps by hand](advanced.md#iDMRG-sweeps-by-hand)). Between such sweeps, `sysenv` holds
the state in the form of the sweeps, with environments grown by the sweeps instead of fixed
points: it serves only further sweeps, and the functions of VUMPS raise an error on it. Read
the state with `getpsi`:

```julia
psi2 = getpsi(sysenv)
```

`getpsi` builds the state in the mixed canonical form from the tensors of the last sweep,
without changing `sysenv`, so the sweeps can go on. To continue with VUMPS, start from
`UnitCellEnvs(psi2, H)`, or finish the sweeps with `idmrg!`, which brings `sysenv` itself back
to the mixed canonical form.

## Measuring through a window

`make_finite_mps(psi, N)` returns the sites $1, \ldots, N$ of the infinite state as an ordinary
`MPS` of $N + 2$ sites, with the orthogonality centre on site `ortho_center` of the chain (by
default $N$):

```julia
phi = make_finite_mps(psi, 20)
measure(Float64, phi, ["Sz" => 2, "Sz" => 11])          # <Sz_1 Sz_10>
measure(phi, "Sz"; sites = 2 : 21)                      # every site of the window
entanglement_entropy(phi, 11)                           # the bond right of site 10
```

The first and the last site of the window stand for the rest of the chain: site $j$ of the
chain is site $j + 1$ of the window, bond $j$ is its bond $j + 1$, and the two end sites must
not be measured. Every quantity of the window is exact, and `N` may span many cells. Products
of fermionic operators get their Jordan-Wigner strings from `measure`, as for any MPS.

One-site expectation values are also read directly from the state: `measure(psi, "Sz", j)`
for any site `j` of the chain. The other forms of `measure` raise an error for an infinite MPS
and point to the window.

## Correlation lengths and overlaps

`correlation_length(psi)` gives the correlation length in sites, from the second eigenvalue of
the transfer matrix (the first is 1); `correlation_lengths(psi; n = 4)` gives the four largest.
With QNs, the transfer matrix is block diagonal in the charge carried by the correlated
operators, and `sector` chooses the block:

```julia
xi = correlation_length(psi)                            # neutral operators, e.g. Sz Sz
xi_pm = correlation_length(psi; sector = QN("Sz", 2))   # the decay of <S+ S->
```

`transfer_matrix(psi)` returns the transfer matrix itself, as a function, with a start vector
for an eigensolver. `entanglement_entropy(psi)` and `bond_spectrum(psi; by_charge = true)`
give the entanglement of every bond of the cell, from the singular values of the bond tensors.

Two different infinite states are orthogonal; their *overlap per cell*, `inner(psi, phi)`, has
magnitude 1 for the same state and below 1 otherwise, and the overlap of $M$ cells decays as
its $M$-th power. `inner(psi, H, psi)` is the value per site of any `UnitCellMPO` `H` in
`psi`, for example the energy per site.

## Larger cells

A state of two sites is also a state of four sites:

```julia
psi4 = enlarge_cell(psi, 2)
H4 = enlarge_cell(H, 2)
sysenv4 = UnitCellEnvs(psi4, H4)
vumps!(sysenv4, VUMPSParams(; maxdim = 128, niter = 200, galerkin_tol = 1e-8))
```

`enlarge_cell` repeats the cell, keeping the index ids and changing the tags to those of the
large cell, so that a state and an MPO enlarged by the same factor match. In a cell of four
sites, VUMPS can break the translation symmetry with a period of four sites. The site indices
must tell the sites apart by a tag `n=`, as `siteinds` makes them.

## The parallel update and closing the gauge

By default, VUMPS updates the sites of a cell one after the other, each with new environments
(`update = "sequential"`). The parallel update solves all the sites with the same
environments and then fixes the gauge of the whole cell:

```julia
vumps!(sysenv, params; update = "parallel")
```

With `using_threaded_loop(true)` and Julia started with several threads, its sites are solved
in parallel threads; the sequential update is always serial.

!!! warning "The parallel update"
    For now, the parallel update can stall far from the solution, depending on the start, for
    dense states that break a continuous symmetry at a finite bond dimension, where the
    sequential update converges; it also needs more iterations. Check the Galerkin error.

The sequential update leaves the cell consistent ($A_L C = C A_R$) only to the accuracy of the
iteration: `gauge_residual(sysenv.psi)` shows by how much. `force_regauge` closes the gauge
by rebuilding $A_R$ and $C$ from $A_L$: `"every_two"` after every second iteration of a stage
(a stage then converges only in such an iteration), `"at_convergence"` in the iteration where
the Galerkin error falls below the tolerance.

## Choosing the parameters

**VUMPS** ([`VUMPSParams`](@ref VUMPSParams)):

 - Raise `maxdim` over the stages, doubling it for example.
 - Up to about half of `niter[k]` iterations come before the truncation of a stage; to allow
   $N$ iterations there, give `niter = 2N`.
 - `galerkin_tol` is absolute, in units of energy: choose it relative to the energy scale of
   the Hamiltonian.
 - A `cutoff` above the default lets the truncation remove the states a bond does not need,
   and lets the run stop early when every bond needs fewer states than `maxdim`.
 - An `expand_cutoff` below the default keeps the growth adding directions at large bond
   dimensions, as critical states need.
 - Conserve the QNs whenever possible: it is faster, and it avoids the bond dimensions that
   split degenerate groups of singular values.

**iDMRG** ([`DMRGParams`](@ref) with `idmrg!`):

 - Two-site sweeps grow the bonds by themselves; single-site sweeps need noise.
 - Give `nsweeps` in multiples of `nsweeps_check`, so that every stage ends with a check.
 - `energy_err_goal` is a change per sweep of the energy per site.
 - Keep `solver_krylovdim` at 10 or more from random starts: the guesses of iDMRG are poor far
   from convergence, and with fewer Krylov vectors the sweeps can diverge.
 - Finish with a few VUMPS iterations, which reach a stationary point and give its Galerkin
   error.

## Example: the Hubbard chain at half filling

The Hubbard chain
```math
H = -\sum_{j, \sigma} \left( c^\dagger_{j\sigma} c_{j+1,\sigma} + \text{h.c.} \right)
    + U \sum_j n_{j\uparrow} n_{j\downarrow}
```
at half filling, $U = 4$, with a cell of two sites and two electrons per cell. The
Jordan-Wigner strings of the hopping across the cell edge are added by `UnitCellMPO`.

```julia
using ITensors, ITensorMPS, TenNetLib

let
    L = 2
    sites = unitcell_siteinds(siteinds("Electron", L; conserve_qns = true), ["Up", "Dn"])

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
    params = VUMPSParams(; maxdim = [32, 64, 128], niter = 200, cutoff = 1e-12,
                         galerkin_tol = 1e-8)
    energy, psi = vumps(psi0, H, params)

    n1 = real(measure(psi, "Ntot", 1))                 # one electron per site, on average
    phi = make_finite_mps(psi, 30)
    szsz = measure(Float64, phi, ["Sz" => 2, "Sz" => 12])
    green = measure(phi, ["Cdagup" => 2, "Cup" => 12])          # with its string
    xi_spin = correlation_length(psi; sector = QN(("Nf", 0, -1), ("Sz", 2)))
    xi_electron = correlation_length(psi; sector = QN(("Nf", 1, -1), ("Sz", 1)))
    println(energy, "  ", xi_spin, "  ", xi_electron)
end
```

The sector of a correlation length selects the charge carried by the correlated operators:
$S^+$ for `xi_spin`, a single electron for `xi_electron`, whose correlations are short since
the single-particle excitations are gapped at half filling.
