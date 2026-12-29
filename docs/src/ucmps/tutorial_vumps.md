# Tutorial: ground states with VUMPS

VUMPS, the variational uniform MPS algorithm, finds the ground state of an infinite chain
directly in the thermodynamic limit. Each iteration updates the tensors of the cell by solving
small eigenvalue problems, built from the exact environments of the infinite chain. The
iterations go on until the *Galerkin error*, the norm of the gradient of the energy, is below
a tolerance. The equations are in [how it works](advanced.md#One-iteration-of-VUMPS).

In this tutorial, we compute the ground state of the infinite spin-$1/2$ Heisenberg chain
```math
H = \sum_j \vec S_j \cdot \vec S_{j+1}
  = \sum_j \left[ S^z_j S^z_{j+1} + \tfrac{1}{2} \left( S^+_j S^-_{j+1} + S^-_j S^+_{j+1} \right) \right] ,
```
with a unit cell of two sites and $S^z$ conserved. Its exact energy per site is
$\tfrac14 - \ln 2$. We then measure its entanglement, its correlation length and a
correlation function.

## The code

```julia
using ITensors, ITensorMPS, TenNetLib

let
    L = 2
    sites = siteinds("S=1/2", L; conserve_qns = true)
    sites = unitcell_siteinds(sites)

    os = OpStrings()
    for j = 1 : L
        os += 1.0, "Sz" => j, "Sz" => j + 1
        os += 0.5, "S+" => j, "S-" => j + 1
        os += 0.5, "S-" => j, "S+" => j + 1
    end

    H = UnitCellMPO(os, sites)

    psi0 = random_unitcell_mps(sites; linkdims = 8)

    params = VUMPSParams(; maxdim = [32, 64, 128],
                         niter = [100, 100, 400],
                         cutoff = 1e-12,
                         galerkin_tol = 1e-6,
                         expand_cutoff = 1e-8)

    energy, psi = vumps(psi0, H, params)

    S = entanglement_entropy(psi, L)
    xi = correlation_length(psi)

    phi = make_finite_mps(psi, 40)
    czz = [measure(Float64, phi, ["Sz" => 2, "Sz" => 2 + r]) for r = 1 : 30]

    println(energy, "  ", S, "  ", xi)
end
```

The same script is in
[`examples/vumps.jl`](https://github.com/titaschanda/TenNetLib.jl/blob/main/examples/vumps.jl)
of the repository.

## Step by step

The snippets below use the variables of the code above (`L`, `sites`, `os`, `H`, `psi0`,
`params`, `energy`, `psi`) as if they were defined at the top level.

### The site indices of one cell

The site indices of one cell are made with `siteinds`, as for a finite chain. They are then
passed to `unitcell_siteinds`, which adds the cell tag `"c=1"`. Every object of the infinite
chain is made from these indices. With QNs, every cell carries the same charge; here it is
the default, $S^z = 0$ per cell:

```julia
sites = siteinds("S=1/2", L; conserve_qns = true)
sites = unitcell_siteinds(sites)
```

A cell with another charge is shown in
[the how-to guides](howto.md#Choosing-the-charge-of-a-cell).

### The Hamiltonian

The terms of the infinite chain are written once per cell, each with its first site in the
cell. A site beyond $L$ belongs to the next cell: for `j = L`, `"Sz" => j + 1` acts on the
first site of the next cell. `UnitCellMPO` builds the infinite MPO of the sum over all cells:

```julia
os = OpStrings()
for j = 1 : L
    os += 1.0, "Sz" => j, "Sz" => j + 1
    os += 0.5, "S+" => j, "S-" => j + 1
    os += 0.5, "S-" => j, "S+" => j + 1
end

H = UnitCellMPO(os, sites)
```

With $S^z$ conserved, the Hamiltonian is written with $S^\pm$. Without QNs, it can also be
written with $\vec S \cdot \vec S$:

```julia
dsites = siteinds("S=1/2", L)
dsites = unitcell_siteinds(dsites)

dos = OpStrings()
for j = 1 : L
    dos += 1.0, "Sx" => j, "Sx" => j + 1
    dos += 1.0, "Sy" => j, "Sy" => j + 1
    dos += 1.0, "Sz" => j, "Sz" => j + 1
end

dH = UnitCellMPO(dos, dsites)
```

### The initial state

`random_unitcell_mps` gives a random state in the mixed canonical form, with bond dimensions
up to 8. It has the charge per cell of the site indices:

```julia
psi0 = random_unitcell_mps(sites; linkdims = 8)
```

### The parameters

VUMPS runs in stages of growing bond dimension, as DMRG does. A
[`VUMPSParams`](@ref VUMPSParams) sets the stages:

```julia
params = VUMPSParams(; maxdim = [32, 64, 128],
                     niter = [100, 100, 400],
                     cutoff = 1e-12,
                     galerkin_tol = 1e-6,
                     expand_cutoff = 1e-8)
```

`maxdim` and `niter` have one entry per stage. The other parameters are given as one number,
which applies to every stage. Stage `k` goes as follows:
 1. During the first iterations, the bonds grow toward `maxdim[k]`. The new basis states of a
    bond, its new *directions*, are chosen from the two-site update of the bond. They are
    added with zero weight, so the state does not change, and the next iterations fill them.
 2. The iterations go on until the Galerkin error is below `galerkin_tol[k]`.
 3. Every bond is truncated with `cutoff[k]` and `maxdim[k]`.
 4. If the truncation removed states, a *round* of more iterations follows.

Of the `niter[k]` iterations of a stage, about half are available before the truncation, and
the rest for the round. The run can end before its last stage. It does so when, in a stage,
the truncation shows that every bond needs fewer states than `maxdim[k]`, and the round after
it converges.

`galerkin_tol` is absolute, in units of energy. `expand_cutoff` is the relative cutoff of the
growth. With a smaller value, the growth keeps adding directions at large bond dimensions,
which a critical chain like this one needs. How to set these values is explained in
[choosing the parameters](howto.md#Choosing-the-parameters).

### Running VUMPS

`vumps` runs VUMPS and returns the energy per site and the final state. It does not change
`psi0`:

```julia
energy, psi = vumps(psi0, H, params)
```

It prints:
 - the parameters of every stage;
 - two lines per iteration: the energy per site, the entanglement entropy at the edge of the
   cell, the largest bond dimension, the change of the energy, the Galerkin error and the
   time;
 - every growth and truncation.

If the stage where the run ended has not converged, a warning says so at the end.
`outputlevel = 0` silences the output. With `outputlevel = 2`, the lowest eigenvalues of the
effective Hamiltonians and the time of each step are printed as well.

### The same run with `vumps!`

`vumps` is a thin wrapper around `vumps!`, which works on a
[`UnitCellEnvs`](@ref UnitCellEnvs). A `UnitCellEnvs` holds the state together with its
environments for `H`. The environments are the contractions of the half-infinite chains on
both sides of every bond, and are fixed points of the transfer matrix with the MPO. The same
run, written with `vumps!`:

```julia
sysenv = UnitCellEnvs(psi0, H)
data = vumps!(sysenv, params)

energy = sysenv.energy / L
psi = getpsi(sysenv)
```

`vumps!` changes `sysenv` in place. After the run, `sysenv` holds the final state and its
environments, and another call continues the run (see
[continuing a run](howto.md#Continuing-a-run-and-changing-the-bond-dimension)). `vumps!`
returns a [`VUMPSData`](@ref VUMPSData), the record of the run:
 - `data.energy` and `data.entropy`: the energy per site and the entanglement entropy at the
   cell edge, for every iteration;
 - `data.maxchi`, `data.galerkin` and `data.time`: the largest bond dimension, the Galerkin
   error and the time of every iteration;
 - `data.truncations`: the truncations that removed states.

`sysenv.energy` is the energy per cell, so the energy per site is `sysenv.energy / L`.
`getpsi` returns a copy of the state.

## Measuring the ground state

The entanglement and the correlation length are read directly from the state. A correlation
function is measured on a finite window of the state, an ordinary `MPS`:

```julia
S = entanglement_entropy(psi, L)
xi = correlation_length(psi)

phi = make_finite_mps(psi, 40)
czz = [measure(Float64, phi, ["Sz" => 2, "Sz" => 2 + r]) for r = 1 : 30]
```

 - `entanglement_entropy(psi, L)` is the entropy of the half-infinite chain left of the bond
   between two cells. It comes from the singular values of $C^L$.
   `entanglement_entropy(psi)` gives the entropy of every bond of the cell.
 - `correlation_length(psi)` is the correlation length in sites, $\xi = -L / \ln |\lambda_2|$,
   where $\lambda_2$ is the second eigenvalue of the transfer matrix. For a critical chain
   like this one, $\xi$ is finite at a finite bond dimension, and grows with it.
 - `make_finite_mps(psi, 40)` is a window of the sites $1, \ldots, 40$. It is an ordinary
   `MPS` of $42$ sites, whose first and last sites stand for the rest of the chain. Every
   quantity of the window is exact. Site $j$ of the chain is site $j + 1$ of the window, so
   `["Sz" => 2, "Sz" => 2 + r]` is $\langle S^z_1 S^z_{1+r} \rangle$. This correlation
   decays as a power law up to distances of the order of `xi`, and exponentially beyond.

## Where to go next

The [how-to guides](howto.md) continue from this ground state, one task per section:

 - [continuing a run and changing the bond dimension](howto.md#Continuing-a-run-and-changing-the-bond-dimension),
 - [using the parallel update](howto.md#Using-the-parallel-update) and
   [closing the gauge of the cell](howto.md#Closing-the-gauge-of-the-cell),
 - [measuring through a window](howto.md#Measuring-through-a-window),
 - [computing correlation lengths](howto.md#Computing-correlation-lengths) and
   [overlaps per cell](howto.md#Computing-overlaps-per-cell),
 - [choosing the parameters](howto.md#Choosing-the-parameters).

**Next:** [Tutorial: iDMRG, then VUMPS](tutorial_idmrg.md).
