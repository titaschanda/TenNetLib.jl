# Tutorial: the Heisenberg chain with VUMPS

VUMPS looks for the infinite MPS of lowest energy per cell directly in the thermodynamic
limit. At a stationary point of the energy, the centre tensor $A_C^i$ of every site and the
bond tensor $C^i$ of every bond are the lowest eigenvectors of their effective Hamiltonians,
built from the exact environments of the infinite chain, and they are consistent with
canonical tensors:
```math
H_{A_C}^i A_C^i = E_{A_C} A_C^i , \qquad H_C^i C^i = E_C C^i , \qquad
A_C^i = A_L^i C^i = C^{i-1} A_R^i .
```
An iteration of VUMPS solves these eigenvalue problems with the current environments, makes
canonical tensors out of the new $A_C$ and $C$, and computes the environments of the new
state. The distance from a stationary point is measured by the *Galerkin error*, the norm of
the part of $H_{A_C} A_C$ outside the span of $A_L$ (the gradient of the energy in the tangent
space). It is absolute, in units of energy.

In this tutorial we compute the ground state of the infinite spin-$1/2$ Heisenberg chain,
```math
H = \sum_j \vec S_j \cdot \vec S_{j+1}
  = \sum_j \left[ S^z_j S^z_{j+1} + \tfrac{1}{2} \left( S^+_j S^-_{j+1} + S^-_j S^+_{j+1} \right) \right] ,
```
whose exact energy per site is $\tfrac14 - \ln 2$, with a unit cell of two sites and $S^z$
conserved, and we measure its entanglement, its correlation length and a correlation
function.

## The code

```julia
using ITensors, ITensorMPS, TenNetLib

let
    L = 2
    sites = unitcell_siteinds(siteinds("S=1/2", L; conserve_qns = true))

    os = OpStrings()
    for j = 1 : L
        os += 1.0, "Sz" => j, "Sz" => j + 1
        os += 0.5, "S+" => j, "S-" => j + 1
        os += 0.5, "S-" => j, "S+" => j + 1
    end
    H = UnitCellMPO(os, sites)

    psi0 = random_unitcell_mps(sites; linkdims = 8)
    sysenv = UnitCellEnvs(psi0, H)
    params = VUMPSParams(; maxdim = [32, 64, 128], niter = [100, 100, 400], cutoff = 1e-12,
                         galerkin_tol = 1e-8, expand_cutoff = 1e-8)
    data = vumps!(sysenv, params)

    energy = sysenv.energy / L
    psi = getpsi(sysenv)

    S = entanglement_entropy(psi, L)
    xi = correlation_length(psi)
    phi = make_finite_mps(psi, 40)
    czz = [measure(Float64, phi, ["Sz" => 2, "Sz" => 2 + r]) for r = 1 : 30]
    println(energy, "  ", S, "  ", xi)
end
```

The same script is in [`examples/vumps.jl`](https://github.com/titaschanda/TenNetLib.jl/blob/main/examples/vumps.jl) of the repository.

## Step by step

The snippets below use the variables of the code above: `L`, `sites`, `os`, `H`, `psi0`,
`sysenv`, `params`, `data` and `psi`.

### The site indices of one cell

```julia
sites = unitcell_siteinds(siteinds("S=1/2", L; conserve_qns = true))
```

`unitcell_siteinds` takes the site indices of one cell and adds the cell tag `"c=1"`. Every
object of the infinite chain is made from these indices. With QNs, every cell carries the same
charge, here $S^z = 0$ per cell, the default; the QN labels of the sites are shifted so that
each cell is neutral. A cell with a non-zero charge is shown in
[the how-to guides](howto.md#Choosing-the-charge-of-a-cell).

### The Hamiltonian

```julia
os = OpStrings()
for j = 1 : L
    os += 1.0, "Sz" => j, "Sz" => j + 1
    os += 0.5, "S+" => j, "S-" => j + 1
    os += 0.5, "S-" => j, "S+" => j + 1
end
H = UnitCellMPO(os, sites)
```

The terms of the infinite chain are written once per cell, each with its first site in the
cell. A site beyond $L$ belongs to the next cell: for `j = L`, `"Sz" => L + 1` is the first
site of the next cell. `UnitCellMPO` builds the infinite MPO of the sum over all cells.

With $S^z$ conserved, the Hamiltonian is written with $S^\pm$. Without QNs it can also be
written with $\vec S \cdot \vec S$:

```julia
dsites = unitcell_siteinds(siteinds("S=1/2", L))
dos = OpStrings()
for j = 1 : L
    dos += 1.0, "Sx" => j, "Sx" => j + 1
    dos += 1.0, "Sy" => j, "Sy" => j + 1
    dos += 1.0, "Sz" => j, "Sz" => j + 1
end
dH = UnitCellMPO(dos, dsites)
```

### The starting state and the environments

```julia
psi0 = random_unitcell_mps(sites; linkdims = 8)
sysenv = UnitCellEnvs(psi0, H)
```

`random_unitcell_mps` gives a random state with bond dimensions up to 8, in the charge sector
of the site indices, in the mixed canonical form. `UnitCellEnvs` computes the environments of
`H` for it: the contractions of the half-infinite chains on both sides of every bond, which
are fixed points of the transfer matrix with the MPO. `sysenv.energy` is the energy per cell
of the state.

### The schedule

```julia
params = VUMPSParams(; maxdim = [32, 64, 128], niter = [100, 100, 400], cutoff = 1e-12,
                     galerkin_tol = 1e-8, expand_cutoff = 1e-8)
```

`vumps!` runs in stages of growing bond dimension, as `dmrg!` does. In each stage, the bonds
grow toward `maxdim[k]`: directions are added to them with zero weight, chosen from the
two-site update of each bond, so that the state does not change, and the next iterations fill
them. The iterations continue until the Galerkin error is below `galerkin_tol[k]`, and then
every bond is truncated with `cutoff[k]`. The iterations of a stage are split in two: about
half of `niter[k]` come before the truncation, and the rest are left for a *round* after it,
in case the truncation removed states. The run stops early when the truncation shows that
every bond needs fewer states than the bond dimension of its stage.

`galerkin_tol` is absolute, in units of energy: choose it relative to the energy scale of the
Hamiltonian. `expand_cutoff` is the relative cutoff of the growth: a smaller value keeps the
growth adding directions at large bond dimensions, which a critical chain like this one needs.

### The run

```julia
data = vumps!(sysenv, params)
```

`vumps!` changes `sysenv` in place: after the run it holds the final state and its
environments, and the run can be continued with another call. It returns a
[`VUMPSData`](@ref VUMPSData), the record of every iteration: `data.energy` (per site),
`data.entropy` (at the cell edge), `data.maxchi`, `data.galerkin` and `data.time`, and the
truncations.

`vumps!` prints the parameters of every stage, two lines per iteration (the energy per site,
the entanglement entropy at the edge of the cell, the largest bond dimension, the change of the
energy, the Galerkin error and the time), and every growth and truncation. A warning at the end
says if the last stage has not converged. `outputlevel = 0` silences the output; with
`outputlevel = 2`, the lowest eigenvalues of the effective Hamiltonians and the time of each
step are printed as well.

### The result

```julia
energy = sysenv.energy / L
psi = getpsi(sysenv)
```

`sysenv.energy` is the energy per cell, so the energy per site is `sysenv.energy / L`.
`getpsi` returns a copy of the state. The same calculation is also a single call,
`energy, psi = vumps(psi0, H, params)`, which leaves `psi0` unchanged.

## Measuring the state

```julia
S = entanglement_entropy(psi, L)
xi = correlation_length(psi)
phi = make_finite_mps(psi, 40)
czz = [measure(Float64, phi, ["Sz" => 2, "Sz" => 2 + r]) for r = 1 : 30]
```

 - `entanglement_entropy(psi, L)` is the entropy of the half-infinite chain left of the bond
   between two cells, from the singular values of $C^L$; `entanglement_entropy(psi)` gives it
   for every bond of the cell.
 - `correlation_length(psi)` is $\xi = -L / \ln |\lambda_2|$ in sites, from the second
   eigenvalue of the transfer matrix. For a critical chain like this one, $\xi$ is finite at a
   finite bond dimension and grows with it.
 - `make_finite_mps(psi, 40)` is a window of the sites $1, \ldots, 40$: an ordinary `MPS` of
   $42$ sites, whose first and last sites stand for the rest of the chain. Every quantity of
   the window is exact. Site $j$ of the chain is site $j + 1$ of the window, so
   `["Sz" => 2, "Sz" => 2 + r]` is $\langle S^z_1 S^z_{1+r} \rangle$. It decays as a power law
   up to distances of the order of `xi`, and exponentially beyond.

## Where to go next

The [how-to guides](howto.md) continue from this ground state, one task per section:

 - [continuing a run and changing the bond dimension](howto.md#Continuing-a-run-and-changing-the-bond-dimension),
 - [measuring through a window](howto.md#Measuring-through-a-window), and
   [correlation lengths and overlaps](howto.md#Correlation-lengths-and-overlaps),
 - [the parallel update and closing the gauge](howto.md#The-parallel-update-and-closing-the-gauge),
 - [choosing the parameters](howto.md#Choosing-the-parameters).

**Next:** [Tutorial: iDMRG, then VUMPS](tutorial_idmrg.md).
