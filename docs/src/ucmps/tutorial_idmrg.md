# Tutorial: iDMRG, then VUMPS

Infinite DMRG finds the ground state of an infinite chain by growing a finite one: every step
inserts new sites in the middle, optimizes them in the environment of the sites already there,
and keeps the result in the environments. With a unit cell of $L$ sites the middle is a whole
cell, optimized by a DMRG sweep. TenNetLib.jl starts from the fixed-point environments of a
[`UnitCellEnvs`](@ref UnitCellEnvs) and moves them across the cell with every update, so that
each sweep adds one cell to each side of the system. Once the sweeps have converged, the
tensors of the cell are those of the infinite state.

![iDMRG on a unit cell](../assets/figures/ucmps_idmrg.svg)
*iDMRG on a unit cell of four sites, with the centre on site 3: the environments of the system
outside the cell, the cell being swept, and the growth of the system by one cell on each side
with every sweep.*

The functions and options are those of the finite DMRG: `idmrg!` runs the stages of a
[`DMRGParams`](@ref), and `idmrg1` and `idmrg2` are the high-level functions. In this tutorial
we compute the ground state of the infinite Heisenberg chain of the
[VUMPS tutorial](tutorial_vumps.md) with two-site iDMRG, and then bring it to a stationary
point of the energy with VUMPS, which also tells how close the iDMRG state was.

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
    params = DMRGParams(; maxdim = [32, 64, 128], nsweeps = [20, 20, 40], cutoff = 1e-12)
    swdata = idmrg!(sysenv, params, 2; energy_err_goal = 1e-10)
    energy_idmrg = sysenv.energy / L

    err = galerkin_error(sysenv)
    data = vumps!(sysenv, VUMPSParams(; maxdim = 128, niter = 200, cutoff = 1e-12,
                                      galerkin_tol = 1e-8))
    energy = sysenv.energy / L
    psi = getpsi(sysenv)
    println(energy_idmrg, "  ", energy, "  ", maxlinkdim(psi))
end
```

The same script is in [`examples/idmrg.jl`](https://github.com/titaschanda/TenNetLib.jl/blob/main/examples/idmrg.jl) of the repository.

## Step by step

The snippets below use the variables of the code above: `L`, `sites`, `H`, `psi0`, `sysenv`,
`params`, `swdata` and `psi`. The site indices and the Hamiltonian are those of the
[VUMPS tutorial](tutorial_vumps.md#Step-by-step).

### The schedule

```julia
params = DMRGParams(; maxdim = [32, 64, 128], nsweeps = [20, 20, 40], cutoff = 1e-12)
```

`params` means what it means for `dmrg2`: three stages of growing bond dimension, each with
its number of sweeps. Two-site sweeps grow the bonds by themselves, so no noise is needed.

### The sweeps

```julia
swdata = idmrg!(sysenv, params, 2; energy_err_goal = 1e-10)
```

The last argument chooses two-site updates. A two-site sweep updates the bonds $1, \ldots, L$
from left to right, the last of them being the bond between two cells, and then the bonds
back. At the bond between two cells, the update starts from a guess built from the other side
of the cell with the inverse of the bond tensor $C$. Far from convergence these guesses are
poor, which is why iDMRG gives the eigensolver more Krylov vectors than the finite DMRG
(`solver_krylovdim = 10` by default).

The eigenvalue of an update is the energy of the whole grown system. The energy per site of a
sweep is the growth of that eigenvalue between two updates at the same position, divided by
the number of sites added in between; `swdata.energy` holds these estimates.

### The checks

As in infinite DMRG generally, the convergence is checked every `nsweeps_check = 10` sweeps of
a stage, not after every sweep: the energy per site changes by little from one sweep to the
next even far from convergence. At a check, the change of the energy per sweep, averaged since
the previous check, is compared with `energy_err_goal`, and a stage whose change is smaller
ends early. A check counts only if the sweeps before it had no noise. After every check and at
the end of every stage, a few *environment sweeps* move the environments with the truncation
of the stage but without optimizing, which brings them closer to their fixed points.

### The end of the run

At the end, `idmrg!` brings the state to the mixed canonical form and computes its
environments again as fixed points: `sysenv.energy / L` is then the exact energy per site of
the returned state, not an estimate. The cell left by the sweeps is not exactly in canonical
form until the sweeps have converged; if it is far from it, `idmrg!` warns that the returned
state may differ from the state of the sweeps.

The same run is also a single call, `energy, psi = idmrg2(psi0, H, params)`, which leaves
`psi0` unchanged.

### From iDMRG to VUMPS

```julia
err = galerkin_error(sysenv)
data = vumps!(sysenv, VUMPSParams(; maxdim = 128, niter = 200, cutoff = 1e-12,
                                  galerkin_tol = 1e-8))
```

iDMRG and VUMPS share `sysenv`. `galerkin_error` measures how far the iDMRG state is from a
stationary point of the energy, the quantity in which VUMPS measures its convergence. A few
VUMPS iterations then bring the state to such a point at the same bond dimension; the state of
iDMRG is a much better start for them than a random one.

## Where to go next

The [how-to guides](howto.md) continue from here:

 - [single-site iDMRG with noise](howto.md#Single-site-iDMRG-with-noise),
 - [iDMRG sweeps by hand](howto.md#Reading-the-state-after-iDMRG-sweeps-by-hand), and
   reading the state between them,
 - [choosing the parameters](howto.md#Choosing-the-parameters) of iDMRG.

**Next:** [How-to guides for infinite MPS](howto.md).
