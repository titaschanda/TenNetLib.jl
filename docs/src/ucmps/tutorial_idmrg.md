# Tutorial: iDMRG, then VUMPS

Infinite DMRG (iDMRG) finds the ground state of an infinite chain by growing a finite one. The
unit cell sits in the middle of the system. Each DMRG sweep over the cell adds one cell to
each side of the system (two cells with two-site updates on a cell of two sites, as here).
Once the sweeps have converged, the tensors of the cell are those of the infinite state. The
functions and options are those of the finite DMRG: `idmrg2` and `idmrg1` work as `dmrg2` and
`dmrg1`.

![iDMRG on a unit cell](../assets/figures/ucmps_idmrg.svg)
*iDMRG on a unit cell of four sites, with the center on site 3: the environments of the system
outside the cell, the cell being swept, and the growth of the system by one cell on each side
with every sweep.*

In this tutorial, we compute the ground state of the infinite Heisenberg chain of the
[VUMPS tutorial](tutorial_vumps.md) with two-site iDMRG. We then bring it to a stationary
point of the energy with VUMPS, and compare the two energies.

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

    params = DMRGParams(; maxdim = [32, 64, 128],
                        nsweeps = [20, 20, 40],
                        cutoff = 1e-12)

    energy_idmrg, psi_idmrg = idmrg2(psi0, H, params; energy_err_goal = 1e-10)

    params_vumps = VUMPSParams(; maxdim = 128,
                               niter = 400,
                               cutoff = 1e-12,
                               galerkin_tol = 1e-6)

    energy, psi = vumps(psi_idmrg, H, params_vumps)

    println(energy_idmrg, "  ", energy, "  ", maxlinkdim(psi))
end
```

The same script is in
[`examples/idmrg.jl`](https://github.com/titaschanda/TenNetLib.jl/blob/main/examples/idmrg.jl)
of the repository.

## Step by step

The snippets below use the variables of the code above (`L`, `sites`, `H`, `psi0`, `params`,
`energy_idmrg`, `psi_idmrg`, `params_vumps`, `energy`, `psi`) as if they were defined at the
top level. The site indices, the Hamiltonian and the initial state are those of the
[VUMPS tutorial](tutorial_vumps.md#Step-by-step).

### The parameters

`params` is a [`DMRGParams`](@ref), as for `dmrg2`. It sets three stages of growing bond
dimension, each with its number of sweeps. Two-site sweeps grow the bonds by themselves, so
no noise is needed:

```julia
params = DMRGParams(; maxdim = [32, 64, 128],
                    nsweeps = [20, 20, 40],
                    cutoff = 1e-12)
```

### Running iDMRG

`idmrg2` runs two-site sweeps, as `dmrg2` does for a finite MPS. It returns the energy per
site and the final state, and does not change `psi0`:

```julia
energy_idmrg, psi_idmrg = idmrg2(psi0, H, params; energy_err_goal = 1e-10)
```

A sweep updates the bonds $1, \ldots, L$ from left to right, and then goes back. The last of
these bonds, bond $L$, is the bond between two cells. After every sweep, `idmrg2` prints the
energy per site. This energy is estimated from the growth of the energy of the whole system
during the sweep. The sweeps are explained in detail in
[how it works](advanced.md#The-sweeps-of-iDMRG).

### The checks

As in the finite DMRG, `energy_err_goal` can end a stage early (see
[ending a stage early](../start/parameters.md#Ending-a-stage-early)). iDMRG, however, tests it
only at a *check*, which comes every `nsweeps_check` sweeps of a stage (10 by default). The
reason is that the energy per site changes little from one sweep to the next, even far from
convergence.

At a check, iDMRG computes the change of the energy per site per sweep, averaged over the
sweeps since the previous check or since the start of the stage. If this change is smaller than
`energy_err_goal`, the stage ends early. A check counts only if the sweeps before it had no
noise. The first check of the run has no earlier energy to compare with, so it never ends a
stage. The first stage here has two checks: the first never ends it, and the second comes
after its last sweep. This stage therefore always runs all its sweeps.

After every check and at the end of every stage, a few *environment sweeps* follow; they are
the lines `Environment sweep` of the output. These sweeps repeat the updates without the
eigensolver, which brings the environments closer to their fixed points.

### The end of the run

At the end, `idmrg2` brings the state to the mixed canonical form and computes its
environments again as fixed points. The returned `energy_idmrg` is therefore the exact energy
per site of the returned state, not an estimate. The cell left by the sweeps is in canonical
form only once the sweeps have converged. When it is far from canonical, `idmrg2` warns that
the returned state may differ from the state of the sweeps.

### From iDMRG to VUMPS

VUMPS then starts from the state of iDMRG, which is a much better start than a random state.
It brings this state to a stationary point of the energy at the same bond dimension. Given as
one number, `maxdim` in `VUMPSParams` makes a single stage:

```julia
params_vumps = VUMPSParams(; maxdim = 128,
                           niter = 400,
                           cutoff = 1e-12,
                           galerkin_tol = 1e-6)

energy, psi = vumps(psi_idmrg, H, params_vumps)
```

The code ends by printing both energies per site, `energy_idmrg` and `energy`, and the
largest bond dimension of the final state. The difference of the two energies shows how far
the iDMRG state was from the stationary point at this bond dimension.

### The same run with `idmrg!`

Just as `vumps` is built on `vumps!` (see
[the VUMPS tutorial](tutorial_vumps.md#The-same-run-with-vumps!)), `idmrg2` is built on
`idmrg!`, which works on a [`UnitCellEnvs`](@ref UnitCellEnvs). The iDMRG part of the run,
written with `idmrg!`:

```julia
sysenv = UnitCellEnvs(psi0, H)
swdata = idmrg!(sysenv, params, 2; energy_err_goal = 1e-10)

energy_idmrg = sysenv.energy / L
psi_idmrg = getpsi(sysenv)
```

The third argument of `idmrg!` chooses the updates, as for `dmrg!` of a finite MPS: `2` for
two-site updates, `1` for single-site updates. `idmrg!` changes `sysenv` in place and returns
a [`SweepData`](@ref), whose `swdata.energy` holds the energy per site of every sweep. After
the run, `sysenv` holds the final state with its environments as fixed points, ready for more
sweeps or for VUMPS.

Since iDMRG and VUMPS share the `UnitCellEnvs`, VUMPS continues on `sysenv` in place. Before
the run, `galerkin_error` tells how far the iDMRG state is from a stationary point. It is the
error that VUMPS brings below `galerkin_tol`:

```julia
err = galerkin_error(sysenv)
data = vumps!(sysenv, params_vumps)
```

## Where to go next

The [how-to guides](howto.md) continue from here, one task per section:

 - [running single-site iDMRG with noise](howto.md#Running-single-site-iDMRG-with-noise),
 - [choosing the parameters](howto.md#Choosing-the-parameters) of iDMRG.

**Next:** [How-to guides for infinite MPS](howto.md).
