# Ground and excited states of MPS

This page finds ground and excited states of a matrix product state (MPS) by the density
matrix renormalization group (DMRG), at every level of abstraction of the library: first with
one function call, then with more and more control, down to single local updates. All the
examples on this page can be run one after the other.

```julia
using ITensors, ITensorMPS, TenNetLib
```

As an example, we take the frustrated $J_1$–$J_2$ Heisenberg chain of $N = 20$ spins 1/2,
```math
H = \sum_{j} \vec{S}_j \cdot \vec{S}_{j+1} + J_2 \sum_{j} \vec{S}_j \cdot \vec{S}_{j+2},
```
with $J_2 = 0.2$, in the sector of total magnetization $S^z = 0$.

```julia
N = 20
J2 = 0.2
sites = siteinds("S=1/2", N; conserve_qns = true)

os = OpStrings()
for j = 1 : N - 1
    os += 1.0, "Sz" => j, "Sz" => j + 1
    os += 0.5, "S+" => j, "S-" => j + 1
    os += 0.5, "S-" => j, "S+" => j + 1
end
for j = 1 : N - 2
    os += J2, "Sz" => j, "Sz" => j + 2
    os += J2 / 2, "S+" => j, "S-" => j + 2
    os += J2 / 2, "S-" => j, "S+" => j + 2
end
H = MPO(os, sites)

# Initial state in the sector Sz = 0
psi0 = random_mps(sites, [isodd(n) ? "Up" : "Dn" for n = 1 : N]; linkdims = 4)
```

## One function call: `dmrg2` and `dmrg1`

The parameters of the sweeps are given by `DMRGParams`. The sweeps are organized in
**stages**: stage `ii` performs `nsweeps[ii]` sweeps with the maximum bond dimension
`maxdim[ii]`. The other parameters can be a number (the same for every stage) or a vector (one
value per stage):
 - `cutoff`: the discarded weight of the SVD truncation,
 - `noise`: the strength of the noise (density matrix perturbation) at the start of a stage,
 - `noisedecay`: the noise is divided by `noisedecay` after each sweep,
 - `disable_noise_after`: the noise is switched off after this many sweeps of the stage.

```julia
params = DMRGParams(; maxdim = [16, 32, 64], nsweeps = [4, 4, 4], cutoff = 1e-12,
                    noise = [1e-3, 1e-5, 0.0], noisedecay = 2.0,
                    disable_noise_after = [3, 3, 1])

# Two-site DMRG
en, psi = dmrg2(psi0, H, params)

# Single-site DMRG
en1, psi1 = dmrg1(psi0, H, params; outputlevel = 0)
```

Two-site DMRG grows the bond dimension by itself. Single-site DMRG is faster, but needs the
noise (or a subspace expansion, see below) to grow the bond dimension.

`outputlevel = 1` (the default) prints a summary after every sweep, `outputlevel = 2` after
every local update, and `outputlevel = 0` nothing. The convergence criteria
`energyErrGoal` and `entropyErrGoal` stop a stage early when the change of the energy, or of
the mid-chain entropy, between two sweeps is below the given value (only once the noise is
off):

```julia
en, psi = dmrg2(psi0, H, params; energyErrGoal = 1e-10, outputlevel = 0)
```

The same functions accept the Hamiltonian as a `CouplingModel`, or as a `Vector{MPO}` whose
sum is the Hamiltonian:

```julia
en_cm, _ = dmrg2(psi0, CouplingModel(os, sites), params; outputlevel = 0)

# H = H1 + H2: nearest and next-nearest neighbours
H1 = MPO(os[1 : 3 * (N - 1)], sites)
H2 = MPO(os[3 * (N - 1) + 1 : end], sites)
en_sum, _ = dmrg2(psi0, [H1, H2], params; outputlevel = 0)

en ≈ en_cm ≈ en_sum    # true
```

## Excited states

Excited states are found by adding to the Hamiltonian `weight` times the projectors onto
states already found, $H + w \sum_k |\psi_k\rangle\langle\psi_k|$. The weight must be larger than
the gap to the state looked for.

```julia
en_1, psi_1 = dmrg2(psi0, H, [psi], params; weight = 10.0, outputlevel = 0)
en_2, psi_2 = dmrg2(psi0, H, [psi, psi_1], params; weight = 10.0, outputlevel = 0)

en, en_1, en_2           # the three lowest levels with Sz = 0
abs(inner(psi, psi_1))   # ≈ 0
```

## More control: `StateEnvs` and `dmrg!`

`StateEnvs` holds the state together with its environments (the contractions of
$\langle\psi|H|\psi\rangle$ on the left and on the right of each site). `dmrg!` runs the sweeps of
`DMRGParams` on it and returns the `SweepData`, the history of the sweeps:

```julia
sysenv = StateEnvs(psi0, H)
swdata = dmrg!(sysenv, params, 2; outputlevel = 0)   # 2: two-site updates

swdata.energy[end]      # energy after the last sweep
swdata.maxchi           # largest bond dimension after each sweep
swdata.entropy          # mid-chain entanglement entropy after each sweep
swdata.maxtruncerr      # largest truncation error of each sweep
```

The state is kept in the `StateEnvs`, so the sweeps can go on with other parameters. Often,
a few single-site sweeps without noise after the two-site sweeps improve the convergence:

```julia
params1 = DMRGParams(; maxdim = [64], nsweeps = [4], cutoff = 0.0)
dmrg!(sysenv, params1, 1; outputlevel = 0)

psi = getpsi(sysenv)    # (shallow) copy of the state
```

!!! warning "`getpsi` and `sysenv.psi`"
    `getpsi(sysenv)` returns a copy of the state, which can be measured or changed without
    affecting `sysenv`. `sysenv.psi` is the state itself: measuring it moves its orthogonality
    center, and the environments of `sysenv` are then out of date if the sweeps go on.

The excited states work in the same way, with the penalty states given to `StateEnvs`:

```julia
sysenv_1 = StateEnvs(psi0, H, [psi]; weight = 10.0)
swdata_1 = dmrg!(sysenv_1, params, 2; outputlevel = 0)
swdata_1.energy[end]    # ≈ en_1
```

## Changing the Hamiltonian: `updateH!`

`updateH!` replaces the Hamiltonian of a `StateEnvs`, e.g., to follow the ground state while a
parameter changes slowly. All the environments are recalculated.

```julia
sysenv = StateEnvs(psi0, H)
energies = Float64[]
for h in (0.0, 0.1, 0.2, 0.3)
    osh = copy(os)
    for j = 1 : N
        osh += h * (-1)^j, "Sz" => j      # a staggered field (it conserves Sz)
    end
    updateH!(sysenv, MPO(osh, sites))
    sw = dmrg!(sysenv, DMRGParams(; maxdim = [64], nsweeps = [4]), 2; outputlevel = 0)
    push!(energies, sw.energy[end])
end
energies
```

## Full control: sweeps and local updates

`dmrg!` is a loop over `fullsweep!`, which performs one sweep (left to right, then right to
left) with a given solver and given truncation parameters. `fullsweep!` fills a `SweepData`
and returns the changes of the energy and of the entropy:

```julia
sysenv = StateEnvs(psi0, H)
swdata = SweepData()
for sweep = 1 : 8
    noise = sweep <= 4 ? 1e-4 / sweep : 0.0
    dE, dS = fullsweep!(sysenv, eig_solver, 2, swdata; maxdim = 64, cutoff = 1e-12,
                        noise = noise, outputlevel = 0)
end
swdata.energy[end]
```

A sweep is a loop over `update_position!`, which updates one site (`nsite = 1`) or one bond
(`nsite = 2`). Here is a two-site sweep written by hand; the update at the bond `(j, j + 1)`
moves the orthogonality center in the direction given by `"left"` (left to right) or
`"right"` (right to left):

```julia
sysenv = StateEnvs(psi0, H)
energy = 0.0
for sweep = 1 : 6
    for j = 1 : N - 1
        energy, truncerr, spectrum = update_position!(sysenv, eig_solver, j, 2, "left";
                                                      maxdim = 64, cutoff = 1e-12)
    end
    for j = N - 1 : -1 : 1
        energy, truncerr, spectrum = update_position!(sysenv, eig_solver, j, 2, "right";
                                                      maxdim = 64, cutoff = 1e-12)
    end
end
energy
```

The options of the solver (`solver_tol`, `solver_krylovdim`, `solver_maxiter`, ...) can be given
at every level, from `dmrg2` to `update_position!`. They are passed down to
[KrylovKit.jl](https://github.com/Jutho/KrylovKit.jl).

## Global Subspace Expansion

Single-site DMRG cannot grow the bond dimension by itself. Instead of the noise, the
Global Subspace Expansion (GSE) of
[Phys. Rev. B **102**, 094315 (2020)](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.102.094315)
adds to the basis of each bond the directions of the Krylov vectors $H|\psi\rangle$,
$H^2|\psi\rangle$, ..., without changing the state. It can also help to escape from local
minima.

```julia
sysenv = StateEnvs(random_mps(sites, [isodd(n) ? "Up" : "Dn" for n = 1 : N]; linkdims = 2), H)
for sweep = 1 : 6
    krylov_extend!(sysenv; extension_krylovdim = 3, extension_applyH_maxdim = 40,
                   outputlevel = 0)
    fullsweep!(sysenv, eig_solver, 1, SweepData(); maxdim = 64, cutoff = 1e-12,
               outputlevel = 0)
end
maxlinkdim(getpsi(sysenv))
```

!!! warning
    GSE can produce very large bond dimensions. Choose `extension_applyH_maxdim` and
    `extension_cutoff` with care.

## Measurements

`measure` computes local and multi-site expectation values; `entropy` and `bond_spectrum`
the entanglement of the bonds. They divide by the norm of the state, and move its
orthogonality center: use them on a copy (`getpsi`) if the sweeps go on.

```julia
psi = getpsi(sysenv)

measure(psi, "Sz", 1)                        # <Sz_1>
measure(psi, "Sz")                           # <Sz_j> for every site
measure(psi, "Sz"; sites = 1 : 5)            # for some sites
measure(psi, ["Sz" => 1, "Sz" => 10])        # <Sz_1 Sz_10>
measure(psi, ["S+" => 3, "S-" => 8])         # <S+_3 S-_8>
measure(Float64, psi, ["Sz" => 1, "Sz" => 2])   # real result

# Operators given as ITensors
s = removeqns.(sites)
measure(psi, [op("Sx", s[2]), op("Sx", s[7])])

entropy(psi, N ÷ 2)                          # entanglement entropy of the middle bond
entropy(psi)                                 # of every bond
bond_spectrum(psi, N ÷ 2)                    # Schmidt values squared at the middle bond
bond_spectrum(psi, N ÷ 2; by_charge = true)  # grouped by the Sz of the left half
```

Operators that do not conserve the QNs (like $S^x$) can be measured on a QN-conserving state by
giving them as ITensors without QNs, as above.
