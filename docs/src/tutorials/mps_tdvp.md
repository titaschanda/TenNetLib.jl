# Time evolution of MPS

This page evolves an MPS in real and imaginary time by the time dependent variational
principle (TDVP), with single-site, two-site, and dynamical updates, Global Subspace Expansion,
and time-dependent Hamiltonians. All the examples on this page can be run one after the other.

```julia
using ITensors, ITensorMPS, TenNetLib
```

!!! info "Convention"
    `tdvpsweep!(engine, time_step)` applies $e^{\,\mathrm{time\_step}\, H}$ to the state.
    For real time with step $\delta t$, use `time_step = -im * dt`; for imaginary time, use
    `time_step = -dt`. Each sweep (left to right, then right to left) evolves by the whole
    `time_step`: each half sweep evolves by half of it, which makes the integration of second
    order.

## A quench

We start from the Néel state $|\uparrow\downarrow\uparrow\downarrow\cdots\rangle$ and evolve it with
the Heisenberg chain of $N = 16$ spins, measuring the staggered magnetization and the
entanglement entropy as they evolve.

```julia
N = 16
sites = siteinds("S=1/2", N; conserve_qns = true)
os = OpStrings()
for j = 1 : N - 1
    os += 1.0, "Sz" => j, "Sz" => j + 1
    os += 0.5, "S+" => j, "S-" => j + 1
    os += 0.5, "S-" => j, "S+" => j + 1
end
H = MPO(os, sites)
psi0 = MPS(sites, [isodd(n) ? "Up" : "Dn" for n = 1 : N])

staggered(psi) = sum((-1)^(j + 1) * measure(Float64, psi, "Sz", j) for j = 1 : N) / N
```

`TDVPEngine` holds the state, its environments and the history of the sweeps. Each call of
`tdvpsweep!` evolves by one time step:

```julia
dt = 0.05
engine = TDVPEngine(psi0, H)
times = Float64[]
mags = Float64[]
for step = 1 : 20
    tdvpsweep!(engine, -im * dt; nsite = 2, maxdim = 64, cutoff = 1e-10, outputlevel = 0)
    push!(times, abstime(engine))
    push!(mags, staggered(getpsi(engine)))
end
mags      # decays from 0.5
```

The engine gives the state and the data of the last sweep:

```julia
psi = getpsi(engine)   # (shallow) copy of the state
abstime(engine)        # total time evolved: 20 * 0.05
sweepcount(engine)     # number of sweeps
getenergy(engine)      # energy, conserved by real-time TDVP
getentropy(engine)     # mid-chain entanglement entropy
maxchi(engine)         # largest bond dimension
sweeperror(engine)     # largest truncation error of the last sweep
totalerror(engine)     # sum of the largest truncation errors of all the sweeps
sweepdata(engine)      # the whole history, as a `SweepData`
```

## Single-site, two-site and dynamical updates

`nsite` chooses the update:
 - `nsite = 2`: two-site TDVP. The bond dimension grows as needed, up to `maxdim`; the
   truncation (by `cutoff` and `maxdim`) is the source of the error.
 - `nsite = 1`: single-site TDVP. It is cheaper and conserves the energy and the norm exactly,
   but the bond dimension does not grow.
 - `nsite = "dynamic"`: at each bond, single-site or two-site, whichever is needed. A bond
   that has reached `maxdim` gets a single-site update. Otherwise, a two-site update is chosen
   when the weight that it would add to new directions, $|\delta t|^2 \epsilon$ (see
   [`dynamic_fullsweep!`](@ref)), is larger than `dynamic_threshold` (by default `cutoff`).
   With `extendat = n`, a Global Subspace Expansion (see below) is made at the first sweep and
   at every `n`th sweep.

```julia
engine = TDVPEngine(psi0, H)
for step = 1 : 20
    tdvpsweep!(engine, -im * dt; nsite = "dynamic", maxdim = 64, cutoff = 1e-10,
               extendat = 5, outputlevel = 0)
end
staggered(getpsi(engine)) - mags[end]    # ≈ 1e-6
```

The dynamical updates are usually much faster than two-site updates for the same accuracy,
because most bonds need only single-site updates once they have grown.

## Global Subspace Expansion

Single-site TDVP can be combined with Global Subspace Expansion
([Phys. Rev. B **102**, 094315 (2020)](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.102.094315)),
which enlarges the basis of every bond with the directions of the Krylov vectors
$H|\psi\rangle, H^2|\psi\rangle, \ldots$, without changing the state. This lets single-site TDVP
start from a product state:

```julia
engine = TDVPEngine(psi0, H)
for step = 1 : 20
    step % 5 == 1 && krylov_extend!(engine; extension_krylovdim = 3, outputlevel = 0)
    tdvpsweep!(engine, -im * dt; nsite = 1, maxdim = 64, cutoff = 1e-10, outputlevel = 0)
end
staggered(getpsi(engine)) - mags[end]    # ≈ 1e-3: the projection error of one-site TDVP
```

The options of the expansion are `extension_krylovdim` (the number of Krylov vectors),
`extension_applyH_maxdim` and `extension_applyH_cutoff` (the truncation of $H|\psi\rangle$),
and `extension_cutoff` (the truncation of the added basis).

## Imaginary time

With a real `time_step = -dt`, the evolution $e^{-\delta t H}$ projects onto the ground state.
The state is normalized after each local update (`normalize = true`, the default):

```julia
engine = TDVPEngine(psi0, H)
for step = 1 : 30
    tdvpsweep!(engine, -0.2; nsite = 2, maxdim = 64, cutoff = 1e-12, outputlevel = 0)
end
getenergy(engine)    # close to the ground-state energy
```

With `normalize = false`, the norm of the state follows $\|e^{-\tau H}\psi\|$; the energies
reported by the engine are still those of the normalized state.

## Time-dependent Hamiltonians

`updateH!` replaces the Hamiltonian of the engine. For a Hamiltonian $H(t)$, it can be
updated at every step, e.g., at the middle of the step. Here a field on the first site is
switched on linearly in time:

```julia
function hamiltonian(t)
    ost = copy(os)
    ost += min(t, 1.0), "Sz" => 1
    return MPO(ost, sites)
end

engine = TDVPEngine(psi0, hamiltonian(0.0))
for step = 1 : 20
    t = (step - 0.5) * dt
    updateH!(engine, hamiltonian(t))
    tdvpsweep!(engine, -im * dt; nsite = 2, maxdim = 64, cutoff = 1e-10, outputlevel = 0)
end
measure(Float64, getpsi(engine), "Sz", 1)
```

!!! note
    This first-order update of the Hamiltonian is crude. For fast changes, use smaller time
    steps, or a higher-order scheme.

## Penalty states

As for DMRG, `TDVPEngine(psi0, H, Ms; weight)` adds `weight` times the projectors onto the
states `Ms` to the Hamiltonian. In imaginary time, this projects onto the lowest state
orthogonal to `Ms`:

```julia
_, gs = dmrg2(psi0, H, DMRGParams(; maxdim = [64], nsweeps = [6]); outputlevel = 0)
engine = TDVPEngine(psi0, H, [gs]; weight = 10.0)
for step = 1 : 30
    tdvpsweep!(engine, -0.2; nsite = 2, maxdim = 64, cutoff = 1e-12, outputlevel = 0)
end
getenergy(engine)    # first excited energy (plus weight times the overlap with gs, ≈ 0)
```

## Full control: sweeps and local updates

`tdvpsweep!` calls `fullsweep!` (or `dynamic_fullsweep!`) with the solver `exp_solver`, half
of the time step for each half sweep, and the reverse (backward) steps of TDVP. The same can
be done by hand on a `StateEnvs`:

```julia
sysenv = StateEnvs(psi0, H)
swdata = SweepData()
for step = 1 : 20
    fullsweep!(sysenv, exp_solver, 2, swdata; time_step = -0.5im * dt, maxdim = 64,
               cutoff = 1e-10, outputlevel = 0)
end
staggered(getpsi(sysenv)) ≈ mags[end]
```

An engine can also be made from an existing `StateEnvs`, e.g., with a user-defined
environment: `TDVPEngine(sysenv)`.

The options of the solver `exp_solver` (`solver_tol`, `solver_krylovdim`, `solver_maxiter`,
...) are passed to `exponentiate` of [KrylovKit.jl](https://github.com/Jutho/KrylovKit.jl).
