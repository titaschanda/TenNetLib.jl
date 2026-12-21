# Time evolution with TDVP

The time-dependent variational principle (TDVP) evolves an MPS in real or imaginary time. It
projects the Schrödinger equation onto the set of MPS of a given bond dimension. Like DMRG, it
sweeps through the MPS and updates two neighboring sites (two-site TDVP) or one site
(single-site TDVP) at a time. Where DMRG computes an eigenvector of the effective Hamiltonian,
TDVP applies its exponential to the local tensor.

In this tutorial, we start from the Néel state
$|\uparrow\downarrow\uparrow\downarrow\cdots\rangle$, evolve it with the Heisenberg chain
```math
H = \sum_{j=1}^{N-1} \vec{S}_j \cdot \vec{S}_{j+1}
  = \sum_{j=1}^{N-1} \left[ S^z_j S^z_{j+1} + \tfrac{1}{2} \left( S^+_j S^-_{j+1} + S^-_j S^+_{j+1} \right) \right] ,
```
and follow the decay of the staggered magnetization
$m_s = \frac{1}{N} \sum_j (-1)^{j+1} \langle S^z_j \rangle$. TDVP of loop-free networks is
the subject of [Time evolution on loop-free networks](lftn_tdvp.md).

## The code

```julia
using ITensors, ITensorMPS, TenNetLib

let
    N = 32
    sites = siteinds("S=1/2", N; conserve_qns = true)

    os = OpStrings()
    for j = 1 : N - 1
        os += 1.0, "Sz" => j, "Sz" => j + 1
        os += 0.5, "S+" => j, "S-" => j + 1
        os += 0.5, "S-" => j, "S+" => j + 1
    end
    H = MPO(os, sites)

    neel = [isodd(n) ? "Up" : "Dn" for n = 1 : N]
    psi0 = MPS(sites, neel)

    dt = 0.05
    engine = TDVPEngine(psi0, H)
    for step = 1 : 100
        tdvpsweep!(engine, -im * dt; nsite = 2, maxdim = 128, cutoff = 1e-12,
                   outputlevel = 0)

        psi = getpsi(engine)
        sz = measure(Float64, psi, "Sz")
        ms = 0.0
        for j = 1 : N
            ms += (-1)^(j + 1) * sz[j] / N
        end
        println(abstime(engine), "  ", ms)
    end
end
```

The same script is in [`examples/tdvp.jl`](https://github.com/titaschanda/TenNetLib.jl/blob/main/examples/tdvp.jl) of the repository.

## Step by step

The snippets in the rest of this tutorial use the variables of the code above (`N`, `sites`,
`H`, `psi0`, `dt`) as if they were defined at the top level.

### The initial state

The sites and the Hamiltonian are set up as in the [DMRG tutorial](dmrg.md). The initial state
is the Néel product state, made with `MPS` of ITensorMPS:

```julia
neel = [isodd(n) ? "Up" : "Dn" for n = 1 : N]
psi0 = MPS(sites, neel)
```

### The engine and the time step

A [`TDVPEngine`](@ref) holds the state, its environments, the time evolved so far, and the
history of the sweeps:

```julia
engine = TDVPEngine(psi0, H)
```

Each call of
[`tdvpsweep!`](@ref tdvpsweep!(::TDVPEngine{<:ProjEnv}, ::Union{Float64, ComplexF64})) runs
one sweep, which evolves the state by one time step.

!!! info "Convention"
    `tdvpsweep!(engine, time_step)` applies $e^{\tau H}$ to the state, where $\tau$ is
    `time_step`. For real time with step `dt`, use `time_step = -im * dt`; for imaginary time
    with step $\beta$, use `time_step` $= -\beta$. Each half sweep, from left to right and from
    right to left, evolves by half of `time_step`, which makes the integration second order.

With `nsite = 2`, each local update evolves the tensor of two neighboring sites, and splits it
again by an SVD truncated with `cutoff` and `maxdim`. The bond dimension grows with the
entanglement, up to `maxdim`. Once `maxdim` is reached, the truncation is the main source of
error.

### Results

[`getpsi`](@ref getpsi(::TDVPEngine)) returns a copy of the state, which can be measured
freely, and [`abstime`](@ref) the time evolved so far. The engine also keeps data of the
sweeps:

```julia
psi = getpsi(engine)
t = abstime(engine)
E = getenergy(engine)        # constant in real time, up to truncation errors
S = getentropy(engine)       # entanglement entropy of the middle bond
chi = maxchi(engine)         # largest bond dimension
err = totalerror(engine)     # sum of the largest truncation error of each sweep
```

## Single-site TDVP with Global Subspace Expansion

Single-site TDVP (`nsite = 1`) is cheaper than two-site TDVP and conserves the energy and the
norm, but it cannot increase the bond dimension. Started from a product state, whose bonds
have dimension one, the state would stay a product state; the Néel state of this example, with
the QNs conserved, would not change at all apart from a phase. The Global Subspace Expansion (GSE) of M. Yang and
S. R. White,
[Phys. Rev. B **102**, 094315 (2020)](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.102.094315),
solves this. [`krylov_extend!`](@ref krylov_extend!(::TDVPEngine)) adds to every bond new basis
states taken from the Krylov vectors $H|\psi\rangle$, $H^2|\psi\rangle$ and so on, which contain
the directions in which the state is about to evolve. The state itself does not change. The
energy and the norm are then conserved up to the truncations that follow each expansion.

The dynamic sweeps of the next section perform these expansions automatically. Written by hand,
the expansion is done here before the first step and then before every fifth step. The new
basis states have a small weight at first, so the sweep right after an expansion uses
`cutoff = 0.0`: otherwise its truncations would remove them before the state has evolved into
them.

```julia
engine = TDVPEngine(psi0, H)
for step = 1 : 100
    if step == 1 || step % 5 == 0
        # expand, then evolve without truncation by cutoff
        krylov_extend!(engine; extension_krylovdim = 3, extension_applyH_maxdim = 128,
                       extension_maxdim = 32)
        tdvpsweep!(engine, -im * dt; nsite = 1, maxdim = 128, cutoff = 0.0)
    else
        tdvpsweep!(engine, -im * dt; nsite = 1, maxdim = 128, cutoff = 1e-12)
    end
end
```

!!! warning "Set extension_maxdim"
    Without it, a bond can grow by up to about `extension_krylovdim * extension_applyH_maxdim`
    states at each expansion, and the sweeps that follow can become far slower (see
    [Choosing the parameters](../howto/parameters.md#Global-Subspace-Expansion)).

## Dynamic TDVP

At a given time of an evolution, the bond dimension usually has to grow on some bonds, but not
on bonds that have reached `maxdim` or whose entanglement has stopped growing. Only the bonds
that still grow need the expensive two-site updates. With `nsite = "dynamic"`, the
default of `tdvpsweep!`, the update is chosen bond by bond (see [`dynamic_fullsweep!`](@ref)):
 - a bond that has reached `maxdim` gets a single-site update;
 - any other bond gets a two-site update if that update would add more than
   `dynamic_threshold` (by default `cutoff`) of weight to new basis states, and a single-site
   update otherwise.

GSE is part of the dynamic sweeps. At the first sweep, and with `extendat = n` also at the
sweeps $n$, $2n$, $3n$ and so on, `tdvpsweep!` performs a Global Subspace Expansion followed by a
single-site sweep without truncation by `cutoff`, as in the example above. With the default,
`extendat = nothing`, the expansion is done only at the first sweep; `extendat = -1` turns it
off. The options of `krylov_extend!`, such as `extension_krylovdim`, `extension_applyH_maxdim`
and `extension_maxdim`, are given to `tdvpsweep!`:

```julia
engine = TDVPEngine(psi0, H)
for step = 1 : 100
    tdvpsweep!(engine, -im * dt; nsite = "dynamic", maxdim = 128, cutoff = 1e-12,
               extendat = 5, extension_krylovdim = 3, extension_maxdim = 32)
end
```

Dynamic sweeps are cheaper than two-site sweeps when many bonds have reached `maxdim` or have
stopped growing.

## Imaginary time

A negative real time step, `time_step` $= -\beta$, makes each sweep apply $e^{-\beta H}$,
which drives the state toward the ground state of its symmetry sector. The state is
normalized after each local update (`normalize = true`, the default). Here $\beta = 0.5$:

```julia
engine = TDVPEngine(psi0, H)
for step = 1 : 50
    tdvpsweep!(engine, -0.5; nsite = 2, maxdim = 128, cutoff = 1e-12)
end
energy = getenergy(engine)
```

As in DMRG, states can be projected out. The evolution then converges to the lowest state
orthogonal to them. Here `psi_gs` is a ground state on the same `sites`, found as in the
[DMRG tutorial](dmrg.md):

```julia
params = DMRGParams(; maxdim = [32, 64, 128], nsweeps = [4, 4, 4], cutoff = 1e-12)
energy_gs, psi_gs = dmrg2(random_mps(sites, neel; linkdims = 4), H, params)

engine = TDVPEngine(psi0, H, [psi_gs]; weight = 10.0)
```

## Time-dependent Hamiltonians

[`updateH!`](@ref updateH!(engine::TDVPEngine{<:ProjEnv}, H::T) where T <: Union{MPO, Vector{MPO}, CouplingModel})
replaces the Hamiltonian of the engine. For a Hamiltonian
$H(t)$, we can replace it before every step by its value at the middle of the step:

```julia
# hamiltonian(t): a function that returns the MPO of H(t)
engine = TDVPEngine(psi0, hamiltonian(0.0))
for step = 1 : 100
    t = (step - 0.5) * dt
    updateH!(engine, hamiltonian(t))
    tdvpsweep!(engine, -im * dt; nsite = 2, maxdim = 128, cutoff = 1e-12)
end
```

This is accurate as long as $H(t)$ changes little during one step. A Hamiltonian that
changes fast needs a smaller time step.

## Sweeps and local updates

`tdvpsweep!` calls [`fullsweep!`](@ref fullsweep!(::StateEnvs{<:ProjEnv}, ::Any, ::Int, ::SweepData))
or [`dynamic_fullsweep!`](@ref) with the solver [`exp_solver`](@ref) and half of the time step
in each direction. When a `time_step` is given, these sweeps also perform the backward steps of
TDVP (`reverse_step = true` by default): after each forward update, the tensor that is passed
on to the next site is evolved backward in time by the same step, as the projector-splitting
integrator of TDVP requires. Noise cannot be used together with these backward steps.

`tdvpsweep!` does all this by itself; written by hand with a [`StateEnvs`](@ref), the same
evolution reads:

```julia
sysenv = StateEnvs(psi0, H)
swdata = SweepData()
for step = 1 : 100
    # each half sweep evolves by time_step: half of the full step
    fullsweep!(sysenv, exp_solver, 2, swdata; time_step = -0.5im * dt, maxdim = 128,
               cutoff = 1e-12)
end
psi = getpsi(sysenv)
```

An engine can also be made from an existing `StateEnvs`, for example one with a user-defined
environment (see [Environments](../advanced/environments.md)):

```julia
engine = TDVPEngine(sysenv)
```

The options of `exp_solver` start with `solver_` and are passed to `exponentiate` of
[KrylovKit.jl](https://jutho.github.io/KrylovKit.jl/stable/).

**Next:** [Building loop-free networks](lftn_networks.md).
