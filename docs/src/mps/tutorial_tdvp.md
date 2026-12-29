# Tutorial: time evolution with TDVP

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
$m_s = \frac{1}{N} \sum_j (-1)^{j+1} \langle S^z_j \rangle$.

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

        t = abstime(engine)
        println(t, "  ", ms)
    end
end
```

The same script is in
[`examples/tdvp.jl`](https://github.com/titaschanda/TenNetLib.jl/blob/main/examples/tdvp.jl)
of the repository.

## Step by step

The snippets below use the variables of the code above (`N`, `sites`, `H`, `psi0`, `dt`,
`engine`) as if they were defined at the top level.

### The initial state

The sites and the Hamiltonian are set up as in the [DMRG tutorial](tutorial_dmrg.md). The
initial state is the Néel product state, made with `MPS` of ITensorMPS:

```julia
neel = [isodd(n) ? "Up" : "Dn" for n = 1 : N]
psi0 = MPS(sites, neel)
```

### The engine

The time step is `dt`. A [`TDVPEngine`](@ref) holds the state, its environments, the time
evolved so far, and the history of the sweeps:

```julia
dt = 0.05
engine = TDVPEngine(psi0, H)
```

### One time step

Each call of
[`tdvpsweep!`](@ref tdvpsweep!(::TDVPEngine{<:ProjEnv}, ::Union{Float64, ComplexF64})) runs
one sweep, which evolves the state by one time step:

```julia
tdvpsweep!(engine, -im * dt; nsite = 2, maxdim = 128, cutoff = 1e-12,
           outputlevel = 0)
```

!!! info "Convention"
    `tdvpsweep!(engine, time_step)` applies $e^{\tau H}$ to the state, where $\tau$ is
    `time_step`. A real-time step `dt` is therefore `time_step = -im * dt` (see the
    [conventions](../start/first_steps.md#Conventions)).

With `nsite = 2`, each local update evolves the tensor of two neighboring sites, and splits it
again by an SVD truncated with `cutoff` and `maxdim`. The bond dimension grows with the
entanglement, up to `maxdim`. Once `maxdim` is reached, the truncation is the main source of
error. `outputlevel = 0` turns off the summary that is otherwise printed after each sweep.

### Measuring the staggered magnetization

[`getpsi`](@ref getpsi(::TDVPEngine)) returns a copy of the state, which can be measured
freely. After each step, the code measures $\langle S^z_j \rangle$ on every site and sums the
values with alternating signs. It prints the result together with the time evolved so far,
given by [`abstime`](@ref):

```julia
psi = getpsi(engine)
sz = measure(Float64, psi, "Sz")
ms = 0.0
for j = 1 : N
    ms += (-1)^(j + 1) * sz[j] / N
end

t = abstime(engine)
println(t, "  ", ms)
```

## Data of the sweeps

The engine also keeps data of the sweeps (see [TDVP for MPS](tdvp.md) in the API reference):

```julia
E = getenergy(engine)     # constant in real time, up to truncation errors
S = getentropy(engine)    # entanglement entropy of the middle bond
chi = maxchi(engine)      # largest bond dimension
err = totalerror(engine)  # sum of the largest truncation error of each sweep
```

## Where to go next

This tutorial used two-site TDVP in real time. The [how-to guides for finite MPS](howto.md)
show the other ways to evolve a state, one task per section:

 - [single-site TDVP with the Global Subspace Expansion](howto.md#Evolving-with-single-site-TDVP),
   which is cheaper and conserves the energy and the norm,
 - [dynamic TDVP](howto.md#Evolving-with-dynamic-TDVP), which chooses between single-site
   and two-site updates at each bond,
 - [evolution in imaginary time](howto.md#Evolving-in-imaginary-time),
 - [time-dependent Hamiltonians](howto.md#Evolving-with-a-time-dependent-Hamiltonian).

[Choosing the parameters](../start/parameters.md#Time-step) discusses the time step, and
[How it works](advanced.md#Time-evolution-by-hand) shows how `tdvpsweep!` is built from
sweeps and local updates. TDVP of loop-free networks is the subject of the tutorial
[time evolution on a binary tree](../lftn/tutorial_tdvp.md).

**Next:** [Tutorial: fermions in the Hubbard chain](tutorial_fermions.md).
