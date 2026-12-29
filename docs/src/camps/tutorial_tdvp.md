# Tutorial: time evolution

In a time evolution, the entanglement usually grows with time, and with it the bond
dimension that an MPS needs. A Clifford-augmented MPS $|\Psi\rangle = C^\dagger |\phi\rangle$
can move part of this entanglement into the circuit as it builds up.

As long as the circuit is fixed, evolving the state is the same as evolving the MPS part with
the rotated Hamiltonian $H_C = C H C^\dagger$. A `CliffordTDVPEngine` does this with TDVP, as
a `TDVPEngine` does for an MPS. Every few time steps, `clifford_disentangle!` looks for new
Clifford gates that lower the entanglement of the MPS part, and moves them into the circuit.
[How it works](advanced.md#Time-evolution) gives the details.

In this tutorial, we start from the Néel state
$|\uparrow\downarrow\uparrow\downarrow\cdots\rangle$, evolve it with the Heisenberg chain
```math
H = \sum_{j=1}^{N-1} \vec{S}_j \cdot \vec{S}_{j+1}
  = \sum_{j=1}^{N-1} \left[ S^z_j S^z_{j+1} + \tfrac{1}{2} \left( S^+_j S^-_{j+1} + S^-_j S^+_{j+1} \right) \right] ,
```
and follow the staggered magnetization
$m_s = \frac{1}{N} \sum_j (-1)^{j+1} \langle S^z_j \rangle$ as it decays. The tutorial
[time evolution with TDVP](../mps/tutorial_tdvp.md) does the same with a plain MPS, and
explains the time steps in more detail.

## The code

```julia
using ITensors, ITensorMPS, TenNetLib

let
    N = 32
    sites = siteinds("S=1/2", N)

    os = OpStrings()
    for j = 1 : N - 1
        os += 1.0, "Sz" => j, "Sz" => j + 1
        os += 0.5, "S+" => j, "S-" => j + 1
        os += 0.5, "S-" => j, "S+" => j + 1
    end

    neel = [isodd(n) ? "Up" : "Dn" for n = 1 : N]
    psi0 = MPS(sites, neel)

    dt = 0.05
    engine = CliffordTDVPEngine(psi0, os)
    for step = 1 : 100
        tdvpsweep!(engine, -im * dt; nsite = 2, maxdim = 128, cutoff = 1e-12,
                   outputlevel = 0)
        step % 10 == 0 && clifford_disentangle!(engine; outputlevel = 0)

        sz = measure(Float64, engine, "Sz")
        ms = 0.0
        for j = 1 : N
            ms += (-1)^(j + 1) * sz[j] / N
        end

        t = abstime(engine)
        circuit = getcircuit(engine)
        println(t, "  ", ms, "  ", length(circuit))
    end
end
```

The same script is in
[`examples/camps_tdvp.jl`](https://github.com/titaschanda/TenNetLib.jl/blob/main/examples/camps_tdvp.jl)
of the repository.

## Step by step

The snippets below use the variables of the code above (`N`, `sites`, `os`, `psi0`, `dt`,
`engine`) as if they were defined at the top level.

### The initial state

The sites and the Hamiltonian are set up as in the [tutorial on CA-DMRG](tutorial_dmrg.md).
The sites have no QNs, so that all Clifford gates can be used, and the Hamiltonian is given
as `OpStrings`. The initial state is the Néel product state, made with `MPS` of ITensorMPS:

```julia
neel = [isodd(n) ? "Up" : "Dn" for n = 1 : N]
psi0 = MPS(sites, neel)
```

### The engine

The time step is `dt`, and a [`CliffordTDVPEngine`](@ref CliffordTDVPEngine) is made from the
initial state and the `OpStrings`:

```julia
dt = 0.05
engine = CliffordTDVPEngine(psi0, os)
```

The engine starts with an empty circuit, so at first the MPS part is the Néel state itself.
The engine rotates the Hamiltonian whenever the circuit grows. Until the first gates are
added, it behaves exactly like a `TDVPEngine` with the `MPO` of `os`.

### One time step

`tdvpsweep!` advances the MPS part by one time step. It takes the same arguments as for a
`TDVPEngine` (see [one time step](../mps/tutorial_tdvp.md#One-time-step)), so real time needs
the step `-im * dt`:

```julia
tdvpsweep!(engine, -im * dt; nsite = 2, maxdim = 128, cutoff = 1e-12,
           outputlevel = 0)
```

### Moving entanglement into the circuit

Every tenth step, `clifford_disentangle!` moves entanglement from the MPS part into the
circuit:

```julia
step % 10 == 0 && clifford_disentangle!(engine; outputlevel = 0)
```

It sweeps over the MPS part and tries Clifford gates at every bond, as `clifford_disentangle`
does for any MPS. It stops after a full sweep that adds no gate. The new gates are kept only
if, together, they lower the entanglement of the MPS part, summed over all bonds. When they
are kept, they are added to the circuit, and the Hamiltonian is rotated by them. Otherwise,
the engine is left exactly as it was.

Why not after every step? Each call costs at least one sweep. The gates it keeps also make
the Pauli strings of $H_C$ longer, and so its `MPO` larger. Disentangling every few steps
keeps both costs small.

### Measuring the staggered magnetization

`measure(engine, ...)` measures the state $|\Psi\rangle$ of the engine. It takes the same
arguments as `measure(circuit, phi, ...)`. After each step, the code measures
$\langle S^z_j \rangle$ on every site, sums the values with alternating signs, and prints the
result together with the time evolved so far and the number of gates of the circuit:

```julia
sz = measure(Float64, engine, "Sz")
ms = 0.0
for j = 1 : N
    ms += (-1)^(j + 1) * sz[j] / N
end

t = abstime(engine)
circuit = getcircuit(engine)
println(t, "  ", ms, "  ", length(circuit))
```

`getcircuit(engine)` returns a copy of the circuit. The other functions of the engine
describe the MPS part: `getpsi(engine)` returns it, and `getentropy(engine)` and
`maxchi(engine)` give its entanglement and bond dimension, not those of $|\Psi\rangle$.

## Where to go next

The [how-to guides for CAMPS](howto.md) continue from here, one task per section:

 - [evolving a state from CA-DMRG](howto.md#Evolving-a-state-from-CA-DMRG), for example
   after a global quench,
 - [computing a dynamical correlation function](howto.md#Computing-a-dynamical-correlation-function)
   of the ground state,
 - [evolving with a time-dependent Hamiltonian](howto.md#Evolving-with-a-time-dependent-Hamiltonian),
 - [keeping the bond dimension in single-site TDVP](howto.md#Keeping-the-bond-dimension-in-single-site-TDVP),
   which the disentangling can lower.

**Next:** [Infinite MPS](../ucmps/overview.md).
