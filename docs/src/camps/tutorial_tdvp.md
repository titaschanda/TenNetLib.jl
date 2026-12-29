# Tutorial: time evolution

In a time evolution, the entanglement usually grows with time, and with it the bond
dimension an MPS needs. A Clifford-augmented MPS $|\Psi\rangle = C^\dagger |\phi\rangle$ can
move part of this entanglement into the circuit as it builds up. As long as the circuit is
kept fixed, evolving the state is the same as evolving the MPS part with the rotated
Hamiltonian:
```math
e^{t H} \, C^\dagger |\phi\rangle = C^\dagger \, e^{t H_C} |\phi\rangle ,
\qquad H_C = C H C^\dagger .
```
A `CliffordTDVPEngine` therefore evolves the MPS part with TDVP, exactly as a `TDVPEngine`
does (see [time evolution with TDVP](../mps/tutorial_tdvp.md)). Every now and then, between two
time steps, we call `clifford_disentangle!`. It looks for new gates $U$ that lower the
entanglement of the MPS part, and if it finds them, it moves them into the circuit:
$|\phi\rangle \to U |\phi\rangle$, $C \to U C$, and $H_C \to U H_C U^\dagger$.

We start from the Néel state $|\uparrow\downarrow\uparrow\downarrow\cdots\rangle$, evolve it
with the Heisenberg chain
```math
H = \sum_{j=1}^{N-1} \vec{S}_j \cdot \vec{S}_{j+1}
  = \sum_{j=1}^{N-1} \left[ S^z_j S^z_{j+1} + \tfrac{1}{2} \left( S^+_j S^-_{j+1} + S^-_j S^+_{j+1} \right) \right] ,
```
and follow the staggered magnetization
$m_s = \frac{1}{N} \sum_j (-1)^{j+1} \langle S^z_j \rangle$ as it decays. In a second part,
we compute a dynamical correlation function of the ground state.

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
        println(abstime(engine), "  ", ms, "  ", length(getcircuit(engine)))
    end
end
```

The same script is in [`examples/camps_tdvp.jl`](https://github.com/titaschanda/TenNetLib.jl/blob/main/examples/camps_tdvp.jl) of the repository.

## Step by step

The snippets below use the variables of the code above: `N`, `sites`, `os`, `psi0`, `dt`
and `engine`.

### The engine

```julia
engine = CliffordTDVPEngine(psi0, os)
```

The engine starts with an empty circuit, so at first the MPS part is the Néel state itself.
As in CA-DMRG, the sites have no QNs, so that all Clifford gates can be used, and the
Hamiltonian is given as `OpStrings`: the engine rotates it whenever the circuit grows. Until
the first gates are added, the engine behaves exactly like a `TDVPEngine` with the `MPO` of
`os`.

### The time steps

```julia
tdvpsweep!(engine, -im * dt; nsite = 2, maxdim = 128, cutoff = 1e-12, outputlevel = 0)
```

`tdvpsweep!` advances the MPS part by one time step and takes the same named arguments as for
a `TDVPEngine`. As there, it applies $e^{\mathrm{time\_step}\, H}$, so real time needs the
step `-im * dt`.

### Moving entanglement into the circuit

```julia
step % 10 == 0 && clifford_disentangle!(engine; outputlevel = 0)
```

Every tenth step, `clifford_disentangle!` sweeps over the MPS part and tries Clifford gates at
every bond, as `clifford_disentangle` does for any MPS. It keeps the new gates only if,
together, they lower the entanglement of the MPS part, summed over all bonds; otherwise the
engine is left exactly as it was. When the gates are kept, they are added to the circuit,
the Hamiltonian is rotated by them, and the environments are recomputed.

Why not after every step? Each call costs about one sweep, and every gate makes the Pauli
strings of $H_C$, and so its `MPO`, a little longer. Disentangling every few steps keeps both
costs small. `clifford_disentangle!` returns a named tuple that tells you what happened:
whether the gates were kept (`accepted`), how many (`ngates`), the summed entropies before and
after, the largest truncation error, and the bond dimension of the `MPO` of $H_C$
(`mpo_maxlinkdim`), which shows how much the Hamiltonian has grown.

!!! note "One-site TDVP after disentangling"
    After the gates are applied, the tensors are split by an SVD with truncation, which can
    lower the bond dimension of the MPS part. One-site TDVP cannot raise it again. Use
    `nsite = 2` or `nsite = "dynamic"`, or call `krylov_extend!(engine)` after
    `clifford_disentangle!`.

### Measuring

```julia
sz = measure(Float64, engine, "Sz")
```

`measure(engine, ...)` measures the state $|\Psi\rangle$ of the engine; it takes the same
arguments as `measure(circuit, phi, ...)`. The other functions of the engine describe the MPS
part: `getpsi(engine)` returns it, and `getentropy(engine)` and `maxchi(engine)` give its
entanglement and bond dimension, not those of $|\Psi\rangle$. `getcircuit(engine)` returns a
copy of the circuit.

## A dynamical correlation function

Now we compute the correlation function
```math
G(t) = \langle \Psi_0 | S^x_j(t) \, S^x_j | \Psi_0 \rangle
     = e^{i E_0 t} \, \langle \Psi_0 | S^x_j \, e^{-i H t} \, S^x_j | \Psi_0 \rangle
```
in the ground state $|\Psi_0\rangle$, of energy $E_0$. The plan is: find the ground state with
CA-DMRG (see the [tutorial on CA-DMRG](tutorial_dmrg.md)), apply $S^x_j$ to it, evolve the
result, and take its overlap with $S^x_j |\Psi_0\rangle$ at each time.

```julia
params = DMRGParams(; maxdim = [16, 32, 64, 128], nsweeps = [4, 4, 6, 6],
                    cutoff = 1e-12, noise = 1e-4, noisedecay = 2,
                    disable_noise_after = 3)
E0, phi0, C0 = clifford_dmrg(random_mps(sites; linkdims = 4), os, params;
                             clifford_startdim = 32)

j = N ÷ 2
osx = OpStrings()
osx += 1.0, "Sx" => j
phix = apply(osx, C0, phi0)              # the MPS part of S^x_j |Ψ_0>, in the frame C0
nx = norm(phix)

engine = CliffordTDVPEngine(phix, C0, os)
for step = 1 : 100
    tdvpsweep!(engine, -im * dt; nsite = 2, maxdim = 128, cutoff = 1e-12, outputlevel = 0)
    step % 10 == 0 && clifford_disentangle!(engine; outputlevel = 0)

    t = abstime(engine)
    G = exp(im * E0 * t) * nx * inner(phix, C0, getpsi(engine), getcircuit(engine))
    println(t, "  ", real(G), "  ", imag(G))
end
```

Three steps deserve a word.

**Applying the operator.** `apply(osx, C0, phi0)` applies $S^x_j$ to the state
$C_0^\dagger |\phi_0\rangle$. The circuit stays the same; the operator is rotated into its
frame and applied to the MPS part. The result `phix` is the MPS part of
$S^x_j |\Psi_0\rangle$. It is not normalized, and we keep its norm `nx`.

**Starting the engine.** `CliffordTDVPEngine(phix, C0, os)` starts from this state together
with its circuit, and rotates the Hamiltonian through `C0`. TDVP normalizes the state in the
first sweep, so the engine holds $e^{-iHt} S^x_j |\Psi_0\rangle / n_x$, which is why `nx`
appears in `G`.

**The overlap.** The two states of the overlap are written with different circuits: `phix`
with `C0`, and the evolved state with `C0` followed by the gates that `clifford_disentangle!`
has added since. `inner(phi_a, C_a, phi_b, C_b)` handles this by applying only the extra
gates. It requires one circuit to be the start of the other, which holds here, because the
engine only ever appends gates to `C0`.

**Next:** [Infinite MPS](../ucmps/overview.md).
