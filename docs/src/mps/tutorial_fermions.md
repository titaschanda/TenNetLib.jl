# Tutorial: fermions in the Hubbard chain

Fermionic operators on different sites anticommute, while operators built from local tensors
on different sites commute. The Jordan-Wigner transformation connects the two: it orders the
sites by their numbers, and writes each fermionic operator as a local operator times a string
of parity operators $F = (-1)^{n}$ on all the sites before it. TenNetLib.jl does this
automatically when an `OpStrings` is converted (to an `MPO`, a `CouplingModel`, a `BTTNO`, an
`LFTNO` or a `UnitCellMPO`) and in `measure`. Terms are written as products of operators, in
the same order as in the formula.

In this tutorial, we take the Hubbard chain,
```math
H = -t \sum_{j=1}^{N-1} \sum_{\sigma = \uparrow, \downarrow}
    \left(c^\dagger_{j\sigma} c_{j+1,\sigma} + c^\dagger_{j+1,\sigma} c_{j\sigma}\right)
    + U \sum_{j=1}^{N} n_{j\uparrow} n_{j\downarrow} ,
```
at half filling and total $S^z = 0$. The DMRG calls are those of the
tutorial [ground states with DMRG](tutorial_dmrg.md).

## The code

```julia
using ITensors, ITensorMPS, TenNetLib

let
    N = 32
    t = 1.0
    U = 4.0
    sites = siteinds("Electron", N; conserve_qns = true)

    os = OpStrings()
    for j = 1 : N - 1
        os += -t, "Cdagup" => j, "Cup" => j + 1
        os += -t, "Cdagup" => j + 1, "Cup" => j
        os += -t, "Cdagdn" => j, "Cdn" => j + 1
        os += -t, "Cdagdn" => j + 1, "Cdn" => j
    end
    for j = 1 : N
        os += U, "Nupdn" => j
    end
    H = MPO(os, sites)

    neel = [isodd(j) ? "Up" : "Dn" for j = 1 : N]
    psi0 = random_mps(sites, neel; linkdims = 8)

    params = DMRGParams(; maxdim = [64, 128, 256],
                        nsweeps = [4, 4, 4],
                        cutoff = 1e-12,
                        noise = [1e-4, 1e-6, 0.0],
                        noisedecay = 2.0,
                        disable_noise_after = [3, 3, -1])
    energy, psi = dmrg2(psi0, H, params)

    # single-particle Green's function <Cdagup_1 Cup_j>
    G = zeros(ComplexF64, N)
    for j = 1 : N
        G[j] = measure(psi, ["Cdagup" => 1, "Cup" => j])
    end
end
```

The same script is in [`examples/fermions.jl`](https://github.com/titaschanda/TenNetLib.jl/blob/main/examples/fermions.jl) of the repository.

## Step by step

The snippets below use the variables of the code above (`N`, `sites`, `psi`) as if they were
defined at the top level.

### Sites and symmetry sector

The `"Electron"` sites of ITensors have four states: `"Emp"`, `"Up"`, `"Dn"` and `"UpDn"`.
With `conserve_qns = true`, the tensors conserve the number of electrons and the total $S^z$,
and the sector is set by the initial state. The state `neel` has one electron on every site,
with alternating spins, so DMRG works at half filling with $S^z = 0$.

### The hopping terms

Each term is written as in the formula, from left to right: `"Cdagup" => j, "Cup" => j + 1` is
$c^\dagger_{j\uparrow} c_{j+1,\uparrow}$. When the `OpStrings` is converted to an `MPO`, a
[`CouplingModel`](@ref), a `BTTNO`, an `LFTNO` or a `UnitCellMPO`, every fermionic operator
gets its string of `"F"` operators, and terms whose sites are not in increasing order get the
sign of the reordering. The interaction `"Nupdn"` is bosonic and needs no string.

### Correlation functions

[`measure`](measure.md) adds the strings in the same way. Operators on the same site are
multiplied in the given order. A pair correlation
$\langle c^\dagger_{1\uparrow} c^\dagger_{1\downarrow} c_{j\downarrow} c_{j\uparrow}\rangle$, for
example, is

```julia
j = 10
P = measure(psi, ["Cdagup" => 1, "Cdagdn" => 1, "Cdn" => j, "Cup" => j])
```

With the named argument `isfermions = false`, `measure` adds no strings.

## The Jordan-Wigner transformation

[`bosonize`](../base/opstrings.md#Fermions) makes the transformation explicit. It returns the sign of the
reordering, and the operators with their strings, sorted by site:

```julia
sites8 = siteinds("Electron", 8)
phase, ops = bosonize(["Cup" => 5, "Cdagup" => 2], sites8)
```

Here $c_{5\uparrow} c^\dagger_{2\uparrow} = -c^\dagger_{2\uparrow} c_{5\uparrow}$: `phase` is
the sign of this reordering, and `ops` lists `"Cdagup * F"` on site 2, `"F"` on sites 3 and 4,
and `"Cup"` on site 5, i.e., the operator $c^\dagger_{2\uparrow} c_{5\uparrow}$ written with
local operators only. A product with an odd number of fermionic operators has no such form, and
`bosonize`, `measure` and the conversion of an `OpStrings` raise an error for it.

## Where to go next

The same conventions hold everywhere in the library. Three tasks with fermions have their own
how-to sections:

 - [the Hubbard chain on a loop-free network](../lftn/howto.md#Fermions-on-a-loop-free-network),
 - [the Hubbard chain as an infinite MPS](../ucmps/howto.md#Example:-the-Hubbard-chain-at-half-filling),
 - [a fermionic operator applied as a gate](../start/hamiltonians.md#Applying-a-fermionic-operator-as-a-gate).

**Next:** [Loop-free networks](../lftn/overview.md).
