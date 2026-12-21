# Fermions: the Hubbard chain

Fermionic operators on different sites anticommute, while operators built from local tensors
on different sites commute. The Jordan-Wigner transformation connects the two: it orders the
sites by their numbers, and writes each fermionic operator as a local operator times a string
of parity operators $F = (-1)^{n}$ on all the sites before it. TenNetLib.jl does this
automatically when an `OpStrings` is converted (to an `MPO`, a `CouplingModel`, a `BTTNO` or an
`LFTNO`) and in `measure`. Terms are written as products of operators, in the same order as in
the formula.

In this tutorial, we take the Hubbard chain,
```math
H = -t \sum_{j=1}^{N-1} \sum_{\sigma = \uparrow, \downarrow}
    \left(c^\dagger_{j\sigma} c_{j+1,\sigma} + c^\dagger_{j+1,\sigma} c_{j\sigma}\right)
    + U \sum_{j=1}^{N} n_{j\uparrow} n_{j\downarrow} ,
```
at half filling and total $S^z = 0$. The DMRG calls are those of [DMRG with MPS](dmrg.md).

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
[`CouplingModel`](@ref), a `BTTNO` or an `LFTNO`, every fermionic operator gets its string of
`"F"` operators, and terms whose sites are not in increasing order get the sign of the
reordering. The interaction `"Nupdn"` is bosonic and needs no string.

### Correlation functions

[`measure`](../mps/measure.md) adds the strings in the same way. Operators on the same site are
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

## Loop-free tensor networks

Fermions on a loop-free tensor network are handled in the same way. The Hubbard chain on a
binary tree tensor network:

```julia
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

# half filling: N electrons, S^z = 0
psi0 = random_bttn(sites; linkdims = 8, qn = QN(("Nf", N, -1), ("Sz", 0)))
H = BTTNO(os, psi0)

params = DMRGParams(; maxdim = [32, 64, 128],
                    nsweeps = [5, 5, 5],
                    cutoff = 1e-12,
                    noise = [1e-3, 1e-5, 1e-7],
                    noisedecay = 2.0,
                    disable_noise_after = [4, 4, 3])
energy, psi = dmrg1(psi0, H, params)
```

In `QN(("Nf", N, -1), ("Sz", 0))`, the `-1` marks `"Nf"` as a fermionic quantum number, as in
the QNs of the `"Electron"` sites of ITensors; `("Sz", 0)` is the sector $S^z = 0$.

The strings follow the numbering of the sites, not the structure of the network. Sites 16
and 17, for example, are neighbors in the numbering and need no string between them, even
though in the tree they are connected only through the two top nodes.

## Gates

A gate is an `ITensor`, and `apply` cannot tell which of its operators are fermionic. A
fermionic gate must therefore contain its strings, as in ITensors. `bosonize` gives them. For
the hopping of a spin-up electron between sites 2 and 5,
$c^\dagger_{2\uparrow} c_{5\uparrow} + c^\dagger_{5\uparrow} c_{2\uparrow}$:

```julia
# the product of the operators in opstring, with its
# Jordan-Wigner strings, as an ITensor
function fermionic_op(opstring, sites)
    phase, ops = bosonize(opstring, sites)
    return phase * prod(op(name, sites, j) for (name, j) in ops)
end

hop = fermionic_op(["Cdagup" => 2, "Cup" => 5], sites) +
      fermionic_op(["Cdagup" => 5, "Cup" => 2], sites)
phi = apply(hop, psi)    # psi: the Hubbard ground state, as an MPS or as a BTTN
```

`apply` works in the same way for an MPS (the `apply` of ITensorMPS) and for a loop-free
network. The hopping operator is not unitary, so the result is not normalized.

**Next:** the how-to guides, starting with
[Choosing the parameters](../howto/parameters.md).
