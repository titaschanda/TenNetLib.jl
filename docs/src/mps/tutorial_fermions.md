# Tutorial: fermions in the Hubbard chain

Fermionic operators on different sites anticommute, while operators built from local tensors
on different sites commute. The Jordan-Wigner transformation connects the two. It orders the
sites by their numbers, and writes each fermionic operator as a local operator times a string
of parity operators $F = (-1)^{n}$ on all the sites before it.

TenNetLib.jl adds these strings by itself, both when it converts an `OpStrings` to an
operator and in `measure`. Terms are therefore written as products of fermionic operators, in
the same order as in the formula.

In this tutorial, we find the ground state of the Hubbard chain,
```math
H = -t \sum_{j=1}^{N-1} \sum_{\sigma = \uparrow, \downarrow}
    \left(c^\dagger_{j\sigma} c_{j+1,\sigma} + c^\dagger_{j+1,\sigma} c_{j\sigma}\right)
    + U \sum_{j=1}^{N} n_{j\uparrow} n_{j\downarrow} ,
```
at half filling and total $S^z = 0$, and measure its single-particle Green's function.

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

The same script is in
[`examples/fermions.jl`](https://github.com/titaschanda/TenNetLib.jl/blob/main/examples/fermions.jl)
of the repository.

## Step by step

The snippets below use the variables of the code above (`N`, `t`, `U`, `sites`, `os`, `H`,
`psi0`, `params`, `psi`) as if they were defined at the top level.

### The site indices

The `"Electron"` sites of ITensors have four states: `"Emp"`, `"Up"`, `"Dn"` and `"UpDn"`.
With `conserve_qns = true`, the tensors conserve the number of electrons and the total $S^z$:

```julia
sites = siteinds("Electron", N; conserve_qns = true)
```

### The Hamiltonian

Each term is written as in the formula, with its operators from left to right:

```julia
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
```

For example, `"Cdagup" => j, "Cup" => j + 1` is $c^\dagger_{j\uparrow} c_{j+1,\uparrow}$.
When the `OpStrings` is converted to the `MPO`, every fermionic operator gets its string of
`"F"` operators. Terms whose sites are not in increasing order also get the sign of the
reordering. The interaction `"Nupdn"` is bosonic and needs no string.
[How it works](advanced.md#Fermionic-operators) shows the strings of one term.

### The initial state

The symmetry sector is set by the initial state. The state `neel` has one electron on every
site, with alternating spins, so DMRG works at half filling with $S^z = 0$:

```julia
neel = [isodd(j) ? "Up" : "Dn" for j = 1 : N]
psi0 = random_mps(sites, neel; linkdims = 8)
```

### The parameters

The stages of the sweeps are those of the
[DMRG tutorial](tutorial_dmrg.md#The-parameters), with larger bond dimensions:

```julia
params = DMRGParams(; maxdim = [64, 128, 256],
                    nsweeps = [4, 4, 4],
                    cutoff = 1e-12,
                    noise = [1e-4, 1e-6, 0.0],
                    noisedecay = 2.0,
                    disable_noise_after = [3, 3, -1])
```

### Running DMRG

As in the DMRG tutorial, `dmrg2` runs two-site DMRG and returns the energy and the final
state:

```julia
energy, psi = dmrg2(psi0, H, params)
```

### Measuring the Green's function

The code computes the single-particle Green's function
$\langle c^\dagger_{1\uparrow} c_{j\uparrow}\rangle$ for every $j$. [`measure`](measure.md)
adds the strings in the same way as the conversion of an `OpStrings`:

```julia
G = zeros(ComplexF64, N)
for j = 1 : N
    G[j] = measure(psi, ["Cdagup" => 1, "Cup" => j])
end
```

## Other correlation functions

A product given to `measure` can have several operators on the same site. They are multiplied
in the given order. For example, the pair correlation
$\langle c^\dagger_{1\uparrow} c^\dagger_{1\downarrow} c_{j\downarrow} c_{j\uparrow}\rangle$
is

```julia
j = 10
P = measure(psi, ["Cdagup" => 1, "Cdagdn" => 1, "Cdn" => j, "Cup" => j])
```

With the named argument `isfermions = false`, `measure` adds no strings.

## Where to go next

The same conventions hold for every kind of state that takes fermions. Three tasks with
fermions have their own sections:

 - [the Hubbard chain on a binary tree](../lftn/howto.md#Example:-the-Hubbard-chain-on-a-binary-tree),
 - [the Hubbard chain as an infinite MPS](../ucmps/howto.md#Example:-the-Hubbard-chain-at-half-filling),
 - [a fermionic operator applied as a gate](../start/hamiltonians.md#Applying-a-fermionic-operator-as-a-gate).

**Next:** [Loop-free networks](../lftn/overview.md).
