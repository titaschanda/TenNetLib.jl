# Fermions

Fermionic operators anticommute on different sites. TenNetLib.jl handles this with the
Jordan-Wigner transformation: in `OpStrings` and in `measure`, every fermionic operator
(`"C"`, `"Cdag"`, `"Cup"`, `"Cdagdn"`, ...) is written with the string of `"F"` operators
(the parity) on the sites to its left, in the order of the site numbers. Nothing has to be done
by hand. All the examples on this page can be run one after the other.

```julia
using ITensors, ITensorMPS, TenNetLib
```

## Hamiltonians with fermions

The Hubbard chain,
```math
H = -t \sum_{j, \sigma} \left(c^\dagger_{j\sigma} c_{j+1,\sigma} + \text{h.c.}\right) + U \sum_j n_{j\uparrow} n_{j\downarrow},
```
is written with the operators of the `"Electron"` sites. The order of the operators in a term
matters, as for the operators themselves: `"Cdagup" => i, "Cup" => j` is $c^\dagger_{i\uparrow}
c_{j\uparrow}$, whether `i < j` or `i > j`.

```julia
N = 8
t, U = 1.0, 4.0
sites = siteinds("Electron", N; conserve_qns = true)
os = OpStrings()
for j = 1 : N - 1, (cdag, c) in (("Cdagup", "Cup"), ("Cdagdn", "Cdn"))
    os += -t, cdag => j, c => j + 1
    os += -t, cdag => j + 1, c => j
end
for j = 1 : N
    os += U, "Nupdn" => j
end
H = MPO(os, sites)

# Half filling, Sz = 0
psi0 = random_mps(sites, [isodd(j) ? "Up" : "Dn" for j = 1 : N]; linkdims = 8)
params = DMRGParams(; maxdim = [32, 64, 128], nsweeps = [4, 4, 4], cutoff = 1e-12,
                    noise = [1e-3, 1e-5, 0.0], noisedecay = 2.0,
                    disable_noise_after = [3, 3, 1])
en, psi = dmrg2(psi0, H, params; outputlevel = 0)
```

The same `OpStrings` give a `CouplingModel`, or an `LFTNO`/`BTTNO` for a tree, with the same
Jordan-Wigner strings:

```julia
en_cm, _ = dmrg2(psi0, CouplingModel(os, sites), params; outputlevel = 0)
en ≈ en_cm    # true
```

## Measurements

`measure` adds the Jordan-Wigner strings in the same way. Operators on the same site are
multiplied in the given order:

```julia
measure(psi, ["Cdagup" => 1, "Cup" => 4])     # <c†_{1↑} c_{4↑}>
measure(psi, ["Cup" => 4, "Cdagup" => 1])     # <c_{4↑} c†_{1↑}> = -<c†_{1↑} c_{4↑}>
measure(psi, ["Nup" => 2, "Ndn" => 2])        # <n_{2↑} n_{2↓}>
measure(psi, "Ntot")                          # densities

# Four fermions: a pair correlation <c†_{1↑} c†_{1↓} c_{5↓} c_{5↑}>
measure(psi, ["Cdagup" => 1, "Cdagdn" => 1, "Cdn" => 5, "Cup" => 5])
```

With `isfermions = false`, no string is added: the operators are measured as they are.

## Complex hopping on a tree

Complex coefficients (e.g., a magnetic flux) work in the same way. Here are spinless fermions
with long-range complex hopping on a binary tree:

```julia
N = 16
sites = siteinds("Fermion", N; conserve_qns = true)
os = OpStrings()
for i = 1 : N - 1, j = i + 1 : N
    tij = exp(0.3im * (j - i)) / (j - i)^2
    os += -tij, "Cdag" => i, "C" => j
    os += -conj(tij), "Cdag" => j, "C" => i
end
psi0 = random_bttn(sites; linkdims = 8, qn = QN(("Nf", N ÷ 2, -1)))
params = DMRGParams(; maxdim = [16, 32, 64], nsweeps = [4, 4, 6], cutoff = 1e-14,
                    noise = [1e-3, 1e-4, 1e-5], noisedecay = 2.0,
                    disable_noise_after = [3, 3, 4])
en, psi = dmrg1(psi0, BTTNO(os, psi0), params; outputlevel = 0)
measure(psi, ["Cdag" => 2, "C" => 11])
```

## Gates with fermions

`apply` does not add strings to gates: a gate is an `ITensor`, applied as it is. A fermionic
gate must contain the Jordan-Wigner strings itself, as for an MPS in ITensors. For example, the
hopping $c^\dagger_2 c_5 + c^\dagger_5 c_2$ is $c^\dagger_2 F_3 F_4 c_5 + \ldots$ with `"F"` on
the sites between:

```julia
hop = op("Cdag", sites, 2) * op("F", sites, 3) * op("F", sites, 4) * op("C", sites, 5)
hop += op("C", sites, 2) * op("F", sites, 3) * op("F", sites, 4) * op("Cdag", sites, 5)
phi = apply(hop, psi)
inner(psi, phi) ≈ measure(psi, ["Cdag" => 2, "C" => 5]) + measure(psi, ["Cdag" => 5, "C" => 2])
```

## `bosonize`

`bosonize` makes the Jordan-Wigner transformation of a term or of a whole `OpStrings`
explicit. It returns the sign of the reordering and the operators with the strings:

```julia
bosonize(["C" => 5, "Cdag" => 2], sites)   # (-1, ["Cdag * F" => 2, "F" => 3, "F" => 4, "C" => 5])
```
