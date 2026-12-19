# Hamiltonians and operators

In TenNetLib.jl, a Hamiltonian (or any other operator) is written once, as an `OpStrings`
object: a sum of products of local operators, each with a coefficient. It is then turned into
the form that the algorithm needs:

| Form | Used by | Built by |
|:-----|:--------|:---------|
| `MPO` | MPS algorithms | `MPO(os, sites)` |
| `CouplingModel` | MPS and tree algorithms | `CouplingModel(os, sites)` |
| `LFTNO`, `BTTNO` | tree algorithms | `LFTNO(os, psi)`, `BTTNO(os, psi)` |

This page shows how to write `OpStrings`, how to build each form, and when to use which. All
the examples on this page can be run one after the other.

```julia
using ITensors, ITensorMPS, TenNetLib
```

## Writing a Hamiltonian: `OpStrings`

An `OpStrings` is a list of terms. Each term is a coefficient and a list of
`"operator name" => site` pairs. The operator names are those of ITensors.jl for the site type
(e.g., `"Sz"`, `"S+"`, `"S-"` for `"S=1/2"`; `"Cdag"`, `"C"`, `"N"` for `"Fermion"`).

The Heisenberg chain
```math
H = \sum_{j=1}^{N-1} \left[ S^z_j S^z_{j+1} + \frac{1}{2}\left(S^+_j S^-_{j+1} + S^-_j S^+_{j+1}\right) \right]
```
is written as

```julia
N = 16
os = OpStrings()
for j = 1 : N - 1
    os += 1.0, "Sz" => j, "Sz" => j + 1
    os += 0.5, "S+" => j, "S-" => j + 1
    os += 0.5, "S-" => j, "S+" => j + 1
end
length(os)   # 45 terms
```

A term without a coefficient has the coefficient `1`. Terms can act on any number of sites, in
any order, and can have complex coefficients:

```julia
os2 = OpStrings()
os2 += "Sz" => 1                                    # coefficient 1
os2 += 0.3im, "S+" => 2, "S-" => 9                  # complex coefficient, long range
os2 += -0.1, "Sz" => 3, "Sz" => 4, "Sz" => 5        # three sites
os2 += 2.0, "S+ * S-" => 7                          # product of operators on one site
os2 += 1.5, "Id" => 1                               # a constant
```

`os += term` copies `os` every time. For many terms, the in-place `add!` is much faster:

```julia
os3 = OpStrings()
for i = 1 : N - 1, j = i + 1 : N
    add!(os3, 1.0 / (j - i)^2, "Sz" => i, "Sz" => j)
    add!(os3, 0.5 / (j - i)^2, "S+" => i, "S-" => j)
    add!(os3, 0.5 / (j - i)^2, "S-" => i, "S+" => j)
end
```

!!! info "Fermions"
    For fermionic operators (`"C"`, `"Cdag"`, `"Cup"`, ...), the Jordan-Wigner strings are
    added automatically, in the order of the sites. See [Fermions](fermions.md).

The terms can be inspected and cleaned with `coefficient`, `operators`, `removeIdsZeros`
(removes the identities and the zero terms) and `mergeterms` (adds up identical terms):

```julia
coefficient(os2[2]), operators(os2[2])   # (0.0 + 0.3im, ["S+" => 2, "S-" => 9])
length(mergeterms(vcat(os, os)))         # 45: identical terms are merged
```

## Matrix product operators: `MPO`

`MPO(os, sites)` builds a matrix product operator from `OpStrings`, with the same algorithm as
`MPO(::OpSum, sites)` of ITensorMPS (one SVD of the coefficient matrix on each bond), usually
faster and with the same or a smaller bond dimension. See
[How operators are built](../concepts/operators.md) for the details.

```julia
sites = siteinds("S=1/2", N; conserve_qns = true)
H = MPO(os, sites)
maxlinkdim(H)          # 5

Hlr = MPO(os3, sites)  # long-range 1/r^2 interactions
maxlinkdim(Hlr)
```

The keyword arguments `cutoff` and `maxdim` compress the MPO further. With the default cutoff,
only numerically zero singular values are dropped:

```julia
Hsmall = MPO(os3, sites; cutoff = 1e-10)
maxlinkdim(Hsmall)     # smaller than maxlinkdim(Hlr)
```

The MPO can be used with every function of ITensorMPS, e.g., for the energy of a state:

```julia
psi = MPS(sites, [isodd(n) ? "Up" : "Dn" for n = 1 : N])
inner(psi', H, psi)    # -3.75 = -(N - 1) / 4 for the Néel state
```

## Terms one by one: `CouplingModel`

A `CouplingModel` keeps the terms separately: the algorithms apply them one by one. The terms
that act on the same sites are first merged and compressed together (`merge = true`, the
default).

```julia
cm = CouplingModel(os3, sites)
```

A `CouplingModel` can also be made from an `MPO`, or from several `MPO`s, each kept as one term,
or from `OpStrings` together with an `MPO`:

```julia
cm2 = CouplingModel(H)                 # one MPO
cm3 = CouplingModel(H, Hlr)            # the sum of two MPOs
cm4 = CouplingModel(os2, H)            # os2 + H
```

The terms of a `CouplingModel` can be applied in parallel with `using_threaded_loop(true)`
(see [Performance and threading](../concepts/performance.md)).

## Tree tensor network operators: `LFTNO` and `BTTNO`

For a tree tensor network, the Hamiltonian can be a tensor network operator with the same
structure as the network: one tensor on each node, with the site indices of that node.
`LFTNO` works on any loop-free graph, and `BTTNO` on the binary tree of a `BTTN`:

```julia
psi_tree = random_bttn(sites; linkdims = 8, qn = QN("Sz", 0))

Hb = BTTNO(os3, psi_tree)       # binary tree operator
Hl = LFTNO(os3, psi_tree)       # the same operator, as an LFTNO

inner(psi_tree, Hb, psi_tree) ≈ inner(psi_tree, Hl, psi_tree)   # true
maxlinkdim(Hb)
```

Both are built by the same algorithm as the `MPO`, on the tree instead of the chain. See
[Tree tensor networks](trees.md) for the tree networks themselves.

## Which one should I use?

| | `MPO` | `CouplingModel` | `LFTNO` / `BTTNO` |
|:--|:--|:--|:--|
| MPS algorithms | ✓ | ✓ | |
| Tree algorithms | (via `CouplingModel(mpo)`) | ✓ | ✓ |
| Cost of a local update | grows with the bond dimension $D$ of the operator | grows with the number of terms crossing the bonds | grows with the bond dimension of the operator |
| Best for | most Hamiltonians on chains | few terms, or terms that do not fit a small MPO | long-range interactions on trees |

As a rule of thumb:
 - **MPS**: use an `MPO`. A `CouplingModel` can be faster for short-range interactions with
   many different terms, and is the only choice for some user-defined terms.
 - **Trees**: use a `BTTNO` (or `LFTNO`) for long-range interactions, where it is much faster
   than a `CouplingModel`. For short-range interactions, `CouplingModel` can be slightly faster.

The algorithms accept the forms in the same way: `dmrg2(psi0, H, params)` works for `H` an
`MPO`, a `Vector{MPO}` (their sum) or a `CouplingModel`, and `dmrg1(psi0, H, params)` on a tree
works for `H` a `CouplingModel`, an `LFTNO` or a `BTTNO`.
