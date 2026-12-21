# Writing Hamiltonians

A Hamiltonian is written once, as an `OpStrings`, and converted to the form that the algorithms
use: an `MPO`, a `CouplingModel`, or an `LFTNO` or `BTTNO` for loop-free networks. The first
section compares these forms; each of the others shows one task.

!!! info "Assumes"
    The chain of the tutorial [DMRG with MPS](../tutorials/dmrg.md): `N`, the number of sites;
    `sites`, the site indices; `psi0`, an initial MPS; `params`, a `DMRGParams`; `os_flip`,
    `H_zz` and `H_flip`, the parts of the Heisenberg chain.

## Which form to use

| | `MPO` | `CouplingModel` | `LFTNO`, `BTTNO` |
|:--|:--|:--|:--|
| Used with | MPS | MPS and loop-free networks | loop-free networks |
| Cost of a local update grows with | the bond dimension of the MPO | the number of terms that cross the bond | the bond dimension of the operator |
| Usually the best choice for | most Hamiltonians of an MPS | few terms crossing each bond | most Hamiltonians of loop-free networks |

## Writing terms

An [`OpStrings`](../base/opstrings.md) is a sum of terms. Each `os += ...` adds one term: an
optional coefficient, followed by pairs of an operator name and a site. A term can act on any
number of sites, and the sites can be given in any order (for fermionic operators, the order
sets the sign; see [Fermions](../tutorials/fermions.md)). The operator names are those that
ITensors defines for the site type.

```julia
os = OpStrings()
os += 0.5, "S+" => 1, "S-" => 2       # a term of the Heisenberg chain
os += 0.5, "S+" => 3, "S-" => 2       # sites in any order
os += "Sz" => 1, "Sz" => 2            # the coefficient left out: 1
os += 0.5, "Sz" => 4                  # a term on one site
```

These lines only show the syntax; they are not one Hamiltonian. Operators on the same site can
also be multiplied in one name, joined by `" * "`, e.g., `"Sz * Sz"`.

`OpStrings()` stores complex coefficients, and `OpStrings{Float64}()` real ones; adding a
complex coefficient to the latter raises an error. In both cases, the operators built from
terms with real coefficients are real.

## Writing the Heisenberg chain

The Heisenberg chain,
```math
H = \sum_{j=1}^{N-1} \vec{S}_j \cdot \vec{S}_{j+1}
  = \sum_{j=1}^{N-1} \left[ S^z_j S^z_{j+1} + \tfrac{1}{2} \left( S^+_j S^-_{j+1} + S^-_j S^+_{j+1} \right) \right] ,
```
is written in the second form: on their own, $S^x_j$ and $S^y_j$ change $S^z$, so they cannot
be built on QN-conserving sites.

```julia
os = OpStrings()
for j = 1 : N - 1
    os += 1.0, "Sz" => j, "Sz" => j + 1
    os += 0.5, "S+" => j, "S-" => j + 1
    os += 0.5, "S-" => j, "S+" => j + 1
end
H = MPO(os, sites)
```

## Compressing an MPO

`MPO(os, sites)` keeps the MPO exact: only singular values that are numerically zero are
dropped when it is compressed. `cutoff` and `maxdim` compress it further, at the price of an
approximate Hamiltonian:

```julia
H = MPO(os, sites; cutoff = 1e-12)
H = MPO(os, sites; maxdim = 20)
```

## Keeping the terms apart: `CouplingModel`

A [`CouplingModel`](@ref) keeps the terms of the Hamiltonian apart, and the algorithms apply
them one at a time. Terms that act on the same sites are merged first (unless `merge = false`).
An MPO, in contrast, has one tensor on each site and sums all the terms into its links:

![MPO and CouplingModel](../assets/figures/couplingmodel.svg)
*Top: an MPO, with one tensor on each site and all terms summed into its links. Bottom: a `CouplingModel`, a sum of strings of tensors, one for each group of terms on the same sites.*

```julia
H = CouplingModel(os, sites)
energy, psi = dmrg2(psi0, H, params)
```

A `CouplingModel` is efficient when few terms cross each bond. Its terms can be applied in
parallel over Julia threads; see
[Threads](../advanced/threads.md). A `CouplingModel` can also be made from MPOs, each kept as
one term, or from an `OpStrings` and one MPO. With the $S^z S^z$ and spin-flip parts of the
Heisenberg chain from the [DMRG tutorial](../tutorials/dmrg.md#Other-forms-of-the-Hamiltonian):

```julia
H = CouplingModel(H_zz, H_flip)        # two MPOs
H = CouplingModel(os_flip, H_zz)       # an OpStrings and an MPO
```

## Building operators for loop-free networks

For a loop-free tensor network, the Hamiltonian is an operator with the same structure as the
network: a [`BTTNO`](@ref) for a binary tree tensor network and an [`LFTNO`](@ref) for any
other graph. Both are built from the same `OpStrings`, taking the structure from a network or
from a graph:

```julia
tree = random_bttn(sites; linkdims = 16, qn = QN("Sz", 0))
H = BTTNO(os, tree)

graph, site_to_node = fork_graph([N ÷ 2, N ÷ 2])    # two arms of N/2 sites
H = LFTNO(os, sites, graph, site_to_node)
```

The operator of a network with QNs must conserve them: every term must have zero flux, i.e.,
must not change the quantum numbers.
