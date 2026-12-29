# Writing Hamiltonians

A Hamiltonian is written once, as an `OpStrings`, and converted to the form that the algorithms
of each kind of state use. The first section lists these forms; each of the others shows one
task.

!!! info "Assumes"
    The chain of the tutorial [ground states with DMRG](../mps/tutorial_dmrg.md): `N`, the
    number of sites; `sites`, the site indices; `os`, the Heisenberg chain as an `OpStrings`;
    `psi0`, an initial MPS; `params`, a `DMRGParams`.

## Which form to use

| Kind of state | Forms of the Hamiltonian | Built by |
|:--|:--|:--|
| Finite MPS | `MPO`, a vector of MPOs, [`CouplingModel`](@ref) | [`MPO(os, sites)`](@ref ITensorMPS.MPO(::OpStrings{Float64}, ::Vector{Index{Int}})), `CouplingModel(os, sites)` |
| Loop-free networks | [`BTTNO`](@ref), [`LFTNO`](@ref), `CouplingModel` | `BTTNO(os, tree)`, `LFTNO(os, net)`, `CouplingModel(os, sites)` |
| Clifford-augmented MPS | the `OpStrings` itself | the functions of CAMPS, which rotate it into the frame of the circuit |
| Infinite MPS | [`UnitCellMPO`](@ref) | `UnitCellMPO(os, sites)`, from the terms of one cell |

For finite MPS and loop-free networks, the forms differ in what the cost of a local update
grows with:

| | `MPO` | `CouplingModel` | `LFTNO`, `BTTNO` |
|:--|:--|:--|:--|
| Used with | MPS | MPS and loop-free networks | loop-free networks |
| Cost of a local update grows with | the bond dimension of the MPO | the number of terms that cross the bond | the bond dimension of the operator |
| Usually the best choice for | most Hamiltonians of an MPS | few terms crossing each bond | most Hamiltonians of loop-free networks |

## Writing terms

An [`OpStrings`](../base/opstrings.md) is a sum of terms. Each `os += ...` adds one term: an
optional coefficient, followed by pairs of an operator name and a site. A term can act on any
number of sites, and the sites can be given in any order (for fermionic operators, the order
sets the sign; see [Fermions](../mps/tutorial_fermions.md)). The operator names are those that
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

## Giving the Hamiltonian as a sum of MPOs

The Hamiltonian of an MPS can also be a vector of MPOs, whose sum is the Hamiltonian. This
keeps the bond dimension of each MPO small when the Hamiltonian has parts of different
structure. Here the Heisenberg chain is split into its $S^z S^z$ terms and its spin-flip terms:

```julia
os_zz = OpStrings()
os_flip = OpStrings()
for j = 1 : N - 1
    os_zz += 1.0, "Sz" => j, "Sz" => j + 1
    os_flip += 0.5, "S+" => j, "S-" => j + 1
    os_flip += 0.5, "S-" => j, "S+" => j + 1
end
H_zz = MPO(os_zz, sites)
H_flip = MPO(os_flip, sites)

energy, psi = dmrg2(psi0, [H_zz, H_flip], params)
```

## Keeping the terms apart: `CouplingModel`

A [`CouplingModel`](@ref) keeps the terms of the Hamiltonian apart, and the algorithms apply
them one at a time. Terms that act on the same sites are merged first, and a group whose sum is
zero up to rounding is dropped. With `merge = false`, terms on several sites stay separate, while
terms on a single site are still added together.
An MPO, in contrast, has one tensor on each site and sums all the terms into its links:

![MPO and CouplingModel](../assets/figures/couplingmodel.svg)
*Top: an MPO, with one tensor on each site and all terms summed into its links. Bottom: a `CouplingModel`, a sum of strings of tensors, one for each group of terms on the same sites.*

```julia
H = CouplingModel(os, sites)
energy, psi = dmrg2(psi0, H, params)
```

A `CouplingModel` is efficient when few terms cross each bond. Its terms can be applied in
parallel over Julia threads; see [Threads over terms](settings.md#Threads-over-terms). A
`CouplingModel` can also be made from MPOs, each kept as one term, or from an `OpStrings` and
one MPO. With the $S^z S^z$ and spin-flip parts of the Heisenberg chain from the
[previous section](#Giving-the-Hamiltonian-as-a-sum-of-MPOs):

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

## Giving the Hamiltonian of a Clifford-augmented MPS

The functions of Clifford-augmented MPS, such as
[`clifford_dmrg`](@ref clifford_dmrg(psi0::MPS, os::OpStrings, params::DMRGParams)) and
[`CliffordTDVPEngine`](@ref CliffordTDVPEngine), take the `OpStrings` itself: each term is
rotated into the frame of the circuit, and the `MPO` is built from the rotated terms. The sites
must be `"S=1/2"` or `"Qubit"` sites. See
[the Hamiltonian as `OpStrings`](../camps/tutorial_dmrg.md#The-Hamiltonian-as-OpStrings) in the
CA-DMRG tutorial.

## Writing the Hamiltonian of an infinite MPS

The `OpStrings` of an infinite MPS holds the terms of one unit cell of $L$ sites, each written
once, with its first site in the cell; a site beyond $L$ belongs to the next cell. The sites
come from [`unitcell_siteinds`](@ref unitcell_siteinds(sites::Vector{I}, charge::QN = QN()) where I <: Index),
and `UnitCellMPO(os, sites)` builds the infinite MPO of the sum over all cells; see
[the Hamiltonian](../ucmps/tutorial_vumps.md#The-Hamiltonian) in the VUMPS tutorial.

## Applying a fermionic operator as a gate

A gate is an `ITensor`, and `apply` cannot tell which of its operators are fermionic. A
fermionic gate must therefore contain its strings, as in ITensors. `bosonize` gives them. Here
`sites` are the `"Electron"` sites of the tutorial
[fermions in the Hubbard chain](../mps/tutorial_fermions.md), and `psi` its ground state. For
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
phi = apply(hop, psi)    # psi: a Hubbard ground state, as an MPS or as a BTTN
```

`apply` works in the same way for an MPS (the `apply` of ITensorMPS) and for a loop-free
network. The hopping operator is not unitary, so the result is not normalized.
