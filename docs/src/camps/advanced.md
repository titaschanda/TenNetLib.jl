# How it works

This page explains how the library computes with a Clifford-augmented MPS: the frame of the
circuit, the exact rotation of operators, the search for gates, the sweeps of CA-DMRG, time
evolution, and overlaps of states in different frames. Read it to know what the functions do
at each step. The tutorials and how-to guides do not need it.

## The frame of the circuit

A Clifford-augmented MPS is $|\Psi\rangle = C^\dagger |\phi\rangle$. The circuit
$C = u_K \cdots u_2 u_1$ holds the gates in the order in which they were applied to the
state, $u_1$ first. Every calculation is done with the MPS part $|\phi\rangle$ and with
operators rotated into the frame of the circuit, $O_C = C\, O\, C^\dagger$:
```math
\langle \Psi | O | \Psi \rangle = \langle \phi | O_C | \phi \rangle ,
\qquad
H |\Psi\rangle = E |\Psi\rangle \iff H_C |\phi\rangle = E |\phi\rangle .
```
A new gate $U$, found on $|\phi\rangle$, extends the circuit: $|\phi\rangle \to U|\phi\rangle$,
$C \to U C$ and $H_C \to U H_C U^\dagger$. The circuit is never applied to the state. Only
operators pass through it.

## Rotating operators

Operators are given as `OpStrings`. Each term is expanded in Pauli strings, products of $I$,
$X$, $Y$ and $Z$ on its sites. Each string is then carried through the gates, $u_1$ first. A
Clifford gate maps a Pauli string to a single Pauli string times $\pm 1$. The new string and
its sign are read from a table of the images of the 16 two-site Pauli strings under the
gate. The rotation is therefore exact and needs no SVD.

Equal strings are summed at the end, and those with a coefficient not larger than
`Float64_threshold()` are dropped. The gates never change the number of strings, only their
lengths. A term on $n$ sites gives at most $4^n$ strings.

The strings are written with the real matrices `"X"`, `"iY"` $= iY$ and `"Z"`. A real
operator has real coefficients in these strings, and so does its rotation by real gates. Its
MPO therefore stays real. With $S^z$ conserved, $X$ and $Y$ have no definite flux, so the
strings are written with `"S+"`, `"S-"` and `"Z"` instead.
[`clifford_rotate_opstrings`](@ref clifford_rotate_opstrings(circuit::CliffordCircuit, os::OpStrings, sites::Vector{<:Index}))
returns the rotated strings, and
[`clifford_rotate`](@ref clifford_rotate(circuit::CliffordCircuit, os::OpStrings, sites::Vector{Index{T}}) where T)
their MPO.

## Finding the gates

At a bond, the two-site tensor of $|\phi\rangle$ at the orthogonality center is formed, and
the two-site Clifford gates are tried on it. Gates that differ only by single-site Clifford
gates applied after them give the same Schmidt values, so one gate of each such class is
enough. The 11520 two-site Clifford gates fall into 20 such classes. With QNs, only the gates
that conserve them are tried: 4 of the 20 with $S^z$ conserved, 12 with only its parity.

The gates are compared through the Gram matrix of the two-site tensor, summed over the larger
of its two outer links. This matrix is formed once per bond, at a cost of $16 \chi^3$ for the
bond dimension $\chi$. Each gate then costs $O(\chi^2)$ for its Rényi-2 entropy, and the
diagonalization of a $2\chi \times 2\chi$ matrix for its von Neumann entropy.

The default criterion, `"screened_entropy"`, first computes the Rényi-2 entropy of every
gate. It then computes the von Neumann entropy of the `nscreen` best gates and of the
identity, and applies the gate with the lowest one. A gate is applied only if it lowers the
entropy $S$ by more than `max(entanglement_tol, entanglement_rtol * S)`. A gate with a
marginal gain would lengthen the Pauli strings of $H_C$, and so enlarge its MPO, for little
gain in the truncation.

## The sweeps of CA-DMRG

[`clifford_dmrg`](@ref clifford_dmrg(psi0::MPS, os::OpStrings, params::DMRGParams)) is
two-site DMRG of $|\phi\rangle$ with $H_C$: it runs two-site sweeps (`fullsweep!`) with a
solver of its own. At each two-site update, the best gate $U$ is applied to the two-site
tensor after the eigensolver and before the SVD splits the tensor. The truncation thus acts
on the disentangled tensor. Then $H_C$ becomes $U H_C U^\dagger$, and $C$ becomes $U C$.
Only the two MPO tensors of the bond change, and they are rotated in place. The environments
do not contain these tensors, so they stay valid.

The bond dimension of the MPO grows with the gates. The options `mpo_growth_abs` and
`mpo_growth_rel` set a limit to it (see
[choosing the options](howto.md#Choosing-the-options)). When the bond dimension exceeds this
limit after a sweep, the MPO is rebuilt from the Pauli strings of the Hamiltonian rotated
through the whole circuit. All the environments are then computed again.

The search for gates starts at the first sweep that begins with a bond dimension of at least
`clifford_startdim`. It pauses after a full sweep that applies no gate, until the next stage
of the `DMRGParams`.

## Time evolution

A [`CliffordTDVPEngine`](@ref CliffordTDVPEngine) holds the circuit and a `TDVPEngine` of the
MPS part with the rotated Hamiltonian. Since
$e^{\tau H} |\Psi\rangle = C^\dagger e^{\tau H_C} |\phi\rangle$, `tdvpsweep!` evolves
$|\phi\rangle$ with $H_C$.

[`clifford_disentangle!`](@ref clifford_disentangle!(engine::CliffordTDVPEngine)) searches
for gates on a copy of $|\phi\rangle$, as `clifford_disentangle` does. It keeps them only if
they lower the entropy summed over all bonds. If they are kept, the circuit becomes $U C$,
the Hamiltonian is rotated by $U$, and all the environments are computed again. Otherwise,
the engine does not change. The bond dimension of $|\phi\rangle$ may be lower afterwards,
and single-site TDVP cannot raise it again (see
[keeping the bond dimension in single-site TDVP](howto.md#Keeping-the-bond-dimension-in-single-site-TDVP)).

## Overlaps across frames

Two states in different frames can be compared when one circuit is the start of the other,
as for a ground state of `clifford_dmrg` and a state evolved from it. If $C_b = U C_a$,
```math
\langle \Psi_a | \Psi_b \rangle = \langle \phi_a | C_a C_b^\dagger | \phi_b \rangle
= \langle U \phi_a | \phi_b \rangle ,
```
so [`inner`](@ref ITensors.inner(phi_a::MPS, circuit_a::CliffordCircuit, phi_b::MPS, circuit_b::CliffordCircuit))
applies only the extra gates $U$, to the state of the shorter circuit.

## Lower-level functions

The steps above are also available one by one. The how-to guides show them:
 - [turning an MPS into a CAMPS](howto.md#Turning-an-MPS-into-a-CAMPS) with
   `clifford_disentangle`;
 - [rotating an operator into the frame of a circuit](howto.md#Rotating-an-operator-into-the-frame-of-a-circuit)
   with `clifford_rotate`;
 - [converging further at a fixed circuit](howto.md#Converging-further-at-a-fixed-circuit)
   with the ordinary DMRG of the rotated Hamiltonian;
 - [building a circuit by hand](howto.md#Building-a-circuit-by-hand).
