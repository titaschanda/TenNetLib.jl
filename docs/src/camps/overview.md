# Clifford-augmented MPS

!!! warning "Experimental"
    Clifford-augmented MPS are new in TenNetLib.jl. The functions work and are tested, but
    their names and options may still change.

The cost of an MPS calculation is set by its bond dimension, and the bond dimension is set
by the entanglement of the state. Part of that entanglement, however, can be of a simple
kind: the kind that a circuit of Clifford gates creates. Such entanglement can be taken out
of the MPS and kept in the circuit instead. A Clifford-augmented MPS (CAMPS) does exactly
that. It writes the state as
```math
|\Psi\rangle = C^\dagger |\phi\rangle , \qquad C = u_K \cdots u_2 u_1 ,
```
where $|\phi\rangle$ is an MPS, which we call the *MPS part*, and $C$ is a circuit of two-site
Clifford gates $u_1, u_2, \ldots, u_K$, stored as a `CliffordCircuit`. The more entanglement
the circuit carries, the smaller the bond dimension that $|\phi\rangle$ needs.

![A Clifford-augmented MPS](../assets/figures/camps_state.svg)
*A Clifford-augmented MPS: the MPS part $|\phi\rangle$ on top, and the Clifford gates of
$C^\dagger$ below it, acting on its sites.*

## Why Clifford gates

Any circuit could hold entanglement, but we must still be able to compute with the state.
Clifford gates make this cheap. Every operator on spins $1/2$ is a sum of Pauli strings,
products of $I$, $X$, $Y$ and $Z$ on the sites, and a Clifford gate turns each Pauli string
into a single other Pauli string, up to a sign. An operator can therefore be moved through
the circuit exactly:
```math
\langle \Psi | O | \Psi \rangle = \langle \phi | O_C | \phi \rangle ,
\qquad O_C = C \, O \, C^\dagger .
```
The rotated operator $O_C$ has as many Pauli strings as $O$; they only become longer. In
the same way, the Hamiltonian becomes $H_C = C H C^\dagger$, and time evolution becomes
$e^{t H} |\Psi\rangle = C^\dagger e^{t H_C} |\phi\rangle$. Every calculation thus works with
the MPS part and rotated operators, and the circuit never has to be applied to the state.

The gates are found one bond at a time. At a bond, the two-site tensor of $|\phi\rangle$ is
formed, the Clifford gates are tried on it, and the one that leaves the least entanglement
across the bond is kept. There are 11520 two-site Clifford gates, but those that differ only
by single-site gates leave the same entanglement, so 20 representatives are enough; see
[how it works](advanced.md#Finding-the-gates).

## What you can do

| Task | Function |
|:--|:--|
| Find a ground state (CA-DMRG) | [`clifford_dmrg`](@ref clifford_dmrg(psi0::MPS, os::OpStrings, params::DMRGParams)) |
| Evolve a state in time | [`CliffordTDVPEngine`](@ref CliffordTDVPEngine), with `tdvpsweep!` and [`clifford_disentangle!`](@ref clifford_disentangle!(engine::CliffordTDVPEngine)) |
| Turn any MPS into a CAMPS | [`clifford_disentangle`](@ref clifford_disentangle(psi::MPS; kwargs...)) |
| Measure expectation values | [`measure`](@ref measure(::Type{T}, circuit::CliffordCircuit, phi::MPS, opstr::String, pos::Int) where T <: Union{ComplexF64, Float64}), given the circuit |
| Apply an operator or a gate | [`apply`](@ref ITensors.apply(os::OpStrings, circuit::CliffordCircuit, phi::MPS)), given the circuit |
| Compute an overlap | [`inner`](@ref ITensors.inner(phi_a::MPS, circuit_a::CliffordCircuit, phi_b::MPS, circuit_b::CliffordCircuit)), given both circuits |
| Rotate an operator into the frame of a circuit | [`clifford_rotate`](@ref clifford_rotate(circuit::CliffordCircuit, os::OpStrings, sites::Vector{Index{T}}) where T), [`clifford_rotate_opstrings`](@ref clifford_rotate_opstrings(circuit::CliffordCircuit, os::OpStrings, sites::Vector{<:Index})) |
| Build a circuit by hand | [`CliffordCircuit`](@ref CliffordCircuit) |

A rotated Hamiltonian is an ordinary `MPO`, so it also works with the rest of the library:
`dmrg1` and `dmrg2` find excited states with it, for example.

## Things to know before you start

**Only spins $1/2$ and qubits.** CAMPS work with the `"S=1/2"` and `"Qubit"` sites of
ITensors. The sites may have no QNs, or conserve $S^z$ (`conserve_sz`, or `conserve_number`
for `"Qubit"`), or only its parity (`conserve_szparity`, or `conserve_parity`). Other sites
raise an error.

**The Hamiltonian is given as `OpStrings`.** It has to be rotated term by term, so the
functions take the `OpStrings` and build the `MPO` themselves.

**The MPS part is not the state.** `phi` is the state seen through the circuit. Its bond
dimension and its entanglement, including the entropies printed during the sweeps, say
nothing direct about $|\Psi\rangle$. In particular, `measure(phi, "Sz")` measures the
MPS part; the expectation values of the state are `measure(circuit, phi, "Sz")`.

**Real or complex.** Two of the 20 gates contain `"iSWAP"` and are complex. Once one of them
is used, the MPS part and the rotated Hamiltonian become complex. All other gates keep a
real calculation real.

!!! warning "Quantum numbers reduce the gain"
    With QNs, only the gates that conserve them can be used: 4 of the 20 when $S^z$ is
    conserved, and 12 when only its parity is. The gain is then smaller, and can vanish
    altogether. In the Heisenberg chain, for example, none of the four gates that conserve
    $S^z$ lowers the entanglement, so CA-DMRG with $S^z$ conserved is just plain DMRG. CAMPS
    usually gain the most without QNs. Before relying on a calculation with QNs, compare it
    with one without QNs, and with plain DMRG with QNs.

## Where to go next

 - **[Tutorial: ground states with CA-DMRG](tutorial_dmrg.md)** finds the ground state of
   the Heisenberg chain, measures it, and finds an excited state.
 - **[Tutorial: time evolution](tutorial_tdvp.md)** follows a quench, and computes a
   dynamical correlation function.
 - **[How-to guides](howto.md)** show single tasks: disentangling an MPS you already have,
   applying operators, overlaps, choosing the options, and what to do when something goes
   wrong.
 - **[How it works](advanced.md)** explains the frame of the circuit, the exact rotation of
   operators, the search for gates, the sweeps of CA-DMRG, time evolution and overlaps.
 - The **API reference** has its own section for CAMPS:
   [circuits and disentangling](circuit.md), [CA-DMRG](dmrg.md),
   [time evolution](tdvp.md), and [measurements, operators and overlaps](measure.md).

## References

 - X. Qian, J. Huang and M. Qin, *Augmenting Density Matrix Renormalization Group with
   Clifford Circuits*, [Phys. Rev. Lett. **133**, 190402 (2024)](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.133.190402); [arXiv:2405.09217](https://arxiv.org/abs/2405.09217).
   CA-DMRG and the Clifford-augmented MPS.
 - M. Frau, P. S. Tarabunga, M. Collura, E. Tirrito and M. Dalmonte, *Stabilizer
   disentangling of conformal field theories*, [SciPost Phys. **18**, 165 (2025)](https://scipost.org/10.21468/SciPostPhys.18.5.165). Disentangling an MPS with Clifford
   gates.

**Next:** [Tutorial: ground states with CA-DMRG](tutorial_dmrg.md).
