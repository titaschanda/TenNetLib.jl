# Gates and operators on tree tensor networks

As for an MPS in ITensors, `apply` applies a gate, a list of gates, or an operator to a
loop-free tensor network (`BTTN` or `LFTN`), and returns the result as a new network with the
same structure. This gives, for example, time evolution of tree tensor networks by Trotter
circuits, and the application of a Hamiltonian $H|\psi\rangle$. All the examples on this page can
be run one after the other.

```julia
using ITensors, ITensorMPS, TenNetLib
```

## Gates

A gate is an `ITensor` with the indices `s'` and `s` of each site it acts on, made, e.g., with
`op`. Its sites can be anywhere in the network:

```julia
N = 16
sites = siteinds("S=1/2", N; conserve_qns = true)
psi = random_bttn(sites; linkdims = 8, qn = QN("Sz", 0))

# A two-site gate on neighboring sites, and one on sites far apart
g1 = op("Sz", sites, 1) * op("Sz", sites, 2)
g2 = 0.5 * op("S+", sites, 3) * op("S-", sites, 14) + 0.5 * op("S-", sites, 3) * op("S+", sites, 14)

phi = apply(g1, psi)
phi2 = apply([g1, g2], psi; maxdim = 32, cutoff = 1e-12)   # g2 after g1
inner(psi, phi) ≈ measure(psi, ["Sz" => 1, "Sz" => 2])      # true
```

The gate is applied to the smallest part of the network that holds all its sites:
 1. the orthogonality center is moved to the nearest node of that part,
 2. the gate is split by SVDs into one small tensor for each node of that part (as an MPO is
    made from a gate), and each node is multiplied by its tensor,
 3. that part of the network is brought back into canonical form, and its links are truncated
    with `cutoff` and `maxdim`.
The rest of the network does not change. For two sites on the same node, this is as cheap as
a two-site update of an MPS.

A gate that changes the QNs, such as $S^+$, moves the network to another symmetry sector: the
dummy `"QN"` index that fixes the sector is updated together with the gate:

```julia
up = apply(op("S+", sites, 5), psi)
only(filter(hastags("QN"), inds(up[qnnode(up)])))   # QN("Sz", 2): Sz = 1
```

!!! info "Fermions"
    For fermions, the gates must contain the Jordan-Wigner strings, e.g., `"F"` on the sites
    between `i` and `j` for the hopping $c^\dagger_i c_j$, as for an MPS in ITensors.

## Time evolution by Trotter circuits

For a Hamiltonian $H = \sum_j h_{j, j+1}$, the second-order Trotter decomposition applies the
gates $e^{-i \delta t\, h_{j,j+1}/2}$ from left to right, then from right to left. Here is the
quench from the Néel state of the Heisenberg chain, on a binary tree:

```julia
# The Néel state: project a random state onto up spins on the odd sites, and down spins on
# the even ones
projectors = [op(isodd(j) ? "ProjUp" : "ProjDn", sites, j) for j = 1 : N]
neel = apply(projectors, psi; normalize = true, cutoff = 1e-12)
measure(Float64, neel, "Sz")   # [0.5, -0.5, 0.5, ...]
```

```julia
dt = 0.05
function heisenberg_gate(i, j, tau)
    h = op("Sz", sites, i) * op("Sz", sites, j) +
        0.5 * op("S+", sites, i) * op("S-", sites, j) +
        0.5 * op("S-", sites, i) * op("S+", sites, j)
    return exp(-im * tau * h)
end
gates = [heisenberg_gate(j, j + 1, dt / 2) for j = 1 : N - 1]
append!(gates, reverse(gates))

state = neel
for step = 1 : 10
    state = apply(gates, state; maxdim = 64, cutoff = 1e-10)
end
measure(state, "Sz", 1)
```

## Operators: `H|ψ⟩`

An `LFTNO` or a `BTTNO` with the structure of the network is applied in the same way:

```julia
os = OpStrings()
for i = 1 : N - 1, j = i + 1 : N
    os += 1.0 / (j - i)^2, "Sz" => i, "Sz" => j
    os += 0.5 / (j - i)^2, "S+" => i, "S-" => j
    os += 0.5 / (j - i)^2, "S-" => i, "S+" => j
end
H = BTTNO(os, psi)

Hpsi = apply(H, psi; maxdim = 64, cutoff = 1e-12)
inner(psi, Hpsi) ≈ inner(psi, H, psi)   # true
```

The operator is applied node by node from the leaves to the root of the operator. With
`alg = "zipup"` (the default), each node is truncated as soon as it is multiplied, with a looser
truncation (`cutoff / 10` and `2 * maxdim`), and a last sweep truncates every link with
`cutoff` and `maxdim`. This is cheap, but less accurate when the bonds are cut far below the
product of the bond dimensions of the network and the operator. With `alg = "naive"`, the
product is formed exactly and then truncated: this is the most accurate, but it costs much more
memory for dense tensors.

```julia
Hpsi_naive = apply(H, psi; alg = "naive", maxdim = 64, cutoff = 1e-12)
```

A useful application is the energy variance, $\langle H^2\rangle - \langle H\rangle^2 = \| H\psi\|^2 -
\langle H \rangle^2$, which measures how close a state is to an eigenstate:

```julia
params = DMRGParams(; maxdim = [16, 32, 64], nsweeps = [4, 4, 6], cutoff = 1e-14,
                    noise = [1e-3, 1e-4, 1e-5], noisedecay = 2.0,
                    disable_noise_after = [3, 3, 4])
en, gs = dmrg1(psi, H, params; outputlevel = 0)
Hgs = apply(H, gs; maxdim = 128, cutoff = 1e-14)
norm(Hgs)^2 - en^2      # ≈ 0 for an eigenstate
```

## Overlaps and norms

`inner(phi, psi)` is the overlap $\langle\phi|\psi\rangle$ of two networks with the same structure
and sites (zero for different symmetry sectors), and `norm(psi)` the norm:

```julia
inner(gs, psi), inner(psi, gs)   # complex conjugates
norm(Hgs)
```
