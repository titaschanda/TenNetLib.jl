# Environments

DMRG and TDVP update the state at one place at a time: a site, a bond, or a node. The update
needs the **effective Hamiltonian** there: $\langle\psi|H|\psi\rangle$ with the tensors being
updated taken out. The rest of the network is contracted into **environments**, which are
kept and reused from one update to the next.

## MPS

For an MPS and an MPO, the effective Hamiltonian at site $j$ is made of the left environment
$L_{j-1}$ (everything on the left of site $j$), the MPO tensor at $j$, and the right environment
$R_{j+1}$:

![Environments of an MPS](../assets/figures/mps_env.svg)

When the update moves from site $j$ to $j+1$, $L_j$ is computed from $L_{j-1}$ by one
contraction, and the other environments are reused. A `CouplingModel` keeps one environment for
each term that crosses the bond, and sums the terms that are complete.

## Loop-free tensor networks

In a tree, each link of a node splits the network in two. The environment of a link is
everything on the far side of it, contracted. The effective Hamiltonian at a node is made of
the environments of all its links, and the operator on its sites:

![Effective Hamiltonian at a node of a tree](../assets/figures/tree_env.svg)

The environments of a tree are computed only when they are needed, and kept until the tensors
behind them change. A node with $k$ links costs about $\chi^{k+1}$ times the operator bond
dimensions per product, where $\chi$ is the bond dimension of the network.

## `StateEnvs`

`StateEnvs(psi, H)` holds the state and the environments. The environments follow the
orthogonality center of the state:
 - `move_center!(sysenv, pos)` moves the orthogonality center and discards the environments
   that are no longer valid. Use it instead of `orthogonalize!` on `sysenv.psi`.
 - After any other change of `sysenv.psi`, use `move_center!(sysenv, pos; recalcEnv = true)`
   (MPS) or `invalidate_env!` (trees) to discard the environments.
 - `updateH!(sysenv, H)` replaces the Hamiltonian (MPS).

## User-defined environments

Any environment that follows the interface below can be given to `StateEnvs`, and then to every
algorithm: `dmrg!`, `fullsweep!`, `update_position!`, `TDVPEngine`. As an example, here is an
environment that adds a constant `shift` to any other environment.

### MPS

An MPS environment is a subtype of `AbstractProjEnv` that defines `length`, `copy`, `nsite`,
`set_nsite!`, `position!`, `product` and `invalidate_env!`. It can define `noiseterm` to be used
with noise, and `applyH` to be used with Global Subspace Expansion:

```julia
using ITensors, ITensorMPS, TenNetLib
import TenNetLib: product, position!, invalidate_env!, nsite, set_nsite!

struct ShiftedEnv{T} <: AbstractProjEnv
    PH::T
    shift::Float64
end

Base.length(P::ShiftedEnv) = length(P.PH)
Base.copy(P::ShiftedEnv) = ShiftedEnv(copy(P.PH), P.shift)
nsite(P::ShiftedEnv) = nsite(P.PH)
set_nsite!(P::ShiftedEnv, n::Int) = (set_nsite!(P.PH, n); P)
position!(P::ShiftedEnv, psi::MPS, pos::Int) = (position!(P.PH, psi, pos); P)
invalidate_env!(P::ShiftedEnv, first::Int, last::Int) = (invalidate_env!(P.PH, first, last); P)
product(P::ShiftedEnv, v::ITensor) = product(P.PH, v) + P.shift * v
ITensorMPS.noiseterm(P::ShiftedEnv, phi::ITensor, ortho::String) = noiseterm(P.PH, phi, ortho)
```

It is used like any other environment:

```julia
N = 12
sites = siteinds("S=1/2", N; conserve_qns = true)
os = OpStrings()
for j = 1 : N - 1
    os += 1.0, "Sz" => j, "Sz" => j + 1
    os += 0.5, "S+" => j, "S-" => j + 1
    os += 0.5, "S-" => j, "S+" => j + 1
end
H = MPO(os, sites)
psi0 = random_mps(sites, [isodd(n) ? "Up" : "Dn" for n = 1 : N]; linkdims = 4)
params = DMRGParams(; maxdim = [32, 64], nsweeps = [4, 4], noise = [1e-4, 0.0])

sysenv = StateEnvs(psi0, ShiftedEnv(ProjMPO(H), 2.0))
swdata = dmrg!(sysenv, params, 2; outputlevel = 0)
en, _ = dmrg2(psi0, H, params; outputlevel = 0)
swdata.energy[end] - en    # 2.0
```

Penalty states can be added to a user-defined environment too:
`StateEnvs(psi0, ShiftedEnv(ProjMPO(H), 2.0), [psi1]; weight = 10.0)`.

### Loop-free tensor networks

An environment of a loop-free network is a subtype of `AbstractLFTNProjEnv` that defines `copy`,
`position!(P, psi, node)`, `product(P, psi, v)`, `invalidate_env!(P, link)` and
`invalidate_env!(P)`:

```julia
struct ShiftedTreeEnv{T} <: AbstractLFTNProjEnv
    PH::T
    shift::Float64
end

Base.copy(P::ShiftedTreeEnv) = ShiftedTreeEnv(copy(P.PH), P.shift)
position!(P::ShiftedTreeEnv, psi::AbstractLFTN, node::LFTNNode) =
    (position!(P.PH, psi, node); P)
product(P::ShiftedTreeEnv, psi::AbstractLFTN, v::ITensor) =
    product(P.PH, psi, v) + P.shift * v
invalidate_env!(P::ShiftedTreeEnv, link::LFTNLink) = (invalidate_env!(P.PH, link); P)
invalidate_env!(P::ShiftedTreeEnv) = (invalidate_env!(P.PH); P)

psi0 = random_bttn(sites; linkdims = 8, qn = QN("Sz", 0))
P = ShiftedTreeEnv(ProjLFTNO(psi0, LFTNO(os, psi0)), 2.0)
tparams = DMRGParams(; maxdim = [32, 64], nsweeps = [4, 4], noise = [1e-3, 1e-5])
swdata = dmrg!(StateEnvs(psi0, P), tparams; outputlevel = 0)
swdata.energy[end] - en    # ≈ 2.0
```
