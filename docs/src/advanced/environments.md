# Environments

DMRG and TDVP change the state at one place at a time: two neighboring sites, one site, or one
node. For each such update, they need the effective Hamiltonian $H_{\mathrm{eff}}$ at that
place, which is the network $\langle\psi|H|\psi\rangle$ with the tensors being updated taken
out. The rest of the network is contracted into a few tensors, the environments. The
environments are kept from one update to the next, so that an update costs a few contractions
instead of a contraction of the whole network.

## Matrix product states

For an MPS and an MPO, the network $\langle\psi|H|\psi\rangle$ is cut at site $j$ into three
parts: the sites to the left of $j$, the site $j$, and the sites to the right of $j$. In the
figures of this page, $|\psi\rangle$ is drawn on top with its sites pointing down, $H$ in the
middle, and $\langle\psi|$ at the bottom.

![The network cut at site j](../assets/figures/mps_env.svg)
*The network $\langle\psi|H|\psi\rangle$ of an MPS and an MPO, cut at site $j$ into the left part, site $j$ and the right part.*

The left part, contracted into one tensor, is the left environment $L_{j-1}$. The right part
is the right environment $R_{j+1}$. Each environment has three legs: a link of $|\psi\rangle$,
a link of $H$, and a link of $\langle\psi|$. The effective Hamiltonian at site $j$ consists of
$L_{j-1}$, the MPO tensor $W_j$ and $R_{j+1}$. Applied to a tensor $v$ that takes the place of
the MPS tensor at site $j$ (red), it gives a new tensor, whose indices are the open legs at the
bottom:

![The effective Hamiltonian at site j](../assets/figures/mps_heff.svg)
*The effective Hamiltonian at site $j$, made of the environments $L_{j-1}$, $R_{j+1}$ and the MPO tensor $W_j$, applied to the tensor $v$ that replaces the MPS tensor. The open legs at the bottom are the indices of $H_{\mathrm{eff}}\, v$; the purple lines are the links of the MPO.*

The eigensolver of DMRG and the exponentiation of TDVP only ever need this product
$H_{\mathrm{eff}}\, v$, many times per update. For a two-site update, $v$ spans the sites $j$
and $j+1$, and the product contains $L_{j-1}$, $W_j$, $W_{j+1}$ and $R_{j+2}$.

When the update moves on from site $j$ to site $j+1$, the new left environment is the old one
with the column of site $j$ added:
```math
L_j = L_{j-1} \cdot \left(\psi_j,\, W_j,\, \psi_j^\dagger\right) .
```
This is a single contraction. The right environment $R_{j+2}$ is still known from the sweep in
the other direction. In this way, each environment is computed once per half sweep.

[`StateEnvs`](@ref) chooses the type of environment from the form of the Hamiltonian:

| Hamiltonian | Environment |
|:------------|:------------|
| `MPO` | `ProjMPO` of ITensorMPS |
| `Vector{MPO}` | [`ProjMPOSum2`](@ref): one environment for each MPO |
| `CouplingModel` | [`ProjCouplingModel`](@ref): one environment for each term that crosses the bond |
| with penalty states | [`ProjPenalty`](@ref) around one of the above |

## Loop-free tensor networks

The same construction works for any loop-free network. Take a binary tree tensor network of
8 sites and its operator, a `BTTNO`. Both have the same tree, with nodes `(1, 1)` to `(1, 4)`
in the lowest layer and `(2, 1)`, `(2, 2)` on top. The network $\langle\psi|H|\psi\rangle$
consists of three copies of the tree, one for $|\psi\rangle$, one for $H$ and one for
$\langle\psi|$ (drawn mirrored), joined by the legs of the sites. Each node of the lowest layer
carries two sites, hence the two vertical lines.

Let the orthogonality center be at the node `(2, 1)` (red in the figure). This node has three
links: to `(1, 1)`, to `(1, 2)`, and to `(2, 2)`. Cutting all three splits the network into
four parts:

![The network cut at the node (2, 1)](../assets/figures/tree_env.svg)
*The network $\langle\psi|H|\psi\rangle$ of a binary tree of 8 sites, cut at the links of the node `(2, 1)` (red), which carries no sites and therefore has no site legs. The braces mark the parts that form the environments $E_1$, $E_2$ and $E_3$ of its three links.*

The part behind each link, contracted into one tensor, is the environment of that link:
$E_1$ contains the node `(1, 1)` with sites 1 and 2, $E_2$ the node `(1, 2)` with sites 3 and
4, and $E_3$ the whole right half of the tree. As for an MPS, each environment has three legs:
one link each of $|\psi\rangle$, $H$ and $\langle\psi|$. An MPS tensor has two links and
therefore two environments, $L$ and $R$; a node of a binary tree has three links and three
environments.

The effective Hamiltonian at `(2, 1)` consists of $E_1$, $E_2$, $E_3$ and the tensor $W$ of
the operator on the node. Applied to a tensor $v$ that takes the place of the tensor of the
network on `(2, 1)`:

![The effective Hamiltonian at the node (2, 1)](../assets/figures/tree_heff.svg)
*The effective Hamiltonian at the node `(2, 1)`, made of the environments $E_1$, $E_2$, $E_3$ and the operator tensor $W$, applied to the tensor $v$ that replaces the tensor of the node. The open legs are the indices of $H_{\mathrm{eff}}\, v$; the purple lines are the links of the operator.*

The node `(2, 1)` carries no sites, so $W$ has no site legs. At a node with sites, such as
`(1, 1)`, $W$ also has the legs of its sites, as in the MPS case.

Now let the orthogonality center move on to `(2, 2)` (red). The node `(2, 2)` again has three
links, and needs the environments behind them:

![The network cut at the node (2, 2)](../assets/figures/tree_env_move.svg)
*The same network with the orthogonality center at the node `(2, 2)` (red), cut at its links.*

The environment behind the link to `(2, 1)`, $E_3'$, covers the parts of $E_1$ and $E_2$ and
the node `(2, 1)`. It is therefore computed with one contraction, from $E_1$, $E_2$ and the
three tensors on `(2, 1)`, and the subtrees below `(2, 1)` are not contracted again. The other
two environments, $E_4$ and $E_5$, were already computed earlier, as the parts from which
$E_3$ was built. In general, the environment behind a link is built from the environments
further out, when it is first needed, and is kept until a tensor in its part of the network
changes.

As for an MPS, `StateEnvs` chooses the type of environment from the form of the Hamiltonian:

| Hamiltonian | Environment |
|:------------|:------------|
| `LFTNO`, `BTTNO` | [`ProjLFTNO`](@ref) |
| `CouplingModel` | [`LFTNProjCouplingModel`](@ref) |
| with penalty states | [`LFTNProjPenalty`](@ref) around one of the above |

## Keeping the environments valid

An environment is a contraction of tensors of the state, and it is valid only as long as these
tensors do not change. The functions of TenNetLib.jl keep track of this. A local update
changes only the tensors at the orthogonality center, and moving the center changes only the
tensors on its way. The environments that contain a changed tensor are discarded, and
computed again when they are next needed.

Changes made to `sysenv.psi` directly are not tracked by the `StateEnvs`, and must be
followed by one of the calls below. The snippets assume a `StateEnvs` `sysenv` of the
Heisenberg chain of the [DMRG tutorial](../tutorials/dmrg.md), with site indices `sites`.

To measure the state, take a copy with [`getpsi`](@ref getpsi(::StateEnvs)). Measuring
`sysenv.psi` itself moves its orthogonality center, which is a change.

```julia
psi = getpsi(sysenv)
sz = measure(Float64, psi, "Sz")
```

To move the orthogonality center, use
[`move_center!(sysenv, pos)`](@ref move_center!(::StateEnvs{<:ProjEnv}, ::Int)), where `pos`
is a site for an MPS and a node for a loop-free network. It moves the center and discards the
environments that the move invalidates. `orthogonalize!(sysenv.psi, pos)` would move the
center without discarding the outdated environments.

```julia
move_center!(sysenv, 10)
```

After any other change of `sysenv.psi`, call `move_center!(sysenv, pos; recalc_env = true)`. It
discards all environments, which are then computed again at the next update. Usually it is
simpler to change a copy, for example with `apply` on `getpsi(sysenv)`, and build a new
`StateEnvs` from it. Changing `sysenv.psi` in place, here by a single-site gate at the
orthogonality center of an MPS, looks like this:

```julia
move_center!(sysenv, 10)

gate = exp(-0.1im * op("Sz", sites, 10))
sysenv.psi[10] = noprime(gate * sysenv.psi[10])

move_center!(sysenv, 10; recalc_env = true)
```

Here only the tensor at the center has changed, which no environment contains, so
`recalc_env = true` is not strictly needed. It is needed whenever tensors away from the
center change.

For a loop-free network,
[`invalidate_env!(sysenv.PH, link)`](@ref invalidate_env!(::ProjLFTNO, ::LFTNLink)) discards
only the environments of one link.

To change the Hamiltonian, use `updateH!(sysenv, H)` (methods for
[MPS](@ref updateH!(::StateEnvs{<:ProjEnv}, ::Any)) and for
[loop-free networks](@ref updateH!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any))). It replaces
the Hamiltonian and recomputes all environments.

## User-defined environments

The environment object of a `StateEnvs` stores the environments and applies the effective
Hamiltonian. The algorithms use it only through a few functions. Any new type that defines
these functions can therefore take the place of the built-in environments, and works with
`dmrg!`, `fullsweep!`, `update_position!` and `TDVPEngine`; `krylov_extend!` also needs the
optional `applyH`. This allows, for example, a Hamiltonian that is neither an MPO nor a sum of
terms, or a faster contraction for a Hamiltonian with a special structure.

### Matrix product states

An environment of an MPS is a subtype of [`AbstractProjEnv`](@ref). The algorithms call the
following functions on it:

| Function | Called | What it must do |
|:---------|:-------|:-----|
| `position!(P, psi, pos)` | before each update at `pos` | compute the environments needed at `pos` |
| `product(P, v)` | many times in each update | return $H_{\mathrm{eff}}\, v$ |
| `invalidate_env!(P, first, last)` | after the tensors of sites `first:last` change | discard the environments that contain them |
| `nsite(P)`, `set_nsite!(P, n)` | when switching between single-site and two-site updates, and to zero sites in the backward steps of single-site and dynamic TDVP | give or set the number of sites of an update: `2`, `1` or `0` |
| `length(P)`, `copy(P)` | when a `StateEnvs` is built or copied | give the number of sites, and copy |
| `noiseterm(P, phi, ortho)` | in DMRG with noise | return the noise term (optional) |
| [`applyH(P, phi)`](@ref applyH(::ProjMPO, ::MPS)) | in Global Subspace Expansion | return $H\vert\phi\rangle$ for a whole MPS (optional) |

These functions belong to ITensors, ITensorMPS and TenNetLib.jl. A new environment imports
them and adds methods for its own type. The example below is an environment for $H + c$,
where $c$ is a constant: it wraps the environment of $H$, passes every function on to it, and
adds $c\, v$ in `product`.

```julia
using ITensors, ITensorMPS, TenNetLib
import ITensorMPS: position!, nsite, set_nsite!, noiseterm
import ITensors: product
import TenNetLib: invalidate_env!, applyH

# H + shift, where H is given by the environment PH
struct ShiftedEnv{T} <: AbstractProjEnv
    PH::T
    shift::Float64
end

# The effective Hamiltonian: that of H, plus the shift
product(P::ShiftedEnv, v::ITensor) = product(P.PH, v) + P.shift * v

# The environments themselves are those of H
function position!(P::ShiftedEnv, psi::MPS, pos::Int)
    position!(P.PH, psi, pos)
    return P
end

function invalidate_env!(P::ShiftedEnv, first::Int, last::Int)
    invalidate_env!(P.PH, first, last)
    return P
end

# Number of sites of an update
nsite(P::ShiftedEnv) = nsite(P.PH)

function set_nsite!(P::ShiftedEnv, n::Int)
    set_nsite!(P.PH, n)
    return P
end

Base.length(P::ShiftedEnv) = length(P.PH)
Base.copy(P::ShiftedEnv) = ShiftedEnv(copy(P.PH), P.shift)

# Optional: noise in DMRG, and Global Subspace Expansion
noiseterm(P::ShiftedEnv, phi::ITensor, ortho::String) = noiseterm(P.PH, phi, ortho)
applyH(P::ShiftedEnv, phi::MPS; kwargs...) = applyH(P.PH, phi; kwargs...)
```

`applyH` returns $H|\phi\rangle$ without the shift. This is enough for the subspace expansion,
since $H$ and $H + c$ span the same Krylov space. The new environment is used like the built-in
ones. Here `H` is an MPO, `psi0` an initial MPS and `params` a `DMRGParams`, as in the
[DMRG tutorial](../tutorials/dmrg.md), and `psi_gs` a ground state, as in
[Finding excited states](../howto/mps.md#Finding-excited-states):

```julia
P = ShiftedEnv(ProjMPO(H), 2.0)

# DMRG
sysenv = StateEnvs(psi0, P)
swdata = dmrg!(sysenv, params, 2)

# DMRG with penalty states
sysenv = StateEnvs(psi0, P, [psi_gs]; weight = 10.0)

# time evolution
engine = TDVPEngine(StateEnvs(psi0, P))
```

### Loop-free tensor networks

An environment of a loop-free network is a subtype of [`AbstractLFTNProjEnv`](@ref):

| Function | Called | What it must do |
|:---------|:-------|:-----|
| `position!(P, psi, node)` | before each update at `node`; `psi` already has its orthogonality center there | compute the environments needed at `node` |
| `product(P, psi, v)` | many times in each update | return $H_{\mathrm{eff}}\, v$ at the orthogonality center of `psi` |
| `invalidate_env!(P, link)` | after the tensors on one side of `link` change | discard the environments of `link` |
| `invalidate_env!(P)` | when a `StateEnvs` is built, by `updateH!` and `krylov_extend!`, with `recalc_env = true` in `move_center!`, and when the network has no orthogonality center | discard all the environments |
| `copy(P)` | when a `StateEnvs` is built or copied | copy |
| [`applyH(P, phi)`](@ref applyH(::ProjLFTNO, ::AbstractLFTN)) | in Global Subspace Expansion | return $H\vert\phi\rangle$ for a whole network (optional) |

Time evolution needs nothing more: the backward steps of TDVP use `product`. The same shifted
Hamiltonian for a loop-free network:

```julia
# uses the imports of the MPS example above
# H + shift, where H is given by the environment PH
struct ShiftedTreeEnv{T} <: AbstractLFTNProjEnv
    PH::T
    shift::Float64
end

product(P::ShiftedTreeEnv, psi::AbstractLFTN, v::ITensor) =
    product(P.PH, psi, v) + P.shift * v

function position!(P::ShiftedTreeEnv, psi::AbstractLFTN, node::LFTNNode)
    position!(P.PH, psi, node)
    return P
end

function invalidate_env!(P::ShiftedTreeEnv, link::LFTNLink)
    invalidate_env!(P.PH, link)
    return P
end

function invalidate_env!(P::ShiftedTreeEnv)
    invalidate_env!(P.PH)
    return P
end

Base.copy(P::ShiftedTreeEnv) = ShiftedTreeEnv(copy(P.PH), P.shift)
```

Here it wraps the environment of a `BTTNO` or an `LFTNO` `H`, with `psi0` and `params` as in
the tutorial [DMRG on loop-free networks](../tutorials/lftn_dmrg.md):

```julia
sysenv = StateEnvs(psi0, ShiftedTreeEnv(ProjLFTNO(psi0, H), 2.0))
swdata = dmrg!(sysenv, params)

# time evolution
engine = TDVPEngine(StateEnvs(psi0, ShiftedTreeEnv(ProjLFTNO(psi0, H), 2.0)))
```

For the Global Subspace Expansion, it would also define
`applyH(P::ShiftedTreeEnv, phi::AbstractLFTN; kwargs...) = applyH(P.PH, phi; kwargs...)`. The
expansion calls it with `maxdim` and `cutoff` only.
