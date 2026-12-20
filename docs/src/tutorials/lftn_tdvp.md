# Time evolution on loop-free networks

The time-dependent variational principle (TDVP) evolves a loop-free tensor network as it
evolves an MPS (see [Time evolution with TDVP](tdvp.md)): it sweeps through the network and
applies the exponential of an effective Hamiltonian to one tensor at a time. For loop-free
networks, TenNetLib.jl has the single-site TDVP of
[SciPost Phys. **8**, 024 (2020)](https://scipost.org/10.21468/SciPostPhys.8.2.024). Its sweeps
do not change the bond dimensions; the Global Subspace Expansion enlarges them between time
steps.

In this tutorial, we compute the ground state of the Heisenberg chain
```math
H = \sum_{j=1}^{N-1} \vec{S}_j \cdot \vec{S}_{j+1}
  = \sum_{j=1}^{N-1} \left[ S^z_j S^z_{j+1} + \tfrac{1}{2} \left( S^+_j S^-_{j+1} + S^-_j S^+_{j+1} \right) \right]
```
on a binary tree tensor network, as in [DMRG on loop-free networks](lftn_dmrg.md), raise the
spin of the middle site with $S^+_{N/2}$, and follow the magnetization
$\langle S^z_{N/2}(t) \rangle$ of that site, which decays as the added spin spreads along the
chain, and the entanglement entropy between the two halves of the chain, which grows.

## The code

```julia
using ITensors, ITensorMPS, TenNetLib

let
    N = 32
    sites = siteinds("S=1/2", N; conserve_qns = true)

    os = OpStrings()
    for j = 1 : N - 1
        os += 1.0, "Sz" => j, "Sz" => j + 1
        os += 0.5, "S+" => j, "S-" => j + 1
        os += 0.5, "S-" => j, "S+" => j + 1
    end

    # ground state in the sector Sz = 0
    psi0 = random_bttn(sites; linkdims = 8, qn = QN("Sz", 0))
    H = BTTNO(os, psi0)
    params = DMRGParams(; maxdim = [16, 32],
                        nsweeps = [5, 5],
                        cutoff = 1e-12,
                        noise = [1e-3, 1e-5],
                        noisedecay = 2.0,
                        disable_noise_after = [4, 4])
    energy, psi = dmrg1(psi0, H, params; outputlevel = 0)

    # one spin raised in the middle of the chain
    phi0 = apply(op("S+", sites, N ÷ 2), psi; normalize = true)

    dt = 0.05
    top = numlayers(phi0)
    engine = TDVPEngine(phi0, H)
    for step = 1 : 100
        # before steps 1, 11, 21, ...: at most 4 more states on each link
        if step % 10 == 1
            krylov_extend!(engine; extension_applyH_maxdim = 64, extension_maxdim = 4,
                           outputlevel = 0)
        end
        tdvpsweep!(engine, -im * dt; outputlevel = 0)

        psi_t = getpsi(engine)
        sz = measure(Float64, psi_t, "Sz")
        S = entropy(psi_t, LFTNLink((top, 1), (top, 2)))   # half chain against half chain
        println(abstime(engine), "  ", sz[N ÷ 2], "  ", S)
    end
end
```

The same script is in [`examples/lftn_tdvp.jl`](https://github.com/titaschanda/TenNetLib.jl/blob/main/examples/lftn_tdvp.jl) of the repository.

## Step by step

The snippets in the rest of this tutorial use the variables of the code above (`N`, `sites`,
`os`, `H`, `psi0`, `psi`, `phi0`, `dt`) as if they were defined at the top level.

The ground state `psi` and the operator `H`, a `BTTNO`, are those of
[DMRG on loop-free networks](lftn_dmrg.md), with a smaller bond dimension. A network has no
product-state constructor; the initial state is made from the ground state by
[`apply`](@ref ITensors.product(::ITensor, ::AbstractLFTN)). $S^+$ moves the network to the
sector $S^z = 1$, which the evolution conserves:

```julia
phi0 = apply(op("S+", sites, N ÷ 2), psi; normalize = true)
```

The engine is the [`TDVPEngine`](@ref TDVPEngine(::AbstractLFTN, ::Any)) of the MPS tutorial,
built from a network. `H` can also be an `LFTNO` or a `CouplingModel`:

```julia
engine = TDVPEngine(phi0, H)
```

Each call of
[`tdvpsweep!`](@ref tdvpsweep!(::TDVPEngine{<:AbstractLFTNProjEnv}, ::Union{Float64, ComplexF64}))
runs one sweep, which evolves the state by one time step.

!!! info "Convention"
    `tdvpsweep!(engine, time_step)` applies $e^{\tau H}$ to the state, where $\tau$ is
    `time_step`. For real time with step `dt`, use `time_step = -im * dt`; for imaginary time,
    use `time_step = -dt`. A sweep evolves by half of `time_step` along the sweep path, and by
    the other half along the reversed path, which makes the integration second order.

The accessors are those of an MPS: [`getpsi`](@ref getpsi(::TDVPEngine)) returns a copy of the
network, [`abstime`](@ref) the time evolved so far, and
[`getenergy`](@ref getenergy(::TDVPEngine)) the energy after the last sweep, which single-site
TDVP conserves:

```julia
psi_t = getpsi(engine)
t = abstime(engine)
E = getenergy(engine)
sz = measure(Float64, psi_t, "Sz")
```

A network has no middle bond, so `getentropy` raises an error;
[`entropy`](@ref TenNetLib.entropy(::AbstractLFTN, ::LFTNLink)) gives the entropy at any link.
In a `BTTN`, the link between the two top nodes, `(numlayers(psi), 1)` and
`(numlayers(psi), 2)`, separates the sites 1 to $N/2$ from the others:

```julia
top = numlayers(psi_t)
S = entropy(psi_t, LFTNLink((top, 1), (top, 2)))
```

The sites $N/2$ and $N/2 + 1$ are neighbors on the chain but far apart in the tree: every
correlation between the two halves of the chain passes through this one link.

## Enlarging the bonds

Single-site TDVP keeps the bond dimensions of the initial state: the state cannot leave the
networks of these dimensions, even when the true evolution would need more. The Global
Subspace Expansion,
[`krylov_extend!(engine)`](@ref krylov_extend!(::TDVPEngine)), adds to every link new basis
states taken from the Krylov vectors $H|\psi\rangle$, $H^2|\psi\rangle$ and so on, which
contain the directions in which the state is about to evolve. The state itself does not
change. In the code above, it is called before the first step and then every 10 steps:

```julia
krylov_extend!(engine; extension_applyH_maxdim = 64, extension_maxdim = 4)
```

`extension_applyH_maxdim` is the largest bond dimension of the Krylov vectors, and
`extension_maxdim` the largest number of states added to each link. Unlike two-site TDVP of
an MPS, the sweeps of a network never truncate: the bond dimensions only grow, by up to
`extension_maxdim` at each expansion, and stay as they are between expansions. The energy and
the norm are conserved.

!!! warning "Set extension_maxdim"
    The cost of an update grows as $m^{k+1}$ at a node with $k$ links of dimension $m$, as
    $m^4$ in a binary tree. Without `extension_maxdim`, a link can grow by up to about
    `extension_krylovdim * extension_applyH_maxdim` states at each expansion, and the time
    steps that follow can become far slower or run out of memory. Choose `extension_maxdim`
    and the interval between expansions so that the bond dimension reached at the last step
    is still affordable.

There is no dynamic sweep, like `nsite = "dynamic"` of an MPS, for loop-free networks: the
expansions are always called by hand. A network of small bond dimension can also be enlarged
once before the engine is built, with
[`krylov_extend!(phi, H)`](@ref krylov_extend!(::AbstractLFTN, ::Any)).

## How a sweep works

A sweep evolves every node forward in time with its effective Hamiltonian, as DMRG updates
every node with it. Moving the orthogonality center from a node $a$ to a neighbor $b$ splits
the tensor of $a$ by a QR decomposition into an isometry $Q$, which stays at $a$, and a bond
matrix $C$ on the link, which is multiplied into the tensor of $b$. Between the two, the bond
matrix is evolved backward in time:
```math
A_a \to e^{\tau H^{(a)}_{\mathrm{eff}}/2} A_a ,
\qquad
C \to e^{-\tau K/2} C ,
```
with the half step $\tau/2$ of a half sweep. The bond Hamiltonian $K$ is the Hamiltonian
projected onto the link:

![The bond Hamiltonian K](../assets/figures/tree_bond.svg)
*The bond Hamiltonian $K$ of the link between the nodes $a$ and $b$, applied to the bond
matrix $C$. $E_a$ holds the isometry $Q$ of $a$, its conjugate, the operator tensor of $a$ and
the environments of the other links of $a$; $E_b$ is the environment of the side of $b$.*

The backward step is done only when the center moves from a node already evolved in this half
sweep to a node not yet evolved. With the default depth-first path, the center crosses each
link exactly once in this direction, so every link is evolved backward exactly once in each
half sweep. For a `BTTN` of 16 sites:

![A half sweep of TDVP](../assets/figures/tdvp_sweep.svg)
*The first half of a TDVP sweep of a `BTTN` of 16 sites. The numbers give the order of the
forward steps, and the arrows the backward steps of the links, in the direction in which the
center crosses them. The other moves of the center are those of the
[sweep path](lftn_dmrg.md#Sweeps-and-local-updates).*

The second half of the sweep follows the same path in reverse. A path given with the keyword
argument `sweeppath` must contain every node, and every node after the first must be a neighbor
of an earlier one, as in any depth-first or breadth-first order; otherwise `tdvpsweep!` raises
an error.

A user-defined environment needs nothing more than for DMRG: $K C$ is computed as
$Q^\dagger H_{\mathrm{eff}} (Q C)$ with its `product`. The built-in environments compute
$K C$ directly, at a lower cost.

## Imaginary time

With `time_step = -δt`, a sweep applies $e^{-\delta t\, H}$ and normalizes the state. Repeated
sweeps converge to the lowest state, within the bond dimensions of the network and the sector
of the initial state:

```julia
engine = TDVPEngine(psi0, H)
for step = 1 : 50
    tdvpsweep!(engine, -0.1; outputlevel = 0)
end
E = getenergy(engine)
```

Like single-site DMRG without noise, it cannot enlarge the links: start from a network with the
bond dimensions you want, or call `krylov_extend!` between the steps. For ground states, DMRG
is usually faster.

## Time-dependent Hamiltonians

[`updateH!(engine, H)`](@ref updateH!(::TDVPEngine{<:AbstractLFTNProjEnv}, ::Any)) replaces
the Hamiltonian of the engine by one of the same form and recomputes the environments. For a
Hamiltonian $H(t)$, it is called before each step with $H$ at the middle of the step:

```julia
# hamiltonian(t): a function that returns the BTTNO of H(t)
engine = TDVPEngine(phi0, hamiltonian(0.0))
for step = 1 : 100
    updateH!(engine, hamiltonian((step - 0.5) * dt))
    tdvpsweep!(engine, -im * dt; outputlevel = 0)
end
```

## Lower levels

`tdvpsweep!(engine, time_step)` runs
[`fullsweep!`](@ref fullsweep!(::StateEnvs{<:AbstractLFTNProjEnv}, ::Any, ::SweepData)) on the
`StateEnvs` of the engine, with `exp_solver` and half of `time_step`: `fullsweep!` with a
`time_step` is a TDVP sweep. Called directly, it accepts a user-defined solver, and its options
can change from sweep to sweep:

```julia
sysenv = StateEnvs(phi0, H)
swdata = SweepData()
for step = 1 : 100
    fullsweep!(sysenv, exp_solver, swdata; time_step = -0.5im * dt, outputlevel = 0)
end
```

An engine can also be made from an existing `StateEnvs`, for example one with a user-defined
environment (see [Environments](../advanced/environments.md)):

```julia
engine = TDVPEngine(sysenv)
```

The options of `exp_solver` start with `solver_` and are passed to `exponentiate` of
[KrylovKit.jl](https://jutho.github.io/KrylovKit.jl/stable/); see
[Solvers](../advanced/solvers.md).
