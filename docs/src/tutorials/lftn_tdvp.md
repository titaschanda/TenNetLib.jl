# Time evolution on loop-free networks

The time-dependent variational principle (TDVP) evolves a loop-free tensor network as it
evolves an MPS (see [Time evolution with TDVP](tdvp.md)): it sweeps through the network and
applies the exponential of an effective Hamiltonian to one tensor at a time. For loop-free
networks, TenNetLib.jl has the single-site TDVP of D. Bauernfeind and M. Aichhorn,
[SciPost Phys. **8**, 024 (2020)](https://scipost.org/10.21468/SciPostPhys.8.2.024). Its sweeps
do not change the bond dimensions; the Global Subspace Expansion enlarges them between time
steps.

In this tutorial, we compute the ground state of the Heisenberg chain
```math
H = \sum_{j=1}^{N-1} \vec{S}_j \cdot \vec{S}_{j+1}
  = \sum_{j=1}^{N-1} \left[ S^z_j S^z_{j+1} + \tfrac{1}{2} \left( S^+_j S^-_{j+1} + S^-_j S^+_{j+1} \right) \right]
```
on a binary tree tensor network, as in [DMRG on loop-free networks](lftn_dmrg.md), and raise
the spin of the middle site with $S^+_{N/2}$. We then follow the magnetization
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
        # before steps 1, 11, 21, ...: about 4 more states on each link
        if step % 10 == 1
            krylov_extend!(engine; extension_applyH_maxdim = 64, extension_maxdim = 4,
                           outputlevel = 0)
        end
        tdvpsweep!(engine, -im * dt; outputlevel = 0)

        psi_t = getpsi(engine)
        sz = measure(Float64, psi_t, "Sz")
        S = entanglement_entropy(psi_t, LFTNLink((top, 1), (top, 2)))   # half chain against half chain
        println(abstime(engine), "  ", sz[N ÷ 2], "  ", S)
    end
end
```

The same script is in [`examples/lftn_tdvp.jl`](https://github.com/titaschanda/TenNetLib.jl/blob/main/examples/lftn_tdvp.jl) of the repository.

## Step by step

The snippets in the rest of this tutorial use the variables of the code above (`N`, `sites`,
`os`, `H`, `psi0`, `psi`, `phi0`, `dt`) as if they were defined at the top level.

### The initial state

The ground state `psi` and the operator `H`, a `BTTNO`, are those of
[DMRG on loop-free networks](lftn_dmrg.md), with a smaller bond dimension. A network has no
product-state constructor; the initial state is made from the ground state by
[`apply`](@ref ITensors.product(::ITensor, ::AbstractLFTN)). $S^+$ moves the network to the
sector $S^z = 1$, which the evolution conserves:

```julia
phi0 = apply(op("S+", sites, N ÷ 2), psi; normalize = true)
```

### The engine and the time step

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
    `time_step`. For real time with step `dt`, use `time_step = -im * dt`; for imaginary time
    with step $\beta$, use `time_step` $= -\beta$. Each half sweep, along the sweep path and back
    along the reversed path, evolves by half of `time_step`, which makes the integration second
    order.

### Enlarging the links

Single-site TDVP keeps the bond dimensions of the initial state: the state stays among networks
of these bond dimensions, even when the exact evolution would need larger ones. The Global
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
an MPS, the sweeps of a network never truncate: the bond dimensions grow only at the
expansions, each time by about `extension_maxdim` (a group of degenerate states is never
split), and stay fixed in between. The energy and the norm are conserved.

!!! warning "Set extension_maxdim"
    The bond dimensions grow at every expansion and never shrink. Choose `extension_maxdim`
    and the interval between expansions so that the bond dimension reached at the last step
    is still affordable (see
    [Choosing the parameters](../howto/parameters.md#Global-Subspace-Expansion)).

Loop-free networks have no dynamic sweep like `nsite = "dynamic"` of an MPS: `krylov_extend!`
is always called by hand. A network of small bond dimension can also be enlarged
once before the engine is built, with
[`krylov_extend!(phi, H)`](@ref krylov_extend!(::AbstractLFTN, ::Any)).

### Results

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
[`entanglement_entropy`](@ref entanglement_entropy(::AbstractLFTN, ::LFTNLink)) gives the entropy at any link.
In a `BTTN`, the link between the two top nodes, `(numlayers(psi), 1)` and
`(numlayers(psi), 2)`, separates the sites 1 to $N/2$ from the others:

```julia
top = numlayers(psi_t)
S = entanglement_entropy(psi_t, LFTNLink((top, 1), (top, 2)))
```

The sites $N/2$ and $N/2 + 1$ are neighbors on the chain but far apart in the tree: every
correlation between the two halves of the chain passes through this one link.

## Where to go next

The how-to guide [Tasks with loop-free networks](../howto/lftn.md) shows the other ways to
evolve a network:

 - [evolution in imaginary time](../howto/lftn.md#Evolving-in-imaginary-time),
 - [time-dependent Hamiltonians](../howto/lftn.md#Evolving-with-a-time-dependent-Hamiltonian),
 - [Trotter gates applied with `apply`](../howto/lftn.md#Applying-a-Trotter-step).

How a TDVP sweep of a network works, with its backward steps on the links, is explained in
[Sweeps of loop-free networks](../advanced/lftn_sweeps.md#A-TDVP-sweep).

**Next:** [Fermions: the Hubbard chain](fermions.md).
