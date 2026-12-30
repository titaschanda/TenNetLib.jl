# Tutorial: time evolution on a binary tree

The time-dependent variational principle (TDVP) evolves a loop-free tensor network as it
evolves an MPS: it sweeps through the network and applies the exponential of an effective
Hamiltonian to one tensor at a time (see [time evolution with TDVP](../mps/tutorial_tdvp.md)).
For loop-free networks, TenNetLib.jl has the single-site TDVP of D. Bauernfeind and
M. Aichhorn,
[SciPost Phys. **8**, 024 (2020)](https://scipost.org/10.21468/SciPostPhys.8.2.024).
Its sweeps do not change the bond dimensions. Between time steps, the Global Subspace
Expansion enlarges them.

In this tutorial, we compute the ground state of the Heisenberg chain
```math
H = \sum_{j=1}^{N-1} \vec{S}_j \cdot \vec{S}_{j+1}
  = \sum_{j=1}^{N-1} \left[ S^z_j S^z_{j+1} + \tfrac{1}{2} \left( S^+_j S^-_{j+1} + S^-_j S^+_{j+1} \right) \right]
```
on a binary tree tensor network, as in [DMRG on a binary tree](tutorial_dmrg.md), and raise
the spin of the middle site with $S^+_{N/2}$. We then follow two quantities in time. The
magnetization $\langle S^z_{N/2}(t) \rangle$ of that site decays as the added spin spreads
along the chain. The entanglement entropy between the two halves of the chain grows.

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
    psi0 = random_bttn(sites; linkdims = 32, qn = QN("Sz", 0))

    H = BTTNO(os, psi0)

    params = DMRGParams(; maxdim = [32, 64],
                        nsweeps = [5, 5],
                        cutoff = 1e-12,
                        noise = [1e-3, 1e-5],
                        noisedecay = 2.0,
                        disable_noise_after = [4, 4])

    energy, psi = dmrg1(psi0, H, params; outputlevel = 0)

    # one spin raised in the middle of the chain
    Splus = op("S+", sites, N ÷ 2)
    phi0 = apply(Splus, psi; normalize = true)

    # the link between the two top nodes: half chain against half chain
    top = numlayers(phi0)
    link = LFTNLink((top, 1), (top, 2))

    dt = 0.05
    engine = TDVPEngine(phi0, H)
    for step = 1 : 100
        # before steps 1, 11, 21, ...: up to 4 more states on each link
        if step % 10 == 1
            krylov_extend!(engine; extension_applyH_maxdim = 64,
                           extension_maxdim = 4, outputlevel = 0)
        end

        tdvpsweep!(engine, -im * dt; outputlevel = 0)

        psi_t = getpsi(engine)
        sz = measure(Float64, psi_t, "Sz")
        S = entanglement_entropy(psi_t, link)

        t = abstime(engine)
        println(t, "  ", sz[N ÷ 2], "  ", S)
    end
end
```

The same script is in
[`examples/lftn_tdvp.jl`](https://github.com/titaschanda/TenNetLib.jl/blob/main/examples/lftn_tdvp.jl)
of the repository.

## Step by step

The snippets below use the variables of the code above (`N`, `sites`, `os`, `H`, `psi0`,
`psi`, `phi0`, `link`, `dt`, `engine`) as if they were defined at the top level.

### The initial state

The ground state `psi` and the operator `H`, a `BTTNO`, are those of
[DMRG on a binary tree](tutorial_dmrg.md), with a smaller bond dimension. A network has no
product-state constructor. Here, the initial state is made from the ground state by applying
$S^+_{N/2}$ with [`apply`](@ref ITensors.product(::ITensor, ::AbstractLFTN)):

```julia
Splus = op("S+", sites, N ÷ 2)
phi0 = apply(Splus, psi; normalize = true)
```

A gate that changes the quantum numbers, such as $S^+$, moves the network to another symmetry
sector, here $S^z = 1$. The evolution conserves this sector. `apply` normalizes the result
only with `normalize = true`.

### The link between the two halves

After each step, the entanglement entropy is measured across the link between the two top
nodes. This link separates the sites 1 to $N/2$ from the others, as in
[measuring the ground state](tutorial_dmrg.md#Measuring-the-ground-state) of the DMRG
tutorial:

```julia
top = numlayers(phi0)
link = LFTNLink((top, 1), (top, 2))
```

The sites $N/2$ and $N/2 + 1$ are neighbors on the chain but far apart in the tree: every
correlation between the two halves of the chain passes through this one link.

### The engine

The engine is the [`TDVPEngine`](@ref TDVPEngine(::AbstractLFTN, ::Any)) of the MPS tutorial,
built from a network. `dt` is the time step. `H` can also be an `LFTNO` or a
`CouplingModel`:

```julia
dt = 0.05
engine = TDVPEngine(phi0, H)
```

### Enlarging the links

Single-site TDVP keeps the bond dimensions of the initial state, even when the exact evolution
would need larger ones. The Global Subspace Expansion,
[`krylov_extend!(engine)`](@ref krylov_extend!(::TDVPEngine)), adds to every link the
directions in which the state is about to evolve, as for single-site TDVP of an MPS (see
[Evolving with single-site TDVP](../mps/howto.md#Evolving-with-single-site-TDVP)). It does
not change the state. The code calls it before the first step and then every 10 steps:

```julia
krylov_extend!(engine; extension_applyH_maxdim = 64,
               extension_maxdim = 4, outputlevel = 0)
```

`extension_applyH_maxdim` is the largest bond dimension of the Krylov vectors.
`extension_maxdim` is the largest number of states added to each link. Unlike TDVP of an MPS,
the sweeps of a network never truncate. The bond dimensions grow only at the expansions, each
time by at most about `extension_maxdim`.

!!! warning "Set extension_maxdim"
    Choose `extension_maxdim` and the interval between expansions so that the bond dimension
    reached at the last step is still affordable. The bond dimensions never shrink (see
    [Choosing the parameters](../start/parameters.md#Global-Subspace-Expansion)).

Loop-free networks have no dynamic sweep like `nsite = "dynamic"` of an MPS, so
`krylov_extend!` is always called by hand.

### One time step

Each call of
[`tdvpsweep!`](@ref tdvpsweep!(::TDVPEngine{<:AbstractLFTNProjEnv}, ::Union{Float64, ComplexF64}))
runs one sweep, which evolves the state by one time step. `outputlevel = 0` turns off the
summary that is otherwise printed after each sweep:

```julia
tdvpsweep!(engine, -im * dt; outputlevel = 0)
```

The time step follows the [conventions](../start/first_steps.md#Conventions) of the library:
`tdvpsweep!(engine, time_step)` applies $e^{\tau H}$, where $\tau$ is `time_step`. A
real-time step `dt` is therefore given as `-im * dt`. The first half of the sweep goes along
the [sweep path](advanced.md#The-sweep-path) through the network, and the second half goes
back along it. Each half uses half of the step.

### Measuring the magnetization and the entropy

The accessors are those of an MPS: [`getpsi`](@ref getpsi(::TDVPEngine)) returns a copy of the
network, and [`abstime`](@ref) the time evolved so far. After each step, the code measures
$\langle S^z_j \rangle$ on every site. It also measures the entanglement entropy across `link`,
with [`entanglement_entropy`](@ref entanglement_entropy(::AbstractLFTN, ::LFTNLink)). It
prints the time, $\langle S^z_{N/2} \rangle$ and the entropy:

```julia
psi_t = getpsi(engine)
sz = measure(Float64, psi_t, "Sz")
S = entanglement_entropy(psi_t, link)

t = abstime(engine)
println(t, "  ", sz[N ÷ 2], "  ", S)
```

## Data of the sweeps

The engine keeps the same data of the sweeps as for an MPS (see
[data of the sweeps](../mps/tutorial_tdvp.md#Data-of-the-sweeps)), with two differences:
 - `getentropy` raises an error, since a network has no middle bond. `entanglement_entropy`
   gives the entropy across any link instead, as in the code above;
 - [`totalerror`](@ref totalerror) stays zero, since the sweeps of a network never truncate.

In real time, the energy after the last sweep, returned by
[`getenergy`](@ref getenergy(::TDVPEngine)), stays constant, since single-site TDVP conserves
the energy and the norm.

## Where to go next

The [how-to guides for loop-free networks](howto.md) show the other ways to evolve a network,
one task per section:

 - [evolution in imaginary time](howto.md#Evolving-in-imaginary-time),
 - [time-dependent Hamiltonians](howto.md#Evolving-with-a-time-dependent-Hamiltonian),
 - [Trotter gates applied with `apply`](howto.md#Applying-a-Trotter-step).

How a TDVP sweep of a network works, with its backward steps on the links, is explained in
[How it works](advanced.md#A-TDVP-sweep).

**Next:** [Clifford-augmented MPS](../camps/overview.md).
