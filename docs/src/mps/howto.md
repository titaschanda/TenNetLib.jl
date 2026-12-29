# How-to guides for MPS

Short recipes for finite matrix product states, one task per section. They build on the
tutorials [ground states with DMRG](tutorial_dmrg.md) and
[time evolution with TDVP](tutorial_tdvp.md), and do not repeat what those explain.

!!! info "Assumes"
    The chain of the tutorial [ground states with DMRG](tutorial_dmrg.md): `N`, the number of
    sites; `sites`, the site indices; `H`, the Hamiltonian as an `MPO`; `psi0`, an initial
    MPS; `params`, a `DMRGParams`; `psi`, a converged ground state. For time evolution, also
    `dt`, the time step of the tutorial [time evolution with TDVP](tutorial_tdvp.md).

## Finding excited states

To find excited states, DMRG minimizes the energy of
```math
H' = H + w \sum_k |\psi_k\rangle\langle\psi_k| ,
```
where $|\psi_k\rangle$ are the states found before. If the weight $w$ is larger than the energy
difference between the state we look for and the ground state, the lowest state of $H'$ is the
next excited state of $H$. The states found before are given as a vector before the
parameters. The four lowest states, one after the other:

```julia
energy_gs, psi_gs = dmrg2(psi0, H, params)
Es = [energy_gs]
states = [psi_gs]
for k = 1 : 3
    energy_k, psi_k = dmrg2(psi0, H, states, params; weight = 10.0)
    push!(Es, energy_k)
    push!(states, psi_k)
end
```

## Finding the highest state

With `solver_which_eigenvalue = :LR`, the local eigensolver looks for the largest eigenvalue
instead of the smallest, and DMRG finds the state of highest energy:

```julia
energy_max, psi_max = dmrg2(psi0, H, params; solver_which_eigenvalue = :LR)
```

## Continuing a calculation with other parameters

`dmrg2` and `dmrg1` start from scratch at every call. To continue a calculation, build the
[`StateEnvs`](@ref) yourself, which holds the state together with its environments, and call
[`dmrg!`](@ref dmrg!(::StateEnvs{<:ProjEnv}, ::DMRGParams, ::Int)) on it as often as you
like. The last argument of `dmrg!` is the number of sites of each update, `2` or `1`. A common
pattern is two-site DMRG followed by a few cheap single-site sweeps without noise:

```julia
sysenv = StateEnvs(psi0, H)
swdata = dmrg!(sysenv, params, 2)

params1 = DMRGParams(; maxdim = [128], nsweeps = [4], cutoff = 1e-12)
swdata = dmrg!(sysenv, params1, 1)

energy = swdata.energy[end]
psi = getpsi(sysenv)
```

`dmrg!` returns a [`SweepData`](@ref), the history of the sweeps: its fields `energy`,
`maxchi`, `entropy` and `maxtruncerr` hold, for each sweep, the energy, the largest bond
dimension, the entanglement entropy of the middle bond and the largest truncation error.

Take the state out with [`getpsi`](@ref getpsi(::StateEnvs)), not as `sysenv.psi`. Measuring
`sysenv.psi` directly would move its orthogonality center behind the back of the
environments. `getpsi` returns a shallow copy, which shares the tensors with the state inside;
`measure` and `orthogonalize!` replace tensors and are safe on it, but `normalize!` of an `MPS`
rescales a tensor in place, so call it on a `deepcopy`.

For excited states, give the states to project out to the `StateEnvs`:

```julia
sysenv1 = StateEnvs(psi0, H, [psi_gs]; weight = 10.0)
dmrg!(sysenv1, params, 2)
```

## Leaving a local minimum with the Global Subspace Expansion

DMRG can get stuck in a local minimum: a state that no local update improves, although it is
not the ground state. The Global Subspace Expansion (GSE) of M. Yang and S. R. White,
[Phys. Rev. B **102**, 094315 (2020)](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.102.094315),
can pull it out. [`krylov_extend!`](@ref krylov_extend!(::StateEnvs{<:ProjEnv})) adds new basis
states to every bond, taken from the Krylov vectors $H|\psi\rangle$, $H^2|\psi\rangle$, and so
on, without changing the state. These vectors involve the whole Hamiltonian at once, so they
contain directions that local updates cannot reach.

Run DMRG up to a small bond dimension, expand once, and continue with the bond dimension you
want:

```julia
sysenv = StateEnvs(psi0, H)

# DMRG up to a small bond dimension
dmrg!(sysenv, DMRGParams(; maxdim = [16, 32], nsweeps = [4, 4], cutoff = 1e-12), 2)

# Global Subspace Expansion: about 32 new states on each bond
krylov_extend!(sysenv; extension_applyH_maxdim = 64, extension_maxdim = 32)

# DMRG with the final bond dimension
dmrg!(sysenv, DMRGParams(; maxdim = [64, 128], nsweeps = [4, 4], cutoff = 1e-12), 2)
```

`extension_applyH_maxdim` is the largest bond dimension of the Krylov vectors (there are
`extension_krylovdim` of them, 3 by default), and `extension_maxdim` the largest number of
states added to each bond.

!!! warning "Set extension_maxdim"
    Without it, a bond can grow by up to about `extension_krylovdim * extension_applyH_maxdim`
    states, and the next sweeps can become far slower (see
    [Choosing the parameters](../start/parameters.md#Global-Subspace-Expansion)).

## Following the ground state while the Hamiltonian changes

To follow the ground state through a range of a parameter of the Hamiltonian, start each run
from the ground state of the previous value; this usually needs only a few sweeps.
[`updateH!`](@ref updateH!(::StateEnvs{<:ProjEnv}, ::Any)) replaces the Hamiltonian of a
`StateEnvs` and recomputes its environments. The new Hamiltonian must have the same form as
the old one, e.g., an `MPO` for an `MPO`.

```julia
# Hs: a vector of MPOs, one for each value of the parameter
params_follow = DMRGParams(; maxdim = [128], nsweeps = [4], cutoff = 1e-12)

sysenv = StateEnvs(psi0, Hs[1])
dmrg!(sysenv, params, 2)                # full DMRG for the first value
for H in Hs[2 : end]
    updateH!(sysenv, H)
    dmrg!(sysenv, params_follow, 2)     # a few sweeps from the previous ground state
    psi = getpsi(sysenv)
    # measure psi here
end
```

## Evolving with single-site TDVP

Single-site TDVP (`nsite = 1`) is cheaper than two-site TDVP and conserves the energy and the
norm, but it cannot increase the bond dimension: started from a product state, it would never
leave it. The Global Subspace Expansion fixes this. Before a step,
[`krylov_extend!`](@ref krylov_extend!(::TDVPEngine)) adds to every bond the directions in which
the state is about to evolve, taken from the Krylov vectors $H|\psi\rangle$,
$H^2|\psi\rangle$, and so on; the state itself does not change.

Expand before the first step and then every few steps. The new basis states start with a tiny
weight, so the sweep right after an expansion uses `cutoff = 0.0`; otherwise its truncation
would remove them again before the state has grown into them.

```julia
engine = TDVPEngine(psi0, H)
for step = 1 : 100
    if step == 1 || step % 5 == 0
        krylov_extend!(engine; extension_krylovdim = 3, extension_applyH_maxdim = 128,
                       extension_maxdim = 32)
        tdvpsweep!(engine, -im * dt; nsite = 1, maxdim = 128, cutoff = 0.0)
    else
        tdvpsweep!(engine, -im * dt; nsite = 1, maxdim = 128, cutoff = 1e-12)
    end
end
```

The energy and the norm are then conserved up to the truncations after each expansion. As in
DMRG, always set `extension_maxdim`.

## Evolving with dynamic TDVP

Late in an evolution, many bonds have reached `maxdim` or stopped growing, and only a few still
need the expensive two-site updates. With `nsite = "dynamic"`, the default of `tdvpsweep!`, the
update is chosen bond by bond (see [`dynamic_fullsweep!`](@ref)): a bond that has reached
`maxdim` gets a single-site update, and any other bond gets a two-site update only if that
would add more than `dynamic_threshold` (by default `cutoff`) of weight to new basis states. A
larger `dynamic_threshold` uses more single-site updates, which is cheaper and less accurate.

The dynamic sweeps also run the Global Subspace Expansion of the previous section by
themselves: at the first sweep and, with `extendat = n`, at every $n$-th sweep after it
(`extendat = -1` turns it off). The options of `krylov_extend!` are given to `tdvpsweep!`:

```julia
engine = TDVPEngine(psi0, H)
for step = 1 : 100
    tdvpsweep!(engine, -im * dt; nsite = "dynamic", maxdim = 128, cutoff = 1e-12,
               extendat = 5, extension_krylovdim = 3, extension_maxdim = 32)
end
```

## Evolving in imaginary time

A negative real time step, `time_step` $= -\beta$, makes each sweep apply $e^{-\beta H}$, which
drives the state toward the ground state of its symmetry sector. The state is normalized after
each local update.

```julia
engine = TDVPEngine(psi0, H)
for step = 1 : 50
    tdvpsweep!(engine, -0.5; nsite = 2, maxdim = 128, cutoff = 1e-12)
end
energy = getenergy(engine)
```

As in DMRG, states can be projected out, and the evolution then converges to the lowest state
orthogonal to them:

```julia
engine = TDVPEngine(psi0, H, [psi_gs]; weight = 10.0)
```

## Evolving with a time-dependent Hamiltonian

[`updateH!`](@ref updateH!(engine::TDVPEngine{<:ProjEnv}, H::T) where T <: Union{MPO, Vector{MPO}, CouplingModel})
replaces the Hamiltonian of the engine. For $H(t)$, replace it before every step by its value
at the middle of the step:

```julia
# hamiltonian(t): a function that returns the MPO of H(t)
engine = TDVPEngine(psi0, hamiltonian(0.0))
for step = 1 : 100
    t = (step - 0.5) * dt
    updateH!(engine, hamiltonian(t))
    tdvpsweep!(engine, -im * dt; nsite = 2, maxdim = 128, cutoff = 1e-12)
end
```

This is accurate as long as $H(t)$ changes little during one step; a Hamiltonian that changes
fast needs a smaller time step.

## Measuring local expectation values

[`measure`](@ref measure(::Type{T}, psi::MPS, opstr::String; kwargs...) where T <: Union{ComplexF64, Float64})
returns the expectation values of an operator on every site or on some sites:

```julia
sz = measure(psi, "Sz")                             # every site, complex numbers
sz = measure(Float64, psi, "Sz")                    # every site, real part
sz = measure(Float64, psi, "Sz"; sites = 1 : 10)    # sites 1 to 10
sz5 = measure(Float64, psi, "Sz", 5)                # site 5
```

With `Float64`, the real part is returned, and a warning is printed if the imaginary part is
not negligible.

## Measuring correlation functions

The correlations $\langle S^z_1 S^z_j\rangle$ and $\langle S^+_1 S^-_j\rangle$ for all $j > 1$:

```julia
czz = zeros(N)
cpm = zeros(ComplexF64, N)
for j = 2 : N
    czz[j] = measure(Float64, psi, ["Sz" => 1, "Sz" => j])
    cpm[j] = measure(psi, ["S+" => 1, "S-" => j])
end
```

A term can contain any number of operators. Operators on the same site are multiplied in the
given order. For fermionic operators, the Jordan-Wigner strings are added; see
[Fermions](tutorial_fermions.md).

## Computing the entanglement

The von Neumann entropy, with [`entanglement_entropy`](@ref entanglement_entropy(::MPS, ::Int)), of one bond
(bond `b` lies between the sites `b` and `b + 1`), of every bond, or of some bonds:

```julia
S = entanglement_entropy(psi, N ÷ 2)
S_all = entanglement_entropy(psi)
S_some = entanglement_entropy(psi; bonds = [10, 20, 30])
```

The entanglement spectrum of a bond, with [`bond_spectrum`](@ref bond_spectrum(::MPS, ::Int)),
i.e., the eigenvalues of the reduced density matrix of the sites `1 : b`, either all together or
grouped by the QN of these sites:

```julia
spec = bond_spectrum(psi, N ÷ 2)

spec_qn = bond_spectrum(psi, N ÷ 2; by_charge = true)
for (qn, lambdas) in spec_qn
    # lambdas: the eigenvalues in the sector qn
end
```

## Saving a calculation to a file

A [`StateEnvs`](@ref) or a [`TDVPEngine`](@ref) keeps the state together with its environments.
It can be saved with the `Serialization` standard library, and the calculation continued later
with the same versions of Julia and of the packages (files written by `serialize` are not
portable across versions):

```julia
using Serialization

sysenv = StateEnvs(psi0, H)
dmrg!(sysenv, params, 2)
serialize("sysenv.jls", sysenv)

# later
sysenv = deserialize("sysenv.jls")
dmrg!(sysenv, params, 2)
```
