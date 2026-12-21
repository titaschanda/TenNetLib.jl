# Tasks with MPS

Short recipes for an MPS: excited and highest states, measurements, the entanglement, saving a
calculation, and sweeps written by hand. Each section shows one task.

!!! info "Assumes"
    The chain of the tutorial [DMRG with MPS](../tutorials/dmrg.md): `N`, the number of sites;
    `sites`, the site indices; `H`, the Hamiltonian as an `MPO`; `psi0`, an initial MPS;
    `params`, a `DMRGParams`; `psi`, a converged ground state.

## Finding excited states

The $k$-th excited state is the ground state of $H + w \sum_{i<k} |\psi_i\rangle\langle\psi_i|$,
where $|\psi_i\rangle$ are the $k$ states below it and the `weight` $w$ must be larger than
$E_k - E_0$. The four lowest states, starting from the ground state:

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
[Fermions](../tutorials/fermions.md).

## Computing the entanglement

The von Neumann entropy, with
[`entropy`](@ref TenNetLib.entropy(::MPS, ::Int)), of one bond (bond `b` lies between the sites
`b` and `b + 1`), of every bond, or of some bonds:

```julia
S = entropy(psi, N ÷ 2)
S_all = entropy(psi)
S_some = entropy(psi; bonds = [10, 20, 30])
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

## Saving and continuing a calculation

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

## Writing sweeps by hand

`dmrg2` and `dmrg!` run the sweeps by themselves, with the bond dimension of each stage set
by `DMRGParams`. Two-site sweeps written by hand with
[`update_position!`](@ref update_position!(::StateEnvs{<:ProjEnv}, ::Any, ::Int, ::Int, ::String)),
with the bond dimension raised from sweep to sweep:

```julia
sysenv = StateEnvs(psi0, H)
for sweep = 1 : 10
    chi = min(16 * sweep, 128)

    # from left to right
    for j = 1 : N - 1
        update_position!(sysenv, eig_solver, j, 2, "left"; maxdim = chi, cutoff = 1e-12)
    end

    # from right to left
    for j = N - 1 : -1 : 1
        update_position!(sysenv, eig_solver, j, 2, "right"; maxdim = chi, cutoff = 1e-12)
    end
end
```

The positions can be updated in any order. If the orthogonality center is somewhere else,
`update_position!` moves it first.
