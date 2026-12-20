# Tasks with MPS

Each section shows one task.

!!! info "Assumes"
    The Heisenberg chain of the [DMRG tutorial](../tutorials/dmrg.md): `N`, the number of
    sites; `sites`, the site indices; `H`, the Hamiltonian as an `MPO`; `psi0`, an initial
    MPS; `params`, a `DMRGParams`; `psi`, a converged ground state.

## Finding excited states

The $k$-th excited state is the ground state of $H + w \sum_{i<k} |\psi_i\rangle\langle\psi_i|$,
where $|\psi_i\rangle$ are the $k$ states below it and the `weight` $w$ must be larger than
$E_k - E_0$. The four lowest states, starting from the ground state:

```julia
energy_0, psi_0 = dmrg2(psi0, H, params)
Es = [energy_0]
states = [psi_0]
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

```julia
sz = measure(psi, "Sz")                             # every site, complex numbers
sz = measure(Float64, psi, "Sz")                    # every site, real part
sz = measure(Float64, psi, "Sz"; sites = 1 : 10)    # sites 1 to 10
sz5 = measure(Float64, psi, "Sz", 5)                # site 5
```

With `Float64`, a warning is printed if an imaginary part is not zero.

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

## Measuring operators that do not conserve the QNs

An operator such as $S^x$ changes $S^z$ by $\pm 1$, so it cannot be defined on QN-conserving
sites. It can still be measured when it is given as an `ITensor` on the sites without QNs:

```julia
s = removeqns.(sites)
sx = measure(psi, op("Sx", s[5]))                         # <Sx_5>
cxx = measure(psi, [op("Sx", s[5]), op("Sx", s[12])])     # <Sx_5 Sx_12>
```

## Computing the entanglement

The von Neumann entropy of the bond between sites `b` and `b + 1`, of every bond, or of some
bonds:

```julia
S = entropy(psi, N ÷ 2)
S_all = entropy(psi)
S_some = entropy(psi; bonds = [10, 20, 30])
```

The entanglement spectrum of a bond, i.e., the eigenvalues of the reduced density matrix of
the sites `1 : b`, either all together or grouped by the QN of these sites:

```julia
spec = bond_spectrum(psi, N ÷ 2)

spec_qn = bond_spectrum(psi, N ÷ 2; by_charge = true)
for (qn, lambdas) in spec_qn
    # lambdas: the eigenvalues in the sector qn
end
```

## Saving and continuing a calculation

A `StateEnvs` or a `TDVPEngine` keeps the state together with its environments. It can be saved
with the `Serialization` standard library, and the calculation continued later with the same
versions of Julia and of the packages (files written by `serialize` are not portable across
versions):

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
by `DMRGParams`. Two-site sweeps written by hand, with the bond dimension raised from sweep to
sweep:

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
