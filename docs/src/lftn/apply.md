# Applying gates and operators

As for an `MPS` in ITensors, `apply` (the same function as `product`) applies a gate, a
list of gates, or an operator to a loop-free tensor network, and returns the result as a new
network with the same structure.

## Gates

A gate is an `ITensor` with the indices `s'` and `s` of the sites it acts on, made e.g. by
`op`. Its sites can be on any nodes of the network. The gate is split into one small tensor on
each node of the smallest subtree that holds its sites, as an `MPO` is made from a gate, and
only that subtree changes. For sites on one node, this is as cheap as a two-site update of an
`MPS`.

```julia
sites = siteinds("S=1/2", 16; conserve_qns = true)
psi = random_bttn(sites; linkdims = 16, qn = QN("Sz", 0))

# A gate on two sites far apart
phi = apply(op("CX", sites, 2, 15), psi; maxdim = 32)

# A gate that changes the QN sector: phi is in the sector Sz = 1
phi = apply(op("S+", sites, 7), psi)
```

```@docs
ITensors.product(o::ITensor, psi::AbstractLFTN)
```

## Operators

An `LFTNO` or a `BTTNO` with the structure of the network is applied node by node, from the
leaves to the root.

```julia
os = OpStrings()
for ii = 1 : 15, jj = ii + 1 : 16
    os += 1.0 / (jj - ii)^2, "Sz" => ii, "Sz" => jj
end
H = BTTNO(os, psi)
phi = apply(H, psi; maxdim = 64, cutoff = 1e-12)
inner(psi, phi) ≈ inner(psi, H, psi) # true
```

With `alg = "zipup"` (the default), each node is truncated as soon as it is multiplied; this
is cheap but less accurate when the bonds are cut much below the product of the bond
dimensions of `psi` and `H`. With `alg = "naive"`, the product is formed exactly and then
truncated; this is the most accurate, but costs much more memory for dense tensors.

```@docs
ITensors.product(H::AbstractLFTNO, psi::AbstractLFTN)
```
