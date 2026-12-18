# `MPO` from `OpStrings`

`MPO(os, sites)` builds an `MPO` from `OpStrings`, in the same way as `MPO(::OpSum, sites)` of
ITensorMPS. The result can be used anywhere an `MPO` from ITensorMPS can.

```julia
N = 32
sites = siteinds("S=1/2", N; conserve_qns = true)
os = OpStrings()
for ii = 1 : N - 1, jj = ii + 1 : N
    os += 1.0 / (jj - ii)^2, "Sz" => ii, "Sz" => jj
    os += 0.5 / (jj - ii)^2, "S+" => ii, "S-" => jj
    os += 0.5 / (jj - ii)^2, "S-" => ii, "S+" => jj
end
H = MPO(os, sites)
```

## Construction

The terms are first cleaned up: `removeIdsZeros`, then `bosonize` (fermionic operators become
operators with Jordan-Wigner strings), then `mergeterms`. Each term is then a coefficient times
a product of one-site operators.

Bond `n` (between sites `n` and `n + 1`) carries the channels:
 - the identity on the sites `n + 1, ..., N`,
 - one complete term on the sites `n + 1, ..., N`, with its coefficient,
 - one channel for each distinct part, on the sites `n + 1, ..., N`, of the terms that cross
   the bond, without coefficient.

The coefficient of a term is applied on its first site, so terms that share a part share its
channel. On each bond, the coefficient matrix ``M_{ab}`` between the parts ``a`` on the right
and the parts ``b`` on the left is decomposed by SVD, ``M = U S V^\dagger``, one block per QN
sector. The channels of the parts are replaced by the columns of ``U``: the site on the right
of the bond absorbs ``U`` and the site on the left ``U^\dagger``. The identity and complete
channels are not touched, so they stay exact. The singular values of all the blocks of a bond
are truncated together: the discarded ones satisfy
``\sum \sigma^2_{\mathrm{discarded}} \le \mathrm{cutoff} \sum \sigma^2``, and at most `maxdim`
are kept. Numerically zero singular values are always dropped, also with `cutoff = 0.0`.

The cost is one pass over the terms per bond plus one small SVD per bond and QN sector. The
bond dimensions are those of ITensorMPS, or smaller by one or two with QNs, where ITensorMPS
truncates each sector separately.

The links are tagged `"Link,l=n"`, and site `n` holds the link to site `n + 1` with an
outgoing arrow, as in ITensorMPS. With QNs, all terms must have the same flux, which sits on the
first tensor.

The same construction, on any loop-free graph instead of a chain, builds the [`LFTNO`](@ref)
and the [`BTTNO`](@ref).

```@docs
ITensorMPS.MPO(os::OpStrings{T1}, sites::Vector{Index{T2}}; cutoff::Float64 = Float64_threshold(), maxdim::Int = typemax(Int)) where {T1 <: Number, T2}
```
