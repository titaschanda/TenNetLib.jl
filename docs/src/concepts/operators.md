# How operators are built

`MPO(os, sites)`, `LFTNO(os, psi)` and `BTTNO(os, psi)` turn `OpStrings` into a tensor network
operator with one algorithm: the chain of an MPO is the simplest loop-free graph. This page
explains the construction, and what `cutoff` and `maxdim` do.

## Cleaning up the terms

The terms are first cleaned up: `removeIdsZeros` (identities and zero terms are removed),
`bosonize` (fermionic operators get their Jordan-Wigner strings, see
[Fermions](../tutorials/fermions.md)), and `mergeterms` (identical terms are added). Each term
is then a coefficient $c$ times a product of one-site operators.

## Channels

One node is taken as the **root**: the first site for an `MPO`, the top node
`(numlayers, 1)` for a `BTTNO`, and the central node of the graph for an `LFTNO`. Every link then
has a side away from the root, and the index of the link carries the **channels**:
 - the identity on that side,
 - one complete term on that side, with its coefficient,
 - one channel for each distinct **part**, on that side, of the terms that cross the link,
   without coefficient.

The coefficient of a term is applied at the node where all its parts meet (for an MPO, its
first site), so terms that share a part share its channel. For example, the terms
$J_{ij} S^z_i S^z_j$ with $i < n < j$ cross the bond $n$ of an MPO with the parts $S^z_j$ on the
right: there are as many channels as distinct $j$, not as terms.

## Compression

On each link, the coefficients of the crossing terms form a matrix $M_{ab}$ between the parts
$a$ on the far side and the parts $b$ on the near side. It is decomposed by SVD,
$M = U S V^\dagger$, one block per symmetry sector, and the channels of the parts are replaced
by the columns of $U$: the node on the far side absorbs $U$, and the node on the near side
$U^\dagger$. The identity and complete channels are not touched, so they stay exact.

The singular values of all the blocks of a link are truncated together: the discarded ones
satisfy
```math
\sum \sigma^2_{\mathrm{discarded}} \le \mathrm{cutoff} \sum \sigma^2 ,
```
and at most `maxdim` are kept. Numerically zero singular values are always dropped, also with
`cutoff = 0.0`. The error of the energy from the compression is of the order of
$\sqrt{\mathrm{cutoff}}$ times the norm of the coefficients.

For smooth long-range interactions the singular values decay fast. For $1/r^2$ interactions on
16 sites, the singular values of the middle bond of the MPO, relative to the largest one, are
about $1, 9\times10^{-2}, 10^{-2}, 7\times10^{-4}, 3\times10^{-5}, 7\times10^{-7}, 10^{-8},
7\times10^{-11}$. Since the cutoff applies to $\sigma^2$, a cutoff of $10^{-10}$ discards the
singular values below about $10^{-5}$ times the largest one: here, the last three. On 32 sites:

```julia
using ITensors, ITensorMPS, TenNetLib
N = 32
sites = siteinds("S=1/2", N; conserve_qns = true)
os = OpStrings()
for i = 1 : N - 1, j = i + 1 : N
    os += 1.0 / (j - i)^2, "Sz" => i, "Sz" => j
    os += 0.5 / (j - i)^2, "S+" => i, "S-" => j
    os += 0.5 / (j - i)^2, "S-" => i, "S+" => j
end
maxlinkdim(MPO(os, sites; cutoff = 0.0)), maxlinkdim(MPO(os, sites)),
    maxlinkdim(MPO(os, sites; cutoff = 1e-10))
```

## Cost and conventions

The cost is one pass over the terms per link plus one small SVD per link and symmetry sector,
usually faster than `MPO(::OpSum, sites)` of ITensorMPS. The bond dimensions are those of
ITensorMPS, or smaller by one or two with QNs, where ITensorMPS truncates each sector
separately.

The links of an `MPO` are tagged `"Link,l=n"`, and site `n` holds the link to site `n + 1` with
an outgoing arrow, as in ITensorMPS. With QNs, all the terms must have the same flux, which sits
on the root tensor. An `LFTNO` or `BTTNO` must conserve the QNs (zero flux); its links are
tagged `"Link,n=ll_nn"`.
