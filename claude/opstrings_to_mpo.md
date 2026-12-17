# Task: replace the OpStrings → MPO construction

Read `CLAUDE.md` first (coding style is mandatory). This note is self-contained.

## Goal

Rewrite `ITensorMPS.MPO(os::OpStrings, sites; ...)` in `src/base/opstringsmpo.jl`. The
current version is very basic: it builds one MPO per term and compresses their sums with
a very large number of SVDs. The author wants it replaced by a proper construction that
builds the MPO directly from the list of terms.

## How it works now

1. Clean the terms: `removeIdsZeros` → `bosonize` → `mergeterms` → `removeIdsZeros`.
2. Write every term as its own bond-dimension-1 MPO over **all** `N` sites.
3. `_chunksum_mpoterms`: direct-sum 12 (`chunksize`) of them, sweep left and right with a
   two-site SVD on every bond, then repeat recursively on the results.

Step 1 is fine and should be kept. Steps 2 and 3 are the problem:

- **Slow.** Roughly $2N$ SVDs per group of 12 terms: $O(N^2)$ SVDs for nearest-neighbour
  and $O(N^3)$ for all-to-all two-body models.
- **Drops weak couplings**, but this is acceptable. The default `cutoff = 1e-15` acts on
  squared singular values, so couplings below about $4\times10^{-8}$ relative vanish. OpSum
  does the same below about $3\times10^{-8}$ (per QN sector).
- **Not a controlled truncation.** In the first sweep the rest of the chain is not in
  canonical form, so local singular values are not the true weights.
- **Destroys structure.** The SVD mixes channels, so the natural sparse, triangular form
  of a Hamiltonian MPO is lost.

### Measurements

S=1/2, terms $S^zS^z + \frac{1}{2}(S^+S^- + \mathrm{h.c.})$; "long range" is $1/r^3$ between
all pairs. Julia 1.11, `-O1`, ITensorMPS 0.3.18. Times in seconds (single runs).

| Model | N | Terms | OpStrings: time, χ | OpSum: time, χ |
|---|---|---|---|---|
| Nearest neighbour, dense | 16 | 45 | 0.11, 5 | 0.003, 5 |
| | 32 | 93 | 0.39, 5 | 0.006, 5 |
| | 64 | 189 | 1.46, 5 | 0.011, 5 |
| Long range, dense | 16 | 360 | 0.87, 21 | 0.031, 20 |
| | 24 | 828 | 3.02, 22 | 0.086, 22 |
| Nearest neighbour, QN | 16 | 45 | 0.35, 5 | 0.007, 5 |

The results agree with OpSum (relative difference $\lesssim 10^{-13}$); speed is the issue.

**Accuracy needed:** the author is fine with losing couplings below $10^{-7}$ relative to
the strongest one. The main reason for the rewrite is speed and a cleaner construction.

## Suggested design

Treat the MPO as a finite-state machine. At each bond, every term splits into a left
string and a right string, giving a sparse coefficient matrix
$\gamma_{ab}$ (left string $a$, right string $b$). The bond states come from factorising
$\gamma$, which is small, and never from decomposing MPO tensors.

**Stage 1, exact.** Build bond states symbolically with a minimum vertex cover
of the bipartite graph of $\gamma$ (Ren et al.). No SVD, no numerical error, weak
couplings kept, sparse tensors.

**Stage 2, optional compression.** Vertex cover ignores the values of $\gamma$, so it
misses low-rank structure. Exponentially decaying interactions have rank 1 per channel,
and for the $1/r^3$ model at N = 24 vertex cover should give χ ≈ 38 instead of 22. Offer
a rank-revealing factorisation of $\gamma$ (pivoted QR or SVD, per QN sector): at most one
small factorisation per bond and sector.

Simpler fallback for stage 1: merge identical left/right strings and parallel rows or
columns ("deparallelisation", Hubig et al.). Easier, but not always minimal.

### What `bosonize` already gives you

After step 1 each term has at most one entry per site, sorted by site, and the
Jordan-Wigner `"F"` operators are **already explicit**, including on the sites in between.
Same-site products are strings such as `"Cdag * F"`. So every gap is just `"Id"`, and no
fermion logic is needed in the new code (unlike OpSum's version).

## Requirements

- Dense and QN-conserving sites. Cache `op(name, site)` and its flux. All terms must have
  the same total flux; give a clear error otherwise.
- Real MPO when all coefficients and operators are real. `OpStrings()` always stores
  `ComplexF64`, so use `coefficient(term)`, which drops a zero imaginary part.
- Correct for: one-site terms, constant terms (`"Id" => n`, kept by `removeIds`),
  multi-site terms, terms with gaps, `N = 1`, and sites no term touches.
- Keep the existing errors for empty input and out-of-range sites. The site check must stay
  before `bosonize`, which indexes into `sites`.
- Tag links `"Link,l=n"` as ITensorMPS does (decided by the author), instead of the current
  `"OpLink,l=n"`. This includes MPOs with a single term, which now get a plain `"OpLink"`
  from `_add_oplinks!`. The `CouplingModel` constructors convert `"Link"` to `"OpLink"`
  themselves.
- Must work in `StateEnvs`, `CouplingModel(mpos...)` and `CouplingModel(os, mpo)`.
- Consider ITensorMPS's `splitblocks` option for QN block sparsity.

## Before changing the tag: `updateH!(...; recalcEnv = false)`

The author decided to phase out this option: it keeps the old environments when $H$ changes,
but saves only about 1% of a TDVP sweep. In the new MPS design it prints a warning and
everything is recalculated. So the link basis of the new MPO does **not** have to be stable
when couplings change.

**Check that this is done in `src/mps/state_envs.jl` before switching to `"Link"` tags.** If
`recalcEnv = false` still keeps old environments, an MPO from `OpStrings` now crashes, but
with `"Link"` tags it runs and gives wrong dynamics without any error (infidelity
$2.5\times10^{-2}$ instead of $3\times10^{-12}$ in a 6-site test), because its link basis
changes with the couplings.

## Related code: `CouplingModel`

`_chunksum_cm_terms` in `src/base/couplingmodel.jl` is nearly the same SVD routine,
applied to terms with identical support. Write the new builder so it could also work on a
short list of positions and replace that routine later. Do this as a separate step, and
ask first: the TTN code depends on it.

### Second use of the compression: stack terms in the matrix-vector product

`_contract` in `src/mps/projcouplingmodel.jl` contracts every group of terms (tensors with
the same id) with the state separately, so long-range models are slow. A prototype stacked
all groups of two tensors that sit at the same two places (left environment, first site,
second site, right environment) by a direct sum over `"OpLink"`, and compressed that link
with one SVD per pair of places. Time for one $H\psi$ at the middle bond (dense S=1/2,
N = 20, $\chi = 60$, 4 BLAS threads):

| Model | `CouplingModel` now | stacked | MPO |
|---|---|---|---|
| $1/r^2$, all pairs | 73 ms (120 groups) | 8.5 ms (8 groups) | 10 ms |
| Nearest neighbour | 1.9 ms (5 groups) | 2.0 ms (5 groups) | 1.5 ms |

- The result is the same to $10^{-15}$. The cost of the stacking itself was not measured; it
  must be done once per position, not in every product.
- Tested only for dense tensors and groups of two tensors. QN tensors and groups of three or
  four tensors (multi-site terms) are still to be done.
- The same could be done when the environments are built, and in the TTN code, which only
  accepts `CouplingModel`. The gain there was not measured.
- It needs the same "compress the shared link of a list of operator pairs" step as the MPO
  construction, so write that step as one reusable helper.

## Ask the author before coding

1. Stage 2: on or off by default, and with what cutoff? Since $10^{-7}$ relative accuracy is
   enough, having it on by default is also acceptable.
2. `chunksize` and `svd_alg` lose their meaning. Remove them, or accept and ignore them
   for compatibility?
3. Is replacing `_chunksum_cm_terms` in scope?

## Testing

Keep each run under 1 minute; QN code can spend most of that compiling, so use small
sizes and separate scripts.

- Compare with OpSum: `norm(A - B) / norm(B)`, and with the exact operator for N ≤ 6.
- Cases: spin-1/2 and spin-1, dense and QN, fermions (`"Electron"`, long-range hopping,
  pair terms), complex coefficients, 3- and 4-site terms, constants, random coefficients.
- A coupling of relative strength $10^{-6}$ next to couplings of order 1 must be kept.
- χ equals OpSum's for nearest-neighbour models; with stage 2 on, also for long range.
- Time comparable to OpSum for the table above.
- DMRG energy equals that from an OpSum MPO.
- TDVP with a time-dependent field, using `updateH!` at every step, must agree with exact
  evolution.

Benchmark model:

```julia
for i = 1 : N-1, j = i+1 : N
    c = 1.0 / (j-i)^3
    add!(os, c, "Sz" => i, "Sz" => j)
    add!(os, c/2, "S+" => i, "S-" => j)
    add!(os, c/2, "S-" => i, "S+" => j)
end
```

## References

- Ren, Li, Jiang, Shuai, bipartite graph / vertex cover: [arXiv:2006.02056](https://arxiv.org/abs/2006.02056).
  Follow-up with symbolic Gaussian elimination: [arXiv:2502.18630](https://arxiv.org/abs/2502.18630).
- Hubig, McCulloch, Schollwöck, deparallelisation and delinearisation, PRB 95, 035129:
  [arXiv:1611.02498](https://arxiv.org/abs/1611.02498).
- Chan et al., MPOs and Hamiltonian compression, JCP 145, 014102:
  [arXiv:1605.02611](https://arxiv.org/abs/1605.02611).
- Parker, Cao, Zaletel, canonical form and compression of local MPOs, PRB 102, 035147:
  [arXiv:1909.06341](https://arxiv.org/abs/1909.06341).
- [ITensorMPOConstruction.jl](https://github.com/ITensor/ITensorMPOConstruction.jl): has
  both a sparse-QR and a vertex-cover algorithm for OpSum. Method in
  [arXiv:2506.07441](https://arxiv.org/abs/2506.07441). Good to study; do not add it as a
  dependency without asking.
- ITensorMPS source, `src/opsum_to_mpo/`: `svdMPO` and `qn_svdMPO` use one SVD of $\gamma$
  per bond (and QN sector). Credit any code adapted from it.
