# Performance and threading

## Threads

The terms of a `CouplingModel`, of a `Vector{MPO}` and of the penalty states can be applied in
parallel over Julia threads. This is off by default, and switched on with

```julia
using TenNetLib
using_threaded_loop(true)
```

Julia must be started with several threads, e.g., `julia -t 8`. Inside the threaded loops,
BLAS, Strided and block-sparse threading are switched off, so that the threads do not compete;
they are restored afterwards. For an `MPO` or an `LFTNO`, the work is in a few large
contractions instead, which use BLAS threads and, with QNs, the block-sparse threading of
ITensors (`ITensors.enable_threaded_blocksparse()`).

The macro `@threaded_loop` gives the same behavior to any loop:

```julia
@threaded_loop for ii = 1 : 10
    # work
end
```

## Choosing the form of the Hamiltonian

The form of the Hamiltonian sets the cost of every local update; see
[Hamiltonians and operators](../tutorials/hamiltonians.md#Which-one-should-I-use?). In short: an
`MPO` for MPS, a `BTTNO` or `LFTNO` for long-range interactions on trees, and a
`CouplingModel` for few terms or user-defined terms.

## Numerical threshold

`Float64_threshold()` (default $10^{-15}$) is the threshold below which numbers are treated as
zero, e.g., the default `cutoff` and the coefficients of `OpStrings`. It can be changed with
`Float64_threshold(1e-14)`.
