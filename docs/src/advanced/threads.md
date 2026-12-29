# Threads and global settings

How TenNetLib.jl uses Julia threads, how to use its threaded loops in your own code, and the
numerical threshold below which numbers are treated as zero.

## Threads over terms

The terms of a `CouplingModel` and the MPOs of a vector of MPOs can be applied in parallel over
Julia threads. This is off by default, and is switched on with
[`using_threaded_loop`](@ref):

```julia
using_threaded_loop(true)
```

Julia must be started with several threads, for example with `julia -t 8`. Inside the
threaded loops, the threading of BLAS, of Strided.jl and of block-sparse contractions is
switched off, so that the different kinds of threads do not compete. It is restored after the
loop.

With a single `MPO`, `LFTNO` or `BTTNO`, there are no terms to distribute. The work is in a few
large contractions, which are parallelized by BLAS and, with QNs, by the block-sparse threading
of ITensors:

```julia
ITensors.enable_threaded_blocksparse()
```

## Threaded loops in your own code

The macro [`@threaded_loop`](@ref) runs a `for` loop in parallel when `using_threaded_loop()`
is `true`, and serially otherwise. Like the built-in loops, it switches the other kinds of
threading off. Results written to separate entries of an array need no protection. Results
added to one shared variable must be added under a lock (see the docstring of
`@threaded_loop`). For example, the energies of the `states` found in [Finding excited
states](../howto/mps.md#Finding-excited-states), computed in parallel:

```julia
Es = zeros(length(states))
@threaded_loop for k = 1 : length(states)
    Es[k] = real(inner(states[k]', H, states[k]))
end
```

## The numerical threshold

[`Float64_threshold`](@ref) is the value below which numbers are treated as zero. It is the
default `cutoff` of most truncations, and coefficients of `OpStrings` below it are dropped.
The default tolerance of the local eigensolver, `solver_tol` of `eig_solver`, is 1000 times
the threshold (see [Solvers](solvers.md)). It is $10^{-15}$ by default, and can be changed
for the whole session:

```julia
Float64_threshold(1e-14)
```
