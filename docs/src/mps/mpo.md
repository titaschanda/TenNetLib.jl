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

The construction (one SVD of the coefficient matrix on each bond), and the meaning of `cutoff`
and `maxdim`, are explained in [How operators are built](../concepts/operators.md). The same
construction on a loop-free graph builds the [`LFTNO`](@ref) and the [`BTTNO`](@ref).

```@docs
ITensorMPS.MPO(os::OpStrings{T1}, sites::Vector{Index{T2}}; cutoff::Float64 = Float64_threshold(), maxdim::Int = typemax(Int)) where {T1 <: Number, T2}
```
