
#################################################################################

function _entropy(p::Vector{Float64})::Float64

    norm = sum(p)
    # Even for a normalized state, the weights add up to 1 only up to the rounding errors of
    # the canonical form, which grow with their number; never more than 1e-10
    if abs(norm - 1.0) > min(1e-10, 10 * length(p) * Float64_threshold())
        @warn "`entanglement_entropy()`: The state does not have unit norm; the " *
              "eigenvalues are normalized."
        p /= norm
    end

    S::Float64 = 0.0
    for a in p
        if a > 0.0
            S += -a * log(a)
        end
    end
    return S
end

#################################################################################

function _check_bond(fname::String, psi::MPS, bond::Int)::Nothing
    if bond < 1 || bond >= length(psi)
        error("`$fname()`: Bond $bond is outside of the bonds `1 : $(length(psi) - 1)` !!")
    end
    return nothing
end

#################################################################################

function _bond_spectrum(psi::MPS, bond::Int,
                        fname::String = "bond_spectrum")::Vector{Float64}

    _check_bond(fname, psi, bond)

    orthogonalize!(psi, bond)
    inds = uniqueinds(psi[bond], psi[bond+1])
    _, _, _, spec = svd(psi[bond], inds)

    return spec.eigs
end

#################################################################################

function _bond_spectrum_by_charge(psi::MPS, bond::Int)::Vector{Pair{QN, Vector{Float64}}}

    _check_bond("bond_spectrum", psi, bond)

    orthogonalize!(psi, bond)
    inds = uniqueinds(psi[bond], psi[bond+1])
    _, S, _, _, u, _ = svd(psi[bond], inds)

    if !hasqns(u)
        error("`bond_spectrum()`: `by_charge` cannot be `true` for QN non-conserving MPS !!")
    end
    return _spectrum_by_charge(S, u)
end

#################################################################################

# The squared singular values `S` of an SVD, grouped by the QN of the left half of the
# system. That QN is the QN of each block of `u`, the index between `U` and `S`. Used for an
# MPS and for a unit-cell MPS.
function _spectrum_by_charge(S::ITensor, u::Index)::Vector{Pair{QN, Vector{Float64}}}
    ret::Vector{Pair{QN, Vector{Float64}}} = []
    for b in nzblocks(S)
        qnu = first(space(u)[b[1]])
        qn = dir(u) == ITensors.Out ? qnu : QN() - qnu
        push!(ret, qn => diag(S[b]).^2)
    end
    return ret
end


#################################################################################

"""
    function entanglement_entropy(psi::MPS, bond::Int)

Returns the von Neumann entropy ``S = -\\sum_k \\lambda_k \\ln \\lambda_k`` of the MPS `psi`
at `bond`, the bond between the sites `bond` and `bond + 1`. The ``\\lambda_k`` are the
eigenvalues of the reduced density matrix, and the logarithm is natural. If `psi` is not
normalized, the eigenvalues are normalized, with a warning. Moves the orthogonality center
of `psi` to `bond`.

#### Example:
    # the middle bond
    S = entanglement_entropy(psi, N ÷ 2)
"""
function entanglement_entropy(psi::MPS, bond::Int)::Float64
    eigs = _bond_spectrum(psi, bond, "entanglement_entropy")
    return _entropy(eigs)
end

#################################################################################

"""
    function entanglement_entropy(psi::MPS; bonds::Union{Nothing, Vector{Int}} = nothing)

Returns the von Neumann entropies of the MPS `psi` at all the bonds, or at the given
`bonds`, e.g., `bonds = [1, 2, 3]`. Each entropy is as in
[`entanglement_entropy(psi, bond)`](@ref entanglement_entropy(::MPS, ::Int)).
Moves the orthogonality center of `psi`.

#### Return values:
 - `::Vector{Float64}`: The entropy at each bond.

#### Example:
    S = entanglement_entropy(psi)
    S123 = entanglement_entropy(psi; bonds = [1, 2, 3])
"""
function entanglement_entropy(psi::MPS;
                              bonds::Union{Nothing, Vector{Int}} = nothing)::Vector{Float64}
    N = length(psi)
    bonds_to_evaluate = isnothing(bonds) ? collect(1:N-1) : bonds
    return map(bond -> entanglement_entropy(psi, bond), bonds_to_evaluate)
end

#################################################################################

"""
    function bond_spectrum(psi::MPS, bond::Int; by_charge = false)

Returns the eigenvalues ``\\lambda_k`` of the reduced density matrix of the MPS `psi` cut at
`bond`, the bond between the sites `bond` and `bond + 1`. Moves the orthogonality center of
`psi` to `bond`.

With `by_charge = false`, the eigenvalues are returned as a `Vector{Float64}`. With
`by_charge = true`, they are grouped by symmetry sector, as a
`Vector{Pair{QN, Vector{Float64}}}`: each pair holds the total QN of the sites `1 : bond`
and the eigenvalues of that sector. `by_charge = true` needs an MPS with QNs.

#### Example:
    lambdas = bond_spectrum(psi, N ÷ 2)

    # grouped by the QN of the sites 1 : N ÷ 2 (an MPS with QNs)
    spectra = bond_spectrum(psi, N ÷ 2; by_charge = true)
"""
function bond_spectrum(psi::MPS, bond::Int; by_charge = false)
    if by_charge == false
        return _bond_spectrum(psi, bond)
    else
        return _bond_spectrum_by_charge(psi, bond)
    end
end

#################################################################################

"""
    function bond_spectrum(psi::MPS; bonds::Union{Nothing, Vector{Int}} = nothing,
                           by_charge::Bool = false)

Returns the spectra of the reduced density matrices of the MPS `psi` cut at all the bonds,
or at the given `bonds`, e.g., `bonds = [1, 2, 3]`. The result is a vector with one entry per
bond, each as returned by
[`bond_spectrum(psi, bond; by_charge)`](@ref bond_spectrum(::MPS, ::Int)).
Moves the orthogonality center of `psi`.

#### Example:
    spectra = bond_spectrum(psi; bonds = [1, 2, 3])
"""
function bond_spectrum(psi::MPS; bonds::Union{Nothing, Vector{Int}} = nothing,
                       by_charge = false)
    N = length(psi)
    bonds_to_evaluate = isnothing(bonds) ? collect(1:N-1) : bonds
    return map(bond -> bond_spectrum(psi, bond; by_charge), bonds_to_evaluate)
end

#################################################################################

"""
    function measure(::Type{T} = ComplexF64, psi::MPS, opten::ITensor)

Returns the expectation value of the single-site operator `opten` in the MPS `psi`. The state
need not be normalized. Moves the orthogonality center of `psi` to the site of `opten`.

The value is a `ComplexF64`. With `T = Float64`, its real part is returned, with a warning
if the imaginary part is larger than `100 * Float64_threshold()`.

#### Example:
    o = op("Sz", sites[3])
    sz3 = measure(Float64, psi, o)
"""
function measure(::Type{T}, psi::MPS,
                 opten::ITensor)::T where T <: Union{ComplexF64, Float64}

    pos = findsite(psi, opten)
    pass = hasind(opten, siteind(psi, pos)) &&
        hasind(opten, siteind(psi, pos)') &&
        ndims(opten) == 2
    if !pass
        error("`measure()`: Error in operator tensors !!")
    end
    # Operators with QNs on a state without QNs, or the other way round: all without QNs
    removeqn = hasqns(opten) != hasqns(psi)

    conditional_removeqns(A) = removeqn && hasqns(A) ? removeqns(A) : A

    orthogonalize!(psi, pos)
    ket = conditional_removeqns(psi[pos])
    bra = dag(prime(ket; tags = "Site"))
    # Divided by the norm, so the state need not be normalized
    val = complex(scalar(bra * conditional_removeqns(opten) * ket)) / norm(psi[pos])^2

    if T <: Complex
        return val
    else
        if abs(imag(val)) > 100 * Float64_threshold()
            @warn "`measure(::Float64)`: Got complex number with |imaginary part| > " *
                  "$(100 * Float64_threshold())."
        end
        return real(val)
    end
end

measure(psi::MPS, opten::ITensor) = measure(ComplexF64, psi, opten)

#################################################################################

"""
    function measure(::Type{T} = ComplexF64, psi::MPS, opstr::String, pos::Int)

Returns the expectation value of the operator named `opstr` on the site `pos` of the MPS
`psi`. The state need not be normalized. Moves the orthogonality center of `psi` to `pos`.

The value is a `ComplexF64`. With `T = Float64`, its real part is returned, with a warning
if the imaginary part is larger than `100 * Float64_threshold()`.

#### Example:
    sz = measure(Float64, psi, "Sz", N ÷ 2)
"""
measure(::Type{T}, psi::MPS, opstr::String,
        pos::Int) where T <: Union{ComplexF64, Float64} =
            measure(T, psi, op(opstr, siteind(psi, pos)))

measure(psi::MPS, opstr::String, pos::Int) =
    measure(ComplexF64, psi, opstr, pos)

#################################################################################

"""
    function measure(::Type{T} = ComplexF64, psi::MPS, opstr::String;
                     sites = 1 : length(psi))

Returns the expectation values of the operator named `opstr` on every site of the MPS `psi`,
or on the given `sites`, e.g., `sites = [1, 2, 3]`. The state need not be normalized. Moves
the orthogonality center of `psi`.

The values are `ComplexF64`. With `T = Float64`, their real parts are returned, with a
warning if an imaginary part is larger than `100 * Float64_threshold()`.

#### Example:
    sz = measure(Float64, psi, "Sz")
    sz123 = measure(Float64, psi, "Sz"; sites = [1, 2, 3])
"""
function measure(::Type{T}, psi::MPS, opstr::String;
                 kwargs...) where T <: Union{ComplexF64, Float64}
    _check_known_options("measure", kwargs, (:sites,))
    N = length(psi)
    sites = get(kwargs, :sites, 1:N)
    return map(pos -> measure(T, psi, opstr, pos), sites)
end

measure(psi::MPS, opstr::String; kwargs...) =
    measure(ComplexF64, psi, opstr; kwargs...)

#################################################################################

"""
    function measure(::Type{T} = ComplexF64, psi::MPS, optens::Vector{ITensor})

Returns the expectation value ``\\langle\\psi|O_1 O_2 \\cdots|\\psi\\rangle`` of the product
of the single-site operators `optens` in the MPS `psi`. Operators on the same site are
multiplied in the given order. No Jordan-Wigner strings are added: for fermionic operators,
use the method with `oppairs`. The state need not be normalized. Moves the orthogonality
center of `psi`.

The value is a `ComplexF64`. With `T = Float64`, its real part is returned, with a warning
if the imaginary part is larger than `100 * Float64_threshold()`.

#### Example:
    o1 = op("Sz", sites[1])
    o7 = op("Sz", sites[7])
    zz = measure(Float64, psi, [o1, o7])
"""
function measure(::Type{T}, psi::MPS,
                 optens::Vector{ITensor})::T where T <: Union{ComplexF64, Float64}

    isempty(optens) && error("`measure()`: No operators are given !!")
    oppairs = Vector{Pair{ITensor, Int}}()
    removeqn = false
    for o in optens
        pos = findsite(psi, o)
        pass = hasind(o, siteind(psi, pos)) &&
            hasind(o, siteind(psi, pos)') &&
            ndims(o) == 2
        if !pass
            error("`measure()`: Error in operator tensors !!")
        end
        hasqns(o) != hasqns(psi) && (removeqn = true)
        push!(oppairs, o => pos)
    end
    conditional_removeqns(A) = removeqn && hasqns(A) ? removeqns(A) : A

    #************************************************************

    opdict = Dict{Int, ITensor}()
    for o in oppairs
        if !haskey(opdict, o.second)
            opdict[o.second] = conditional_removeqns(o.first)
        else
            opdict[o.second] = prime(opdict[o.second])
            opdict[o.second] *= conditional_removeqns(o.first)
            opdict[o.second] = mapprime(opdict[o.second], 2, 1)
        end
    end

    #************************************************************

    if length(opdict) == 1
        fkey = first(keys(opdict))
        return measure(T, psi, opdict[fkey])
    end

    #************************************************************

    minpos = minimum(keys(opdict))
    maxpos = maximum(keys(opdict))

    #************************************************************

    orthogonalize!(psi, minpos)
    ir = commonind(psi[minpos], psi[minpos+1])
    C = conditional_removeqns(psi[minpos])
    C *= conditional_removeqns(opdict[minpos])
    C *= conditional_removeqns(dag(prime(prime(psi[minpos], "Site"), ir)))
    for pos = minpos+1 : maxpos-1
        C *= conditional_removeqns(psi[pos])
        if haskey(opdict, pos)
            C *= conditional_removeqns(opdict[pos])
            C *= conditional_removeqns(dag(prime(psi[pos])))
        else
            C *= conditional_removeqns(dag(_prime_links(psi, pos)))
        end
    end
    jl = commonind(psi[maxpos], psi[maxpos-1])
    C *= conditional_removeqns(psi[maxpos])
    C *= conditional_removeqns(opdict[maxpos])
    C *= conditional_removeqns(dag(prime(prime(psi[maxpos], jl), "Site")))

    # Divided by the norm, so the state need not be normalized
    val = complex(scalar(C)) / norm(psi[minpos])^2

    if T <: Complex
        return val
    else
        if abs(imag(val)) > 100 * Float64_threshold()
            @warn "`measure(::Float64)`: Got complex number with |imaginary part| > " *
                  "$(100 * Float64_threshold())."
        end
        return real(val)
    end
end

measure(psi::MPS, optens::Vector{ITensor}) =
    measure(ComplexF64, psi, optens)

#################################################################################

"""
    function measure(::Type{T} = ComplexF64, psi::MPS,
                     oppairs::Vector{Pair{String, Int}};
                     isfermions::Bool = true)

Returns the expectation value of a product of operators in the MPS `psi`, e.g., a
correlation function. `oppairs` holds the operators as pairs of an operator name and a site:
for example, ``\\langle\\psi| O_i O_j O_k \\cdots |\\psi\\rangle`` is given by
`oppairs = ["O" => i, "O" => j, "O" => k, ...]`. With `isfermions = true` (the default),
the Jordan-Wigner strings of the fermionic operators are added. The state need not be
normalized. Moves the orthogonality center of `psi`.

The value is a `ComplexF64`. With `T = Float64`, its real part is returned, with a warning
if the imaginary part is larger than `100 * Float64_threshold()`.

#### Example:
    # spins 1/2 (sites "S=1/2")
    zz = measure(Float64, psi, ["Sz" => 1, "Sz" => 7])

    # electrons (sites "Electron"): the Jordan-Wigner strings are added
    hop = measure(psi, ["Cdagup" => 2, "Cup" => 9])
"""
function measure(::Type{T}, psi::MPS, oppairs::Vector{Pair{String, Int}};
                 isfermions::Bool = true)::T where T <: Union{ComplexF64, Float64}

    isempty(oppairs) && error("`measure()`: No operators are given !!")
    sites = siteinds(psi)
    if isfermions
        perm, oppairs = bosonize(oppairs, sites)
    end

    optens = ITensor[op(x.first, siteind(psi, x.second)) for x in oppairs]
    return isfermions ? perm * measure(T, psi, optens) : measure(T, psi, optens)
end

measure(psi::MPS, oppairs::Vector{Pair{String, Int}}; isfermions::Bool = true) =
    measure(ComplexF64, psi, oppairs; isfermions)

#################################################################################



