
#################################################################################

function _entropy(p::Vector{Float64})::Float64

    norm = sum(p)
    if abs(norm - 1.0) > 100 * Float64_threshold()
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

# The squared singular values `S` of an SVD grouped by the QN of the left half of the system:
# the QN of each block of `u`, the index between `U` and `S` (an MPS and a unit-cell MPS)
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

Computes the von Neumann entropy ``-\\sum_k \\lambda_k \\ln \\lambda_k`` (natural logarithm)
of the MPS `psi` at `bond`, where ``\\lambda_k`` are the eigenvalues of the reduced density
matrix.
"""
function entanglement_entropy(psi::MPS, bond::Int)::Float64
    eigs = _bond_spectrum(psi, bond, "entanglement_entropy")
    return _entropy(eigs)
end

#################################################################################

"""
    function entanglement_entropy(psi::MPS; bonds::Union{Nothing, Vector{Int}} = nothing)

Computes the von Neumann entropies (natural logarithm) of the MPS `psi` at all the bonds,
or at the bonds `bonds`, e.g., `bonds = [1, 2, 3]`.

#### Return values:
 - `::Vector{Float64}`: The entropy at each bond.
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

Computes the eigenvalue spectrum ``\\{ \\lambda_k \\}`` of the reduced density matrix
obtained by cutting the MPS `psi` at the specified `bond`.

If `by_charge == false`, the function returns the full spectrum as a `Vector{Float64}`.

If `by_charge == true`, the spectrum is grouped into different symmetry sectors, and the
result is returned as a `Vector{Pair{QN, Vector{Float64}}}`, where each pair contains a QN
label and its associated eigenvalue spectrum. The QN label is the total QN of the left half
of the system, i.e., of the sites `1:bond`.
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

Computes the eigenvalue spectra ``\\{ \\lambda_k \\}`` of the reduced density matrices
obtained by cutting the MPS `psi` at all the bonds, or at the bonds `bonds`, e.g.,
`bonds = [1, 2, 3]`.

Returns a vector of spectra, one for each bond. The type depends on `by_charge`.

If `by_charge == false`, the function returns the full spectrum as a `Vector{Vector{Float64}}`.

If `by_charge == true`, the spectrum is grouped into different symmetry sectors, and the
result is returned as a `Vector{Vector{Pair{QN, Vector{Float64}}}}`, where each pair
contains a QN label and its associated eigenvalue spectrum. The QN label is the total QN of
the left half of the system, i.e., of the sites `1:bond`.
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

Returns the expectation value of the single-site operator `opten` in the MPS `psi`, as a
`ComplexF64`, or as a `Float64` if `T = Float64`.

With `T = Float64`, the real part is returned, with a warning if the imaginary part is larger
than `100 * Float64_threshold()`.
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
`psi`, as a `ComplexF64`, or as a `Float64` if `T = Float64`.

With `T = Float64`, the real part is returned, with a warning if the imaginary part is larger
than `100 * Float64_threshold()`.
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
or on the sites `sites`, e.g., `sites = [1, 2, 3]`, as a `Vector{ComplexF64}`, or as a
`Vector{Float64}` if `T = Float64`.

With `T = Float64`, the real part is returned, with a warning if the imaginary part is larger
than `100 * Float64_threshold()`.
"""
function measure(::Type{T}, psi::MPS, opstr::String;
                 kwargs...) where T <: Union{ComplexF64, Float64}
    N = length(psi)
    sites = get(kwargs, :sites, 1:N)
    return map(pos -> measure(T, psi, opstr, pos), sites)
end

measure(psi::MPS, opstr::String; kwargs...) =
    measure(ComplexF64, psi, opstr; kwargs...)

#################################################################################

"""
    function measure(::Type{T} = ComplexF64, psi::MPS, optens::Vector{ITensor})

Returns the expectation value ``\\langle\\psi|O_1 O_2 \\cdots|\\psi\\rangle`` of a product of
single-site operators `optens` in the MPS `psi`, as a `ComplexF64`, or as a `Float64` if
`T = Float64`. Operators on the
same site are multiplied in the given order. No Jordan-Wigner strings are added: for
fermionic operators, use the method with `oppairs`.

With `T = Float64`, the real part is returned, with a warning if the imaginary part is larger
than `100 * Float64_threshold()`.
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

Returns the expectation value of a product of operators in the MPS `psi`, as a
`ComplexF64`, or as a `Float64` if `T = Float64`. `oppairs` contains pairs of operator names
and sites.
For example, ``\\langle\\psi| O_i O_j O_k \\cdots |\\psi\\rangle`` is given by
`oppairs = ["O" => i, "O" => j, "O" => k, ...]`.

With `isfermions = true` (the default), the Jordan-Wigner strings of the fermionic operators
are added.

With `T = Float64`, the real part is returned, with a warning if the imaginary part is larger
than `100 * Float64_threshold()`.

#### Example:
    measure(psi, ["Sz" => 1, "Sz" => 7])
    measure(psi, ["Cdagup" => 2, "Cup" => 9])            # Jordan-Wigner strings added
    measure(Float64, psi, ["Cdagup" => 2, "Cup" => 9])   # real part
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



