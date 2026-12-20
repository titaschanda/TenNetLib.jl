
#################################################################################

function _entropy(p::Vector{Float64})::Float64

    norm = sum(p)
    if abs(norm - 1.0) > 100 * Float64_threshold()
        @warn string("WARNING !! `entropy()` :: Input state does not have unit norm !!",
                     "Normalizing the eigenvalues !!")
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

    ret::Vector{Pair{QN, Vector{Float64}}} = []
    for b in nzblocks(S)
        # QN of the left half of the system
        qnu = first(space(u)[b[1]])
        qn = dir(u) == ITensors.Out ? qnu : QN() - qnu
        push!(ret, qn => diag(S[b]).^2)
    end
    return ret
end


#################################################################################

"""
    function entropy(psi::MPS, bond::Int)

Computes the von Neumann entropy ``-\\sum_k \\lambda_k \\ln \\lambda_k`` (natural logarithm) of
the MPS `psi` at `bond`, where ``\\lambda_k`` are the eigenvalues of the reduced density matrix.
"""
function entropy(psi::MPS, bond::Int)::Float64
    eigs = _bond_spectrum(psi, bond, "entropy")
    return _entropy(eigs)
end

#################################################################################

"""
    function entropy(psi::MPS; bonds::Union{Nothing, Vector{Int}} = nothing)

Computes the von Neumann entropies (natural logarithm) of the MPS `psi` at all the bonds.

Optionally, for specific bonds, keyword argument `bonds` can be specified, e.g.,
`bonds = [1, 2, 3]`.
"""
function entropy(psi::MPS; bonds::Union{Nothing, Vector{Int}} = nothing)::Vector{Float64}
    N = length(psi)
    bonds_to_evaluate = isnothing(bonds) ? collect(1:N-1) : bonds
    return map(bond -> entropy(psi, bond), bonds_to_evaluate)
end

#################################################################################

"""
    function bond_spectrum(psi::MPS, bond::Int; by_charge = false)

Computes the eigenvalue spectrum ``\\{ \\lambda_k \\}`` of the reduced density matrix obtained by
cutting the MPS `psi` at the specified `bond`.

If `by_charge == false`, the function returns the full spectrum as a `Vector{Float64}`.

If `by_charge == true`, the spectrum is grouped into different QN sectors, and the result is
returned as a `Vector{Pair{QN, Vector{Float64}}}`, where each pair contains a QN label and its
associated eigenvalue spectrum. The QN label is the total QN of the left half of the system,
i.e., of the sites `1:bond`.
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

Computes the eigenvalue spectra ``\\{ \\lambda_k \\}`` of the reduced density matrices obtained by
cutting the MPS `psi` at all the bonds.

Optionally, for specific bonds, keyword argument `bonds` can be specified, e.g.,
`bonds = [1, 2, 3]`.


Returns a vector of spectra, one for each bond. The type depends on `by_charge`.

If `by_charge == false`, the function returns the full spectrum as a `Vector{Vector{Float64}}`.

If `by_charge == true`, the spectrum is grouped into different QN sectors, and the result is
returned as a `Vector{Vector{Pair{QN, Vector{Float64}}}}`, where each pair contains a QN label
and its associated eigenvalue spectrum. The QN label is the total QN of the left half of the
system, i.e., of the sites `1:bond`.
"""
function bond_spectrum(psi::MPS; bonds::Union{Nothing, Vector{Int}} = nothing, by_charge = false)
    N = length(psi)
    bonds_to_evaluate = isnothing(bonds) ? collect(1:N-1) : bonds
    return map(bond -> bond_spectrum(psi, bond; by_charge), bonds_to_evaluate)
end

#################################################################################

"""
    function measure(::Type{T} = ComplexF64, psi::MPS, opten::ITensor)

Returns (complex / real) local expectation value (`::ComplexF64` / `::Float64`)
of a given MPS `psi::MPS`. The operator `opten::ITensor` must be single-site operator.

For `T = Float64`, a warning is printed if the expectation value is complex.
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
    removeqn = !hasqns(opten) && hasqns(psi) ? true : false

    conditional_removeqns(A) = removeqn && hasqns(A) ? removeqns(A) : A

    orthogonalize!(psi, pos)
    ket = conditional_removeqns(psi[pos])
    bra = dag(prime(ket; tags = "Site"))
    # Divided by the norm, so the state need not be normalized
    val = complex(scalar(bra * opten * ket)) / norm(psi[pos])^2

    if T <: Complex
        return val
    else
        if abs(imag(val)) > 100 * Float64_threshold()
            @warn "`measure(::Float64)`: Got complex number with |imaginary part| > $(100 * Float64_threshold()) !!"
        end
        return real(val)
    end
end

measure(psi::MPS, opten::ITensor) = measure(ComplexF64, psi, opten)

#################################################################################

"""
    function measure(::Type{T} = ComplexF64, psi::MPS, opstr::String, pos::Int)

Returns (complex / real) local expectation value (`::ComplexF64` / `::Float64`) of a
given MPS `psi::MPS` for a given operator name (`opstr::String`) and a site index (`pos::Int`).

For `T = Float64`, a warning is printed if the expectation value is complex.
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

Returns (complex / real) local expectation values (`::Vector{ComplexF64}` / `::Vector{Float64}`)
of a given MPS `psi::MPS` for a given operator name (`opstr::String`) at all the sites.

Optionally, for specific sites, keyword argument `sites` can be specified, e.g.,
`sites = [1, 2, 3]`.

For `T = Float64`, a warning is printed if the expectation value is complex.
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

Returns (complex / real) multi-site expectation value (`::ComplexF64` / `::Float64`)
of a given MPS `psi::MPS` for a given vector of single-site operators
(`optens::Vector{ITensor}`), i.e., ``\\langle\\psi|O_1 O_2 \\cdots|\\psi\\rangle``. Operators on the
same site are multiplied in the given order. No Jordan-Wigner strings are added: for
fermionic operators, use the method with `oppairs`.

For `T = Float64`, a warning is printed if the expectation value is complex.
"""
function measure(::Type{T}, psi::MPS,
                 optens::Vector{ITensor})::T where T <: Union{ComplexF64, Float64}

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
        !hasqns(o) && hasqns(psi) && (removeqn = true)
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
            @warn "`measure(::Float64)`: Got complex number with |imaginary part| > $(100 * Float64_threshold()) !!"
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

Returns (complex / real) multi-site expectation value (`::ComplexF64` / `::Float64`) of
a given MPS `psi::MPS`. `oppairs::Vector{Pair{String, Int}}` contains pairs of operator
names (`String`) and site locations (`Int`).
For example, ``\\langle\\psi| O_i O_j O_k \\cdots |\\psi\\rangle`` is given by
`oppairs = ["O" => i, "O" => j, "O" => k, ...]`.

Fermionic JW strings are added automatically for fermionic operators if `isfermions::Bool = true` (default).

For `T = Float64`, a warning is printed if the expectation value is complex.

#### Example:
    measure(psi, ["Sz" => 1, "Sz" => 7])
    measure(psi, ["Cdagup" => 2, "Cup" => 9])            # Jordan-Wigner strings added
    measure(Float64, psi, ["Cdagup" => 2, "Cup" => 9])   # real part
"""
function measure(::Type{T}, psi::MPS, oppairs::Vector{Pair{String, Int}};
                 isfermions::Bool = true)::T where T <: Union{ComplexF64, Float64}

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



