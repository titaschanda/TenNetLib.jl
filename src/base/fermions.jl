
#################################################################################

function _parity_sign(P::Vector{Int})::Int
    L = length(P)
    s = +1
    for ii = 1 : L, jj = ii + 1 : L
        (P[jj] != P[ii]) && (s *= sign(P[jj] - P[ii]))
    end
    return s
end

#################################################################################

"""
    function bosonize(oppair::Vector{Pair{String, Int}},
                      sites::Vector{Index{T}}) where T

Returns the operators of `oppair` with the Jordan-Wigner strings `"F"` added between the
fermionic operators, together with the sign of their reordering. The operators are sorted by
site, and those on the same site are joined into one product, such as `"Cdagup * F"`.
Raises an error for an odd number of fermionic operators.

#### Arguments:
 - `oppair::Vector{Pair{String, Int}}`: The operators, as pairs of an operator name and a
   site.
 - `sites::Vector{Index{T}}`: The site indices of the whole system.

#### Return values:
 - `::Int`: The sign, `+1` or `-1`, of the permutation that orders the fermionic operators
   by site.
 - `::Vector{Pair{String, Int}}`: The operators with the Jordan-Wigner strings, one product
   per site, ordered by site.

#### Example:
    sites = siteinds("Electron", 6)
    phase, ops = bosonize(["Cup" => 5, "Cdagup" => 2], sites)
"""
function bosonize(oppair::Vector{Pair{String, Int}},
                  sites::Vector{Index{T}}
                  )::Tuple{Int, Vector{Pair{String, Int}}} where T

    oppair = copy(oppair)
    parity_pos = Vector{Int}()
    for pp in oppair
        if has_fermion_string(pp.first, sites[pp.second])
            push!(parity_pos, pp.second)
        end
    end

    #************************************************************

    fsize = length(parity_pos)

    if fsize % 2 != 0
        error("`bosonize()`: Cannot handle odd number of fermionic ops !!")
    end

    numperm = _parity_sign(parity_pos)

    #************************************************************

    if fsize != 0
        sort!(oppair, by = x -> x.second)
        minpos = oppair[begin].second
        maxpos = oppair[end].second
        oppairNew = Vector{Pair{String, Int}}()
        fermion_on_left = false
        for ii = minpos : maxpos
            oppos = findall(x -> x.second == ii, oppair)
            if length(oppos) == 0 && fermion_on_left
                push!(oppairNew, "F" => ii)
            elseif length(oppos) != 0
                for pos in oppos
                    isfermi = has_fermion_string(oppair[pos].first, sites[oppair[pos].second])
                    isfermi && (fermion_on_left = !fermion_on_left)
                    push!(oppairNew, oppair[pos].first => ii)
                end
                fermion_on_left && push!(oppairNew, "F" => ii)
            end
        end
    else
        oppairNew = oppair
    end

    #************************************************************

    merged_dict = Dict{Int, String}()

    for (value, key) in oppairNew
        if haskey(merged_dict, key)
            merged_dict[key] = string(merged_dict[key], " * ", value)
        else
            merged_dict[key] = value
        end
    end

    oppairNew =
        Pair{String, Int}[value => key for (key, value) in merged_dict]
    sort!(oppairNew, by = x -> x.second)

    #************************************************************

    return numperm, oppairNew
end

#################################################################################
