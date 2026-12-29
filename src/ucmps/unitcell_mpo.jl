#################################################################################
#
# Infinite MPO of one unit cell, built from `OpStrings`, compressed as `MPO(::OpStrings,
# sites)` (`src/base/lftnoperator.jl`, svdMPO of ITensorMPS).
#
# Each bond carries the channels: identity (no term started yet), complete (a term has been
# completed to the left), and the channels of the terms that cross the bond. For these, the
# coefficient matrix of the bond has one row per distinct left part of a crossing term and one
# column per distinct right part (both with their sites counted from the bond, so the matrix is
# the same in every cell). Its SVD, per QN block and truncated with `cutoff` and `maxdim`,
# gives the channels (`_compress_operator_link!`). The parts carry the weights of the singular
# vectors (conjugated where they enter a site, as they are where they leave it). The
# coefficient of a term is applied on its last site. The identity and the complete channels
# are never mixed with the others. The links are tagged as those of the state
# (`"Link,c=n,l=i"`), with their own ids; the tensor right of a bond holds the link with the
# arrow `Out`.
#
#################################################################################

"""
    struct UnitCellMPO{I <: Index}
        W::CellVector
        sites::Vector{I}
        idpos::Vector{Int}
        cpos::Vector{Int}
        maxrange::Int
    end

An infinite MPO with a unit cell of `L` sites, made from `OpStrings` by
`UnitCellMPO(os, sites)`.

 - `W::CellVector`: The tensors of the cell. `H.W[n]`, for any integer `n`, gives the tensor
   of site `n` of the infinite chain.
 - `sites::Vector{I}`: The site indices of cell 1.
 - `idpos::Vector{Int}`, `cpos::Vector{Int}`: Positions of the identity channel and of the
   channel of the completed terms on the link right of each site.
 - `maxrange::Int`: The largest number of sites spanned by one term.
"""
struct UnitCellMPO{I <: Index}
    W::CellVector
    sites::Vector{I}
    idpos::Vector{Int}
    cpos::Vector{Int}
    maxrange::Int
end

Base.length(H::UnitCellMPO) = length(H.sites)

#################################################################################

"""
    function ITensorMPS.siteinds(H::UnitCellMPO)

Returns a copy of the site indices of the cell of `H`: those of cell 1, with the cell tag
`"c=1"`.

#### Arguments:
 - `H::UnitCellMPO`: The MPO.

#### Return values:
 - `::Vector{<:Index}`: The site indices of the cell.
"""
ITensorMPS.siteinds(H::UnitCellMPO) = copy(H.sites)

#################################################################################

"""
    function ITensorMPS.linkdims(H::UnitCellMPO)

Returns the bond dimensions of the cell of the infinite MPO `H`. Element `i` is the
dimension of the bond right of site `i`, and the last one is the bond between two cells.

#### Arguments:
 - `H::UnitCellMPO`: The MPO.

#### Return values:
 - `::Vector{Int}`: The dimension of the bond right of each site of the cell.
"""
ITensorMPS.linkdims(H::UnitCellMPO)::Vector{Int} =
    [dim(_shared_ind("linkdims", H.W[ii], H.W[ii + 1])) for ii = 1 : length(H)]

#################################################################################

function Base.show(io::IO, H::UnitCellMPO)
    print(io, "UnitCellMPO with $(length(H)) sites per cell, bond dimensions ", linkdims(H))
end

#################################################################################

"""
    function UnitCellMPO(os::OpStrings{T}, sites::Vector{I};
                         cutoff::Float64 = Float64_threshold(),
                         maxdim::Int = typemax(Int)) where {T <: Number, I <: Index}

Returns the infinite MPO of the sum over all cells of the terms of `os`, as
[`MPO(os, sites)`](@ref ITensorMPS.MPO(::OpStrings{Float64}, ::Vector{Index{Int}})) does
for a finite chain.

List each term of `os` once, with its leftmost site in the cell (`1 ≤ site ≤ L`). Sites
`> L` belong to the next cells, so a term can reach any distance. Fermionic operators get
their Jordan-Wigner strings, also across cells. With QNs, every term must have zero flux.
The MPO is not available with `ITensors.enable_auto_fermion()`.

Each bond carries three kinds of channels: the identity, one channel for the completed
terms, and one for each distinct part of a term that crosses the bond. As in
`MPO(os, sites)`, the channels of the parts are compressed by one SVD of their coefficient
matrix per bond and symmetry sector, truncated over all the sectors of the bond together.

#### Arguments:
 - `os::OpStrings{T}`: The terms.
 - `sites::Vector{I}`: The site indices of the cell, from `unitcell_siteinds`.

#### Named arguments and their default values:
 - `cutoff::Float64 = Float64_threshold()`: Relative cutoff of the SVD of the coefficient
   matrix of each bond. The smallest singular values ``\\sigma_k`` are discarded as long as
   ``\\sum_{\\mathrm{discarded}} \\sigma_k^2 \\le \\mathrm{cutoff} \\sum_k \\sigma_k^2``.
   Singular values up to ``n \\epsilon \\sigma_{\\max}`` are discarded in any case, even
   with `cutoff = 0`. Here ``n`` is the number of singular values of the bond,
   ``\\sigma_{\\max}`` the largest of them, and ``\\epsilon`` = `Float64_threshold()`.
 - `maxdim::Int = typemax(Int)`: Maximum number of singular values kept on each bond. The
   identity channel and the channel of the completed terms come in addition.

#### Example:
    L = 2
    sites = siteinds("S=1/2", L; conserve_qns = true)
    sites = unitcell_siteinds(sites)

    os = OpStrings()
    for j = 1 : L
        os += 1.0, "Sz" => j, "Sz" => j + 1
        os += 0.5, "S+" => j, "S-" => j + 1
        os += 0.5, "S-" => j, "S+" => j + 1
    end

    H = UnitCellMPO(os, sites)
"""
function UnitCellMPO(os::OpStrings{T},
                     sites::Vector{I};
                     cutoff::Float64 = Float64_threshold(),
                     maxdim::Int = typemax(Int)
                     )::UnitCellMPO{I} where {T <: Number, I <: Index}
    fname = "UnitCellMPO"
    L = length(sites)
    _check_cellsites(fname, sites)
    ITensors.using_auto_fermion() &&
        error("`$fname()`: Not available with `ITensors.enable_auto_fermion()` !!")
    hasqn = hasqns(sites[1])

    # Terms, with the Jordan-Wigner strings (on the sites of the chain, taken modulo `L`) and
    # one operator per site
    for term in removeIdsZeros(os)
        (1 <= minsite(term) <= L) ||
            error("`$fname()`: Every term must start in the cell (sites 1 to $L): $term !!")
    end
    terms = _prepare_terms(fname, os, term -> I[sites[mod1(n, L)] for n = 1 : maxsite(term)])
    maxrange = maximum(t -> maxsite(t) - minsite(t) + 1, terms)

    # Operator matrices and fluxes, by name and site of the cell, with the identity of every
    # site
    opmatrices, opfluxes, ElT = _operator_matrices(terms, n -> sites[mod1(n, L)], hasqn;
                                                   key = x -> x.first => mod1(x.second, L),
                                                   extra = ["Id" => ii for ii = 1 : L])

    # Parts with their sites counted from a bond; flux of a part
    relpart(ops, b, left) =
        Pair{String, Int}[name => n - b for (name, n) in ops if (n <= b) == left]
    partflux(part::_OpProduct, b::Int) =
        hasqn ? sum(x -> opfluxes[x.first => mod1(x.second + b, L)], part; init = QN()) :
                nothing
    for term in terms
        tf = partflux(operators(term), 0)
        (isnothing(tf) || _iszero_qn(tf)) ||
            error("`$fname()`: The term $term has a non-zero flux $tf !!")
    end

    # Coefficient matrix of every bond of the cell, then its compression
    ind0 = hasqn ? Index(QN() => 1) : Index(1)
    links = [_OperatorLink{ElT}(ind0) for _ = 1 : L]
    for term in terms
        ops = operators(term)
        j1, jk = ops[begin].second, ops[end].second
        for b = j1 : jk - 1
            link = links[mod1(b, L)]
            left = relpart(ops, b, true)
            ia = _addpart!(link, left, partflux(left, b))
            ib = _addoutpart!(link, relpart(ops, b, false))
            link.coeffs[(ia, ib)] = get(link.coeffs, (ia, ib), zero(ElT)) +
                                    ElT(coefficient(term))
        end
    end
    for ii = 1 : L
        _compress_operator_link!(links[ii], ElT, hasqn ? QN() : nothing, "Link,c=1,l=$ii",
                                 cutoff, maxdim)
    end

    # Site tensors
    unitvec(d::Int, k::Int) = (v = zeros(ElT, d); v[k] = one(ElT); v)
    function weights(link, part::_OpProduct, conjugate::Bool)::Union{Nothing, Vector{ElT}}
        positions, w = link.weights[link.parts[part]]
        isempty(positions) && return nothing
        f = zeros(ElT, dim(link.ind))
        f[positions] = conjugate ? conj.(w) : w
        return f
    end
    W = Vector{ITensor}(undef, L)
    for ii = 1 : L
        s = sites[ii]
        d = dim(s)
        lk, rk = links[mod1(ii - 1, L)], links[ii]
        Dl, Dr = dim(lk.ind), dim(rk.ind)
        A = zeros(ElT, d * d, Dl, Dr)
        opvec(name::String) = vec(Matrix{ElT}(opmatrices[name => ii]))
        idl = unitvec(Dl, lk.idpos)

        # Identity before and after a term
        _add_outer!(A, [opvec("Id"), idl, unitvec(Dr, rk.idpos)], one(ElT))
        _add_outer!(A, [opvec("Id"), unitvec(Dl, lk.cpos), unitvec(Dr, rk.cpos)], one(ElT))

        # The left parts of the bond right of the site: their operator on the site, and the
        # left part they continue (the identity channel if they start on the site)
        for (part, _) in rk.parts
            fout = weights(rk, part, false)
            isnothing(fout) && continue
            pos = findfirst(x -> x.second == 0, part)
            name = isnothing(pos) ? "Id" : part[pos].first
            prev = Pair{String, Int}[x.first => x.second + 1 for x in part if x.second < 0]
            fin = isempty(prev) ? idl : weights(lk, prev, true)
            isnothing(fin) && continue
            _add_outer!(A, [opvec(name), fin, fout], one(ElT))
        end

        # Terms that end on the site (in any cell), with their coefficient
        for term in terms
            ops = operators(term)
            jk = ops[end].second
            mod1(jk, L) == ii || continue
            prev = relpart(ops[begin : end - 1], jk - 1, true)
            fin = isempty(prev) ? idl : weights(lk, prev, true)
            isnothing(fin) && continue
            _add_outer!(A, [opvec(ops[end].first), fin, unitvec(Dr, rk.cpos)],
                        ElT(coefficient(term)))
        end

        wl = ii == 1 ? _translate_cell(lk.ind, -1) : lk.ind
        W[ii] = ITensor(reshape(A, d, d, Dl, Dr), prime(s), dag(s), wl, dag(rk.ind))
    end

    idpos = [links[ii].idpos for ii = 1 : L]
    cpos = [links[ii].cpos for ii = 1 : L]
    return UnitCellMPO(CellVector(W), copy(sites), idpos, cpos, maxrange)
end

#################################################################################
