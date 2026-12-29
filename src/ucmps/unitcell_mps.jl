#################################################################################
#
# Unit-cell (infinite) MPS.
#
# Every site and link index carries the tag `"c=n"` of its cell. The stored tensors are those
# of cell 1, and a copy of the cell is made by changing the cell tags. The link right of site
# `i` in cell `n` is tagged `"Link,c=n,l=i"`, so the left link of site 1 in cell 1 is tagged
# `"Link,c=0,l=L"`. Each bond has two links with different ids: one in the basis of the
# left-canonical tensors `AL`, one in the basis of the right-canonical tensors `AR`.
#
# Arrows (as ITensorMPS): the tensor to the left of a bond holds its link with the arrow `In`,
# the tensor to the right holds it `Out`. All tensors have zero flux. A cell with a non-zero
# charge is made neutral by `unitcell_siteinds`.
#
#################################################################################

# Defaults shared by the unit-cell code: the tolerance of the linear solves of the
# environments, the tolerance and iterations of the gauge fixing, the relative cutoff of the
# growth, the tolerance of the eigensolves of transfer matrices, and the Krylov space and
# iterations of KrylovKit in those solves
const _default_envs_tol = 1e-12
_default_gauge_tol() = 10 * Float64_threshold()
const _default_gauge_maxiter = 1000
const _default_expand_cutoff = 1e-6
const _transfer_tol = 1e-12
const _krylov_dim = 30
const _krylov_maxiter = 100

#################################################################################

# The tag of cell `n`
_celltag(n::Int)::String = "c=$n"

#################################################################################

# The cell of an index (its tag `"c=n"`), or `nothing`
function _cell(ind::Index)::Union{Nothing, Int}
    for tag in tags(ind)
        st = string(tag)
        startswith(st, "c=") && return parse(Int, st[3 : end])
    end
    return nothing
end

#################################################################################

# The index moved by `shift` cells (unchanged without a cell tag)
function _translate_cell(ind::Index, shift::Int)::Index
    cc = _cell(ind)
    (isnothing(cc) || shift == 0) && return ind
    return replacetags(ind, _celltag(cc), _celltag(cc + shift))
end

#################################################################################

# The tensor moved by `shift` cells: every index with a cell tag is moved
function _translate_cell(T::ITensor, shift::Int)::ITensor
    shift == 0 && return T
    is = inds(T)
    return replaceinds(T, is => map(x -> _translate_cell(x, shift), is))
end

#################################################################################

"""
    struct CellVector
        data::Vector{ITensor}
    end

The tensors of one unit cell of an infinite chain: of a `UnitCellMPS`, a `UnitCellMPO` or
their environments. The tensors are stored for cell 1, and `v[n]` gives the tensor of site
`n` of the chain for any integer `n`:
 - `v[n]` is the tensor of site `mod1(n, L)` moved to the cell `fld1(n, L)`: every cell tag
   `"c=k"` of its indices becomes `"c=m"`, with `m = k + fld1(n, L) - 1`. So `v[0]` is the
   last tensor of cell 0, and `v[L + 1]` the first tensor of cell 2.
 - `v[n] = T` stores `T`, moved back to cell 1.
 - `length(v)` is the number of sites `L` of the cell.

#### Example:
    # the tensors on both sides of the bond between the cells 0 and 1, contracted
    theta = psi.AL[0] * psi.AL[1]
"""
struct CellVector
    data::Vector{ITensor}
end

Base.length(v::CellVector) = length(v.data)
Base.eltype(::Type{CellVector}) = ITensor
Base.firstindex(v::CellVector) = 1
Base.lastindex(v::CellVector) = length(v.data)
Base.iterate(v::CellVector, state::Int = 1) =
    state > length(v.data) ? nothing : (v.data[state], state + 1)

Base.copy(v::CellVector) = CellVector(copy(v.data))

function Base.getindex(v::CellVector, n::Int)::ITensor
    L = length(v.data)
    return _translate_cell(v.data[mod1(n, L)], fld1(n, L) - 1)
end

function Base.setindex!(v::CellVector, T::ITensor, n::Int)::CellVector
    L = length(v.data)
    v.data[mod1(n, L)] = _translate_cell(T, 1 - fld1(n, L))
    return v
end

#################################################################################

# The only index shared by `A` and `B`; an error otherwise. Contracting two tensors that do
# not share the expected index would silently give their outer product.
function _shared_ind(fname::String, A::ITensor, B::ITensor)::Index
    cs = commoninds(A, B)
    length(cs) == 1 ||
        error("`$fname()`: Expected one shared index, found $(length(cs)) !!")
    return cs[1]
end

#################################################################################

# The index `ind` as `T` holds it (with the arrow it has in `T`)
function _held(T::ITensor, ind::Index)::Index
    pos = findfirst(x -> x == ind, inds(T))
    isnothing(pos) && error("`_held()`: The tensor does not have the index !!")
    return inds(T)[pos]
end

#################################################################################

# The link of bond `b` (right of site `b`) of the chain of tensors `V` (of a state or an MPO),
# as the tensor left of the bond holds it; the tensor right of it holds its `dag`
_bond_link(fname::String, V::CellVector, b::Int)::Index =
    _held(V[b], _shared_ind(fname, V[b], V[b + 1]))

# The reduced density matrix `C C'` of a bond on the link `l` of its bond tensor `C` (the
# other link contracted): a fixed point of the transfer matrix
_bond_rho(C::ITensor, l::Index)::ITensor = C * prime(dag(C), l)

# `X` without its part in the space of the left-canonical `AL`, `(1 - AL AL') X`, and without
# its part in the space of the right-canonical `AR`, `X (1 - AR' AR)`
_left_complement(AL::ITensor, X::ITensor)::ITensor = X - AL * (dag(AL) * X)
_right_complement(X::ITensor, AR::ITensor)::ITensor = X - (X * dag(AR)) * AR

#################################################################################

# A QN with all values zero
_iszero_qn(q::QN)::Bool = all(v -> ITensors.val(v) == 0, q)

#################################################################################

# Makes the tensor `Lt` left of a bond hold the link of the bond with the arrow `In` (the
# convention above). Decompositions choose the arrow of a new link themselves. If `Lt` holds
# it `Out`, the link is replaced by an index with the reversed arrow and negated QNs, by a
# contraction with a delta of zero flux. Without QNs, nothing is done.
function _arrow_left_in(Lt::ITensor, Rt::ITensor)::Tuple{ITensor, ITensor}
    q = _held(Lt, _shared_ind("_arrow_left_in", Lt, Rt))
    dir(q) == ITensors.Out || return Lt, Rt
    F = _arrow_flip(q)
    return Lt * F, Rt * dag(F)
end

# The delta of zero flux that replaces the link `q`, held `Out` by the tensor left of it, by a
# link with the reversed arrow and negated QNs (`T * F` on the left, `T * dag(F)` on the right)
function _arrow_flip(q::Index)::ITensor
    qflip = Index([(-qn) => dd for (qn, dd) in space(q)]; dir = ITensors.In, tags = tags(q))
    return delta(dag(q), qflip)
end

#################################################################################

# The positions of the elements of each symmetry sector of a link
function _sector_elements(i::Index)::Dict{QN, Vector{Int}}
    pos = Dict{QN, Vector{Int}}()
    offset = 0
    for (qn, dd) in space(i)
        append!(get!(pos, qn, Int[]), offset + 1 : offset + dd)
        offset += dd
    end
    return pos
end

#################################################################################

# Whether two links have the same symmetry sectors with the same dimensions (in any block
# order) and the same arrow. Without QNs, whether they have the same dimension.
function _same_sectors(a::Index, b::Index)::Bool
    dim(a) == dim(b) || return false
    hasqns(a) || return true
    dir(a) == dir(b) || return false
    pa, pb = _sector_elements(a), _sector_elements(b)
    return keys(pa) == keys(pb) && all(q -> length(pa[q]) == length(pb[q]), keys(pa))
end

#################################################################################

# The identity between two links with the same symmetry sectors and dimensions per sector, in
# any block order (decompositions may order the blocks differently). It is the tensor with the
# indices `dag(a)` and `b` that maps the k-th element of each sector of `a` to the k-th
# element of the same sector of `b`. `b` is given with the arrow that `a` has. Without QNs, it
# is the identity between equal dimensions.
function _index_identity(a::Index, b::Index)::ITensor
    fname = "_index_identity"
    _same_sectors(a, b) || error("`$fname()`: The links have different QN sectors !!")
    hasqns(a) || return denseblocks(delta(dag(a), b))
    pa, pb = _sector_elements(a), _sector_elements(b)
    T = ITensor(Float64, dag(a), b)
    for (qn, ja) in pa, (ia, ib) in zip(ja, pb[qn])
        T[dag(a) => ia, b => ib] = 1.0
    end
    return T
end

#################################################################################

# The tensor `T` with its index `old` replaced by `new` (same sectors, any block order), where
# `new` is given with the arrow that `T` has for `old`: a renaming if the spaces are the same,
# otherwise a contraction with `_index_identity`
function _relink(T::ITensor, old::Index, new::Index)::ITensor
    o = _held(T, old)
    space(o) == space(new) && return replaceinds(T, (o,) => (new,))
    return T * _index_identity(o, new)
end

#################################################################################

"""
    function unitcell_siteinds(sites::Vector{I}, charge::QN = QN()) where I <: Index

Returns the site indices of one unit cell of an infinite MPS: the given site indices with the
cell tag `"c=1"` added. Make the infinite MPS, its Hamiltonian and all the operators from the
returned indices. The operators keep their names (`"Sz"`, `"S+"`, ...).

With QNs, `charge` is the charge of one cell, e.g., the particle number and the magnetization
of the cell for a given filling. Every state made from these indices, e.g., by
`UnitCellMPS(sites, states)`, must have this charge in each cell. Otherwise, an error is
raised. The QN labels of the site indices are shifted so that every cell is neutral. Only
the labels change:
 - A QN without modulus: the labels of every site are lowered by `charge / L`. If `charge`
   is not divisible by `L`, they are multiplied by `L` and lowered by `charge`.
 - A QN modulo `m` (e.g., a parity): only the labels of site 1 are lowered by `charge`.

#### Arguments:
 - `sites::Vector{I}`: The site indices of one cell, as made by `siteinds`. Each must have
   at most three tags (a fourth, the cell tag, is added).
 - `charge::QN = QN()`: The charge of one cell, in the QNs of the site indices (e.g.,
   `QN(("Nf", 2, -1), ("Sz", 0))` for two electrons per cell of `"Electron"` sites). Without
   QNs it must be zero.

#### Return values:
 - `::Vector{I}`: The site indices of the cell.

#### Example:
    # two sites with Sz = 0 per cell
    sites = siteinds("S=1/2", 2; conserve_qns = true)
    sites = unitcell_siteinds(sites)

    # three sites with Sz = 1/2 per cell, which is QN("Sz", 1) in the units of ITensors
    sites = siteinds("S=1/2", 3; conserve_qns = true)
    charge = QN("Sz", 1)
    sites = unitcell_siteinds(sites, charge)
"""
function unitcell_siteinds(sites::Vector{I}, charge::QN = QN())::Vector{I} where I <: Index
    fname = "unitcell_siteinds"
    L = length(sites)
    for ii = 1 : L
        isnothing(_cell(sites[ii])) ||
            error("`$fname()`: Site $ii already has a cell tag !!")
        length(tags(sites[ii])) <= 3 ||
            error("`$fname()`: Site $ii has more than three tags; the cell tag needs one !!")
    end
    if !hasqns(sites[1])
        _iszero_qn(charge) ||
            error("`$fname()`: The sites have no QNs, but `charge` is $charge !!")
        return I[addtags(s, _celltag(1)) for s in sites]
    end

    # The names (with their moduli) of all the QNs of the sites; the charge must use them
    moduli = Dict{String, Int}()
    for s in sites, (qn, _) in space(s), v in qn
        ITensors.modulus(v) != 0 && (moduli[string(ITensors.name(v))] = ITensors.modulus(v))
    end
    for v in charge
        (ITensors.modulus(v) == 0 || ITensors.val(v) == 0) && continue
        name = string(ITensors.name(v))
        haskey(moduli, name) ||
            error("`$fname()`: The QN \"$name\" of `charge` is not a QN of the sites !!")
        moduli[name] == ITensors.modulus(v) ||
            error("`$fname()`: The QN \"$name\" of `charge` has the modulus " *
                  "$(ITensors.modulus(v)), the sites $(moduli[name]) (e.g. a fermion number " *
                  "needs `(\"$name\", n, $(moduli[name]))`) !!")
    end

    # Each value x of a QN becomes scale * x - shift (on site 1: - shift1). A QN without
    # modulus is spread over all the sites: shifted by charge / L, or x -> L x - charge if it
    # is not divisible. A QN modulo m (e.g., a parity) is put on site 1 only.
    scale = Dict{String, Int}()
    shift = Dict{String, Int}()
    shift1 = Dict{String, Int}()
    for (name, md) in moduli
        v = ITensors.val(charge, name)
        if abs(md) == 1
            divisible = mod(v, L) == 0
            scale[name] = divisible ? 1 : L
            shift[name] = divisible ? div(v, L) : v
            shift1[name] = shift[name]
        else
            scale[name] = 1
            shift[name] = 0
            shift1[name] = v
        end
    end

    function newqn(qn::QN, onsite1::Bool)::QN
        return QN([(name, scale[name] * ITensors.val(qn, name) -
                          (onsite1 ? shift1[name] : shift[name]), md)
                   for (name, md) in moduli]...)
    end
    return I[addtags(Index([newqn(qn, ii == 1) => dd for (qn, dd) in space(sites[ii])];
                           dir = dir(sites[ii]), tags = tags(sites[ii])),
                     _celltag(1)) for ii = 1 : L]
end

#################################################################################

"""
    function unitcell_siteinds(sites::Vector{I}, states::Vector) where I <: Index

Returns the site indices of one unit cell, as `unitcell_siteinds(sites, charge)` does, with
the charge of the product state `states` of one cell. `states` gives one state name or number
per site. Any product state of the cell with the same charge can then be used as an initial
state.

#### Example:
    sites = siteinds("Electron", 2; conserve_qns = true)
    sites = unitcell_siteinds(sites, ["Up", "Dn"])  # Nf = 2, Sz = 0 per cell
"""
function unitcell_siteinds(sites::Vector{I}, states::Vector)::Vector{I} where I <: Index
    length(states) == length(sites) ||
        error("`unitcell_siteinds()`: `states` must have one state per site !!")
    hasqns(sites[1]) || return unitcell_siteinds(sites)
    charge = QN()
    for ii = 1 : length(sites)
        charge += flux(state(sites[ii], states[ii]))
    end
    return unitcell_siteinds(sites, charge)
end

#################################################################################

# The site indices must be those of cell 1 (from `unitcell_siteinds`)
function _check_cellsites(fname::String, sites::Vector{<:Index})::Nothing
    for ii = 1 : length(sites)
        _cell(sites[ii]) == 1 ||
            error("`$fname()`: Site $ii has no cell tag `c=1`; make the site indices with " *
                  "`unitcell_siteinds` !!")
    end
    return nothing
end

#################################################################################
#################################################################################

"""
    struct UnitCellMPS{I <: Index}
        AL::CellVector
        AR::CellVector
        C::CellVector
        sites::Vector{I}
    end

An infinite MPS with a unit cell of `L` sites, in the mixed canonical form
``A_L^i C^i = C^{i-1} A_R^i`` for every site `i`.
 - `AL::CellVector`: The left-canonical tensors.
 - `AR::CellVector`: The right-canonical tensors.
 - `C::CellVector`: The bond tensors: `C[i]` is on the bond right of site `i`, and `C[L]` on
   the bond between two cells.
 - `sites::Vector{I}`: The site indices of cell 1 (from `unitcell_siteinds`).

The tensors are stored for cell 1: `psi.AL[n]`, for any integer `n`, gives the tensor of
site `n` of the infinite chain, in cell `fld1(n, L)` (see `CellVector`).

A state is usually made by `random_unitcell_mps`, by `UnitCellMPS(sites, states)` (a product
state) or by `UnitCellMPS(A, sites)` (from the tensors of a cell in any gauge). The
constructor below takes the tensors of the mixed canonical form:

    function UnitCellMPS(AL::CellVector, AR::CellVector, C::CellVector, sites::Vector{I};
                         check::Bool = true) where I <: Index

#### Named arguments and their default values:
 - `check::Bool = true`: Whether the structure is checked: the lengths, the cell tags of
   `sites`, the site index and the number of indices of each tensor, the links shared
   between neighbors, and zero flux. The mixed canonical form itself (`AL C = C AR`) is not
   checked (see `gauge_residual`).
"""
struct UnitCellMPS{I <: Index}
    AL::CellVector
    AR::CellVector
    C::CellVector
    sites::Vector{I}

    function UnitCellMPS(AL::CellVector, AR::CellVector, C::CellVector,
                         sites::Vector{I}; check::Bool = true) where I <: Index
        check && _check_unitcell("UnitCellMPS", AL, AR, C, sites)
        return new{I}(AL, AR, C, sites)
    end
end

#################################################################################

# The structure of a unit-cell MPS: the tensors of neighboring sites share exactly one link,
# `C[i]` shares one link with `AL[i]` and one with `AR[i+1]`, every tensor has zero flux.
function _check_unitcell(fname::String, AL::CellVector, AR::CellVector, C::CellVector,
                         sites::Vector{<:Index})::Nothing
    L = length(sites)
    (length(AL) == L && length(AR) == L && length(C) == L) ||
        error("`$fname()`: `AL`, `AR`, `C` and `sites` must have the same length !!")
    _check_cellsites(fname, sites)
    for ii = 1 : L
        (order(AL[ii]) == 3 && order(AR[ii]) == 3 && order(C[ii]) == 2) ||
            error("`$fname()`: Wrong number of indices at site $ii !!")
        (hasind(AL[ii], sites[ii]) && hasind(AR[ii], sites[ii])) ||
            error("`$fname()`: The tensors of site $ii do not have its site index !!")
        _shared_ind(fname, AL[ii], AL[ii + 1])
        _shared_ind(fname, AR[ii], AR[ii + 1])
        _shared_ind(fname, AL[ii], C[ii])
        _shared_ind(fname, C[ii], AR[ii + 1])
        for T in (AL[ii], AR[ii], C[ii])
            fl = flux(T)
            (isnothing(fl) || _iszero_qn(fl)) ||
                error("`$fname()`: A tensor of site $ii has a non-zero flux $fl !!")
        end
    end
    return nothing
end

#################################################################################

"""
    function UnitCellMPS(sites::Vector{I}, states::Vector) where I <: Index

Returns the product state given by `states` as a `UnitCellMPS` (bond dimension 1).

#### Arguments:
 - `sites::Vector{I}`: The site indices of the cell, from `unitcell_siteinds`.
 - `states::Vector`: The state of each site of the cell (names or numbers). It must have the
   charge per cell given to `unitcell_siteinds`.

#### Example:
    sites = siteinds("S=1/2", 2; conserve_qns = true)
    sites = unitcell_siteinds(sites)
    psi = UnitCellMPS(sites, ["Up", "Dn"])
"""
function UnitCellMPS(sites::Vector{I}, states::Vector)::UnitCellMPS{I} where I <: Index
    fname = "UnitCellMPS"
    L = length(sites)
    _check_cellsites(fname, sites)
    length(states) == L || error("`$fname()`: `states` must have one state per site !!")

    vecs = ITensor[state(sites[ii], states[ii]) for ii = 1 : L]

    # The link right of site i carries the charge of the sites up to i
    if hasqns(sites[1])
        q = QN()
        qs = QN[]
        for ii = 1 : L
            q += flux(vecs[ii])
            push!(qs, q)
        end
        _iszero_qn(q) ||
            error("`$fname()`: The product state does not have the charge per cell given to " *
                  "`unitcell_siteinds` (it differs by $q in the shifted QNs) !!")
        links = [Index(qs[ii] => 1; tags = "Link,c=1,l=$ii") for ii = 1 : L]
    else
        links = [Index(1; tags = "Link,c=1,l=$ii") for ii = 1 : L]
    end
    rlinks = sim.(links)

    AL = Vector{ITensor}(undef, L)
    AR = Vector{ITensor}(undef, L)
    C = Vector{ITensor}(undef, L)
    for ii = 1 : L
        lprev = ii == 1 ? _translate_cell(links[L], -1) : links[ii - 1]
        rprev = ii == 1 ? _translate_cell(rlinks[L], -1) : rlinks[ii - 1]
        AL[ii] = vecs[ii] * onehot(lprev => 1) * onehot(dag(links[ii]) => 1)
        AR[ii] = vecs[ii] * onehot(rprev => 1) * onehot(dag(rlinks[ii]) => 1)
        C[ii] = onehot(links[ii] => 1) * onehot(dag(rlinks[ii]) => 1)
    end
    return UnitCellMPS(CellVector(AL), CellVector(AR), CellVector(C), copy(sites))
end

#################################################################################

"""
    function UnitCellMPS(A::Vector{ITensor}, sites::Vector{I};
                         kwargs...) where I <: Index

Returns the infinite MPS of the cell tensors `A`, given in any gauge, in the mixed canonical
form. The state is that of the cell. Only its gauge changes.

The tensor `A[i]` has the site index `sites[i]` and the links of the bonds on both sides:
 - The link right of site `i` is tagged `"Link,c=1,l=i"`.
 - The left link of site 1 is the link right of site `L` moved to cell 0: its tag `"c=1"`
   is changed to `"c=0"`.
 - With QNs, the links may carry either arrow. They are brought to the convention: the
   tensor left of a bond holds its link `In`.

The mixed canonical form is found at full precision by the gauge fixing, as in
`mixed_gauge!`: the fixed points of the transfer matrix of the cell, found by QR and LQ
sweeps around it.

#### Arguments:
 - `A::Vector{ITensor}`: The tensors of the cell.
 - `sites::Vector{I}`: The site indices of the cell (from `unitcell_siteinds`).

#### Named arguments and their default values:
 - `gauge_tol::Float64 = 10 * Float64_threshold()` (`1e-14` by default): Tolerance of the
   gauge fixing: the change of ``C^\\dagger C``, or ``C C^\\dagger``, at the cell edge in
   one round of sweeps.
 - `gauge_maxiter::Int = 1000`: Maximum number of rounds.
 - `check_injective::Bool = true`: Whether to raise an error if the state is not injective
   (degenerate dominant eigenvalue of the transfer matrix).

#### Return values:
 - `::UnitCellMPS{I}`: The state in the mixed canonical form.

#### Example:
    sites = siteinds("S=1/2", 2)
    sites = unitcell_siteinds(sites)

    l = [Index(4; tags = "Link,c=1,l=\$ii") for ii = 1 : 2]
    l0 = replacetags(l[2], "c=1", "c=0")  # the link right of site 2, moved to cell 0

    A1 = random_itensor(l0, sites[1], l[1])
    A2 = random_itensor(l[1], sites[2], l[2])
    psi = UnitCellMPS([A1, A2], sites)
"""
function UnitCellMPS(A::Vector{ITensor}, sites::Vector{I};
                     kwargs...)::UnitCellMPS{I} where I <: Index
    fname = "UnitCellMPS"
    _check_known_options(fname, kwargs, _gauge_options)
    gauge_tol::Float64 = get(kwargs, :gauge_tol, _default_gauge_tol())
    gauge_maxiter::Int = get(kwargs, :gauge_maxiter, _default_gauge_maxiter)
    check_injective::Bool = get(kwargs, :check_injective, true)
    _check_cellsites(fname, sites)
    length(A) == length(sites) ||
        error("`$fname()`: `A` and `sites` must have the same length !!")
    L = length(A)
    for ii = 1 : L
        (order(A[ii]) == 3 && hasind(A[ii], sites[ii])) ||
            error("`$fname()`: `A[$ii]` must have the site index `sites[$ii]` and two " *
                  "links !!")
    end
    # The links with the arrows of the convention (the tensor left of a bond holds it `In`);
    # `B[ii + 1]` reads the tensor already updated (also at the cell edge, and for L = 1)
    B = CellVector(copy(A))
    for ii = 1 : L
        q = _bond_link(fname, B, ii)
        dir(q) == ITensors.Out || continue
        F = _arrow_flip(q)
        B[ii] = B[ii] * F
        B[ii + 1] = B[ii + 1] * dag(F)
    end
    return _mixed_gauge(fname, B, sites; tol = gauge_tol, maxiter = gauge_maxiter,
                        check_injective = check_injective)
end

#################################################################################

Base.length(psi::UnitCellMPS) = length(psi.sites)

Base.copy(psi::UnitCellMPS) = UnitCellMPS(copy(psi.AL), copy(psi.AR), copy(psi.C),
                                          copy(psi.sites); check = false)

#################################################################################

# The links of the right-canonical basis of `psi` replaced by those of `old` where they have
# the same symmetry sectors (in any block order, through `_relink`), so that the environments
# of `old` are good starting points of the linear solves
function _keep_link_ids(psi::UnitCellMPS, old::UnitCellMPS)::UnitCellMPS
    fname = "_keep_link_ids"
    L = length(psi)
    AR = [psi.AR[ii] for ii = 1 : L]
    C = [psi.C[ii] for ii = 1 : L]
    for ii = 1 : L
        rn = _held(psi.C[ii], _shared_ind(fname, psi.C[ii], psi.AR[ii + 1]))
        ro = _held(old.C[ii], _shared_ind(fname, old.C[ii], old.AR[ii + 1]))
        _same_sectors(rn, ro) || continue
        C[ii] = _relink(C[ii], rn, ro)
        AR[ii] = _relink(AR[ii], rn, ro)
        # the tensor right of the bond (for the cell edge: site 1, in cell 0) holds it `Out`
        jj, shift = ii == L ? (1, -1) : (ii + 1, 0)
        AR[jj] = _relink(AR[jj], _translate_cell(rn, shift), dag(_translate_cell(ro, shift)))
    end
    return UnitCellMPS(psi.AL, CellVector(AR), CellVector(C), psi.sites)
end

#################################################################################

"""
    function ITensorMPS.siteinds(psi::UnitCellMPS)

Returns a copy of the site indices of the cell of `psi`: those of cell 1, with the cell tag
`"c=1"`.

#### Arguments:
 - `psi::UnitCellMPS`: The state.

#### Return values:
 - `::Vector{<:Index}`: The site indices of the cell.
"""
ITensorMPS.siteinds(psi::UnitCellMPS) = copy(psi.sites)

#################################################################################

# The algorithms (VUMPS, iDMRG) need a cell of at least 2 sites
function _check_cell_size(fname::String, psi::UnitCellMPS)::Nothing
    length(psi) >= 2 || error("`$fname()`: The cell must have at least 2 sites !!")
    return nothing
end


#################################################################################

"""
    function ITensorMPS.linkdims(psi::UnitCellMPS)

Returns the bond dimensions of the cell of `psi`. Element `i` is the dimension of the bond
right of site `i`, and the last one is the bond between two cells.

#### Arguments:
 - `psi::UnitCellMPS`: The state.

#### Return values:
 - `::Vector{Int}`: The dimension of the bond right of each site of the cell.
"""
ITensorMPS.linkdims(psi::UnitCellMPS)::Vector{Int} =
    [dim(_shared_ind("linkdims", psi.AL[ii], psi.C[ii])) for ii = 1 : length(psi)]

#################################################################################

"""
    function ITensorMPS.maxlinkdim(psi::UnitCellMPS)

Returns the largest bond dimension of the cell of `psi` (see `linkdims`).

#### Arguments:
 - `psi::UnitCellMPS`: The state.

#### Return values:
 - `::Int`: The largest bond dimension.
"""
ITensorMPS.maxlinkdim(psi::UnitCellMPS)::Int = maximum(linkdims(psi))

#################################################################################

function Base.show(io::IO, psi::UnitCellMPS)
    print(io, "UnitCellMPS with $(length(psi)) sites per cell, bond dimensions ",
          linkdims(psi))
end

#################################################################################

"""
    function gauge_residual(psi::UnitCellMPS)

Returns the largest ``\\Vert A_L^i C^i - C^{i-1} A_R^i \\Vert`` over the sites of the cell:
how far `psi` is from the mixed canonical form. The norm of the state is
``\\Vert C^i \\Vert = 1``.

After a step that ends with a gauge fixing, the residual is zero up to the tolerance of that
gauge fixing. Such steps are, e.g., `mixed_gauge!`, `idmrg!`, a truncation that removed
states, and the parallel update of VUMPS. After the sequential update of VUMPS (the
default), the cell is consistent only to the accuracy of the iterations (see
`force_regauge` of `vumps!`).

#### Arguments:
 - `psi::UnitCellMPS`: The state.

#### Return values:
 - `::Float64`: The largest residual of the gauge condition.
"""
function gauge_residual(psi::UnitCellMPS)::Float64
    res = 0.0
    for ii = 1 : length(psi)
        res = max(res, norm(psi.AL[ii] * psi.C[ii] - psi.C[ii - 1] * psi.AR[ii]))
    end
    return res
end

#################################################################################
#################################################################################

# The gauge iterations below stop when one round, a QR or LQ sweep over the cell, no longer
# changes `C`. In the first round, the change is measured from the starting guess, so that a
# good guess stops after one sweep. From the second round, each round starts from the
# dominant eigenvector of the mixed transfer matrix. From an exact fixed point, one round
# changes nothing, so the change measures the distance from the fixed point. A slow power
# iteration, in contrast, changes little per round while still far from it (second eigenvalue
# of the transfer matrix close to the first). The state must be injective (a unique fixed
# point).

# The dominant eigenvector of the transfer map `f`, from `X0`, to a tolerance of the square of
# the change `err` of the last round, normalized
function _gauge_eigsolve(f, X0::ITensor, err::Float64)::ITensor
    tol = clamp(err^2, Float64_threshold(), 1e-4)
    _, vecs, _ = eigsolve(f, X0, 1, :LM; ishermitian = false, tol = tol,
                          krylovdim = _krylov_dim, maxiter = _krylov_maxiter)
    return _real_like(vecs[1], X0)
end

#################################################################################

# The eigenvector `v` of a transfer map, normalized. If the start `X0` is real, and so the map,
# `v` is made real. The dominant eigenvector of a real map (real eigenvalue) is real up to a
# phase e^{i theta}, which Arnoldi may return. The phase follows from
# sum_k v_k^2 = e^{2 i theta} sum_k |v_k|^2. This avoids complex arithmetic for real states.
function _real_like(v::ITensor, X0::ITensor)::ITensor
    if !(scalartype(X0) <: Complex) && scalartype(v) <: Complex
        v = real(v * exp(-im * angle(dot(conj(v), v)) / 2))
    end
    return v / norm(v)
end

#################################################################################

# The left-canonical tensors `AL` of the uniform MPS of the cell tensors `A`, with
# `C[i-1] A[i] = AL[i] C[i]`: positive QR iterated over the cell, never the square root of a
# transfer-matrix eigenvector. The new links change at every QR, so the convergence is
# measured by `C' C` on the link of `A` at the cell edge, which does not depend on them.
# The first guess of `C` is the identity. At the end, the left link of `AL[1]` (from the start
# of the last round) is joined to the final link at the cell edge (same sectors, any block
# order).
function _uniform_leftorth(A::CellVector; tol::Float64,
                           maxiter::Int)::Tuple{CellVector, Float64}
    fname = "_uniform_leftorth"
    L = length(A)
    a = Index[_shared_ind(fname, A[ii], A[ii + 1]) for ii = 1 : L]
    a0 = _held(A[1], _translate_cell(a[L], -1))
    C0 = denseblocks(delta(dag(a0), sim(a0)))
    edgerho(C) = (CL = _translate_cell(C, 1); prime(dag(CL), a[L]) * CL)

    AL = CellVector(Vector{ITensor}(undef, L))
    Cprev = C0 / norm(C0)
    rho = edgerho(Cprev)
    lstart = only(uniqueinds(Cprev, A[1]))
    err = Inf
    for iter = 1 : maxiter
        ledge = _held(Cprev, only(uniqueinds(Cprev, A[1])))
        if iter > 1 && _same_sectors(_held(AL[1], lstart), ledge)
            # Restart from the fixed point of the transfer matrix mixing A and AL, with the
            # cell closed by the current link at the edge; keep the positive factor only (the
            # eigenvector carries a unitary on its new link)
            ALc = copy(AL)
            ALc[1] = _relink(AL[1], lstart, ledge)
            function leftmap(X::ITensor)::ITensor
                for ii = 1 : L
                    X = (X * A[ii]) * dag(ALc[ii])
                end
                return _translate_cell(X, -1)
            end
            X = _gauge_eigsolve(leftmap, Cprev, err)
            Q, Cprev = qr(X, uniqueinds(X, A[1]); positive = true, tags = "Link,c=0,l=$L")
            _, Cprev = _arrow_left_in(Q, Cprev)
        end
        lstart = only(uniqueinds(Cprev, A[1]))
        for ii = 1 : L
            M = Cprev * A[ii]
            Q, R = qr(M, uniqueinds(M, (a[ii],)); positive = true, tags = "Link,c=1,l=$ii")
            Q, R = _arrow_left_in(Q, R)
            AL[ii] = Q
            Cprev = R / norm(R)
        end
        Cprev = _translate_cell(Cprev, -1)
        rhonew = edgerho(Cprev)
        err = norm(rhonew - rho)
        rho = rhonew
        err < tol && break
    end

    # Close the cell: the left link of AL[1] becomes the final link at the cell edge
    ledge = _held(Cprev, only(uniqueinds(Cprev, A[1])))
    _same_sectors(_held(AL[1], lstart), ledge) ||
        error("`$fname()`: The link at the cell edge has not converged (QN sectors) !!")
    AL[1] = _relink(AL[1], lstart, ledge)
    return AL, err
end

#################################################################################

# The right-canonical tensors `AR` and bond tensors `C` of the left-canonical cell `AL`, with
# `AL[i] C[i] = C[i-1] AR[i]`: positive LQ iterated over the cell, from site L down to 1 (the
# mirror of `_uniform_leftorth`). `C0` is the guess of `C[L]` (one link: the link of `AL` at
# the cell edge), brought first to the positive form of an LQ factor, so that the cell can be
# closed with it after one round. Convergence is measured by `C C'` on the link of `AL` at the
# cell edge.
function _uniform_rightorth(AL::CellVector, C0::Union{Nothing, ITensor};
                            tol::Float64, maxiter::Int
                            )::Tuple{CellVector, CellVector, Float64}
    fname = "_uniform_rightorth"
    L = length(AL)
    l = Index[_shared_ind(fname, AL[ii], AL[ii + 1]) for ii = 1 : L]
    lleft = Index[_held(AL[ii], _translate_cell(l[mod1(ii - 1, L)], ii == 1 ? -1 : 0))
                  for ii = 1 : L]
    if isnothing(C0)
        lL = _held(AL[L + 1], l[L])       # Out, as held by the tensor right of the bond
        C0 = denseblocks(delta(lL, dag(sim(lL))))
    else
        C0, Q0 = lq(C0, commoninds(C0, AL[L]); positive = true, tags = "Link,c=1,l=$L")
        C0, _ = _arrow_left_in(C0, Q0)
    end
    edgerho(C) = C * prime(dag(C), l[L])

    AR = CellVector(Vector{ITensor}(undef, L))
    C = CellVector(Vector{ITensor}(undef, L))
    CL = C0 / norm(C0)
    rho = edgerho(CL)
    rstart = only(uniqueinds(CL, AL[L]))
    err = Inf
    for iter = 1 : maxiter
        redge = _held(CL, only(uniqueinds(CL, AL[L])))
        if iter > 1 && _same_sectors(_held(AR[L], rstart), redge)
            # Restart from the fixed point of the transfer matrix mixing AL and AR (see
            # `_uniform_leftorth`)
            ARc = copy(AR)
            ARc[L] = _relink(AR[L], rstart, redge)
            function rightmap(X::ITensor)::ITensor
                for ii = L : -1 : 1
                    X = (AL[ii] * X) * dag(ARc[ii])
                end
                return _translate_cell(X, 1)
            end
            X = _gauge_eigsolve(rightmap, CL, err)
            CL, Qr = lq(X, commoninds(X, AL[L]); positive = true, tags = "Link,c=1,l=$L")
            CL, _ = _arrow_left_in(CL, Qr)
        end
        rstart = only(uniqueinds(CL, AL[L]))
        Cnext = CL
        for ii = L : -1 : 1
            M = AL[ii] * Cnext
            ltags = ii > 1 ? "Link,c=1,l=$(ii - 1)" : "Link,c=0,l=$L"
            Lq, Qr = lq(M, commoninds(M, (lleft[ii],)); positive = true, tags = ltags)
            Lq, Qr = _arrow_left_in(Lq, Qr)
            AR[ii] = Qr
            Cnext = Lq / norm(Lq)
            ii > 1 && (C[ii - 1] = Cnext)
        end
        CL = _translate_cell(Cnext, 1)
        rhonew = edgerho(CL)
        err = norm(rhonew - rho)
        rho = rhonew
        err < tol && break
    end
    C[L] = CL

    # Close the cell: the right link of AR[L] becomes the final link at the cell edge
    redge = _held(CL, only(uniqueinds(CL, AL[L])))
    _same_sectors(_held(AR[L], rstart), redge) ||
        error("`$fname()`: The link at the cell edge has not converged (QN sectors) !!")
    AR[L] = _relink(AR[L], rstart, redge)
    return AR, C, err
end

#################################################################################

# The unit-cell MPS of the cell tensors `A` (any gauge): left-canonical tensors first, then
# the right-canonical ones and the bond tensors from them. Warns if the iterations have not
# converged. With `check_injective`, raises an error for a state that is not injective.
function _mixed_gauge(fname::String, A::CellVector, sites::Vector{I};
                      tol::Float64 = _default_gauge_tol(),
                      maxiter::Int = _default_gauge_maxiter,
                      check_injective::Bool = true)::UnitCellMPS{I} where I <: Index
    AL, errL = _uniform_leftorth(A; tol = tol, maxiter = maxiter)
    AR, C, errR = _uniform_rightorth(AL, nothing; tol = tol, maxiter = maxiter)
    max(errL, errR) > tol &&
        @warn "`$fname()`: Gauge fixing not converged (residual " *
              "$(round(max(errL, errR), sigdigits = 2)))."
    psi = UnitCellMPS(AL, AR, C, sites)
    check_injective && _check_injective(fname, psi; warn = false)
    return psi
end

#################################################################################
#################################################################################

# A state with a degenerate dominant eigenvalue of the transfer matrix (correlation length
# above `tol_xi`) is not injective: a "cat" state, whose canonical form and environments are
# not defined. Raises an error, or gives a warning with `warn = true`.
function _check_injective(fname::String, psi::UnitCellMPS;
                          tol_xi::Float64 = 1e6, warn::Bool = false)::Nothing
    xi = correlation_length(psi)
    xi <= tol_xi && return nothing
    msg = "`$fname()`: State not injective (correlation length $(round(xi, sigdigits = 2)))"
    warn ? (@warn msg * ".") : error(msg * " !!")
    return nothing
end

#################################################################################

# The state `psi` truncated. The SVD of every `C[i]` keeps the singular values with a
# discarded weight of at most `cutoff`, and at most `maxdim` of them. Then
# `AL[i] -> U[i-1]' AL[i] U[i]`, and the mixed canonical form is found at full precision.
# Returns the new state (`psi` itself if nothing is removed), the largest discarded weight,
# and, for the bond right of each site, whether states were removed there. The state is not
# checked for injectivity here.
function _truncated(fname::String, psi::UnitCellMPS{I}, cutoff::Float64, maxdim::Int;
                    gauge_tol::Float64 = _default_gauge_tol(),
                    gauge_maxiter::Int =
                        _default_gauge_maxiter)::Tuple{UnitCellMPS{I}, Float64,
                                                       Vector{Bool}} where I <: Index
    L = length(psi)
    U = CellVector(Vector{ITensor}(undef, L))
    truncerr = 0.0
    removed = fill(false, L)
    for ii = 1 : L
        l = _held(psi.C[ii], _shared_ind(fname, psi.AL[ii], psi.C[ii]))
        Ui, S, _, spec = svd(psi.C[ii], l; cutoff = cutoff, maxdim = maxdim,
                             lefttags = "Link,c=1,l=$ii")
        dim(commonind(Ui, S)) == 0 &&
            error("`$fname()`: No state is left at the bond right of site $ii: the cut " *
                  "(bond dimension $maxdim, cutoff $cutoff) splits or removes its largest " *
                  "degenerate group of singular values !!")
        truncerr = max(truncerr, spec.truncerr)
        removed[ii] = dim(commonind(Ui, S)) < dim(l)
        U[ii] = Ui
    end
    any(removed) || return psi, truncerr, removed
    A = CellVector([dag(U[ii - 1]) * psi.AL[ii] * U[ii] for ii = 1 : L])
    new = _mixed_gauge(fname, A, psi.sites; tol = gauge_tol, maxiter = gauge_maxiter,
                       check_injective = false)
    return new, truncerr, removed
end

#################################################################################

"""
    function ITensorMPS.truncate!(psi::UnitCellMPS; kwargs...)

Truncates every bond of `psi`, in place, and returns the largest discarded weight. The
singular values of each bond tensor ``C`` are cut with `cutoff` and `maxdim`. If states were
removed, the gauge fixing of `mixed_gauge!` then brings the state back to the mixed canonical
form, with its default tolerance `10 * Float64_threshold()`, which is not an option here.

With QNs, a group of (nearly) degenerate singular values is never split: if the cut falls
inside it, the whole group is removed. If no state would be left on a bond, an error is
raised.

#### Arguments:
 - `psi::UnitCellMPS`: The state. Modified.

#### Named arguments and their default values:
 - `cutoff::Float64 = Float64_threshold()`: On each bond, the discarded singular values
   ``\\sigma_k`` satisfy ``\\sum_{\\mathrm{discarded}} \\sigma_k^2 \\le \\mathrm{cutoff}`` (the
   state is normalized).
 - `maxdim::Int = typemax(Int)`: Maximum bond dimension.

#### Return values:
 - `::Float64`: The largest discarded weight over the bonds.

#### Example:
    truncerr = truncate!(psi; cutoff = 1e-12, maxdim = 64)
"""
function ITensorMPS.truncate!(psi::UnitCellMPS; kwargs...)::Float64
    fname = "truncate!"
    _check_known_options(fname, kwargs, (:cutoff, :maxdim))
    cutoff::Float64 = get(kwargs, :cutoff, Float64_threshold())
    maxdim::Int = get(kwargs, :maxdim, typemax(Int))
    new, truncerr, removed = _truncated(fname, psi, cutoff, maxdim)
    any(removed) && _replace_tensors!(psi, new)
    return truncerr
end

#################################################################################

# The tensors of `psi` replaced by those of `new` (the same sites), in place
function _replace_tensors!(psi::UnitCellMPS, new::UnitCellMPS)::Nothing
    for ii = 1 : length(psi)
        psi.AL.data[ii] = new.AL.data[ii]
        psi.AR.data[ii] = new.AR.data[ii]
        psi.C.data[ii] = new.C.data[ii]
    end
    return nothing
end

#################################################################################

"""
    function mixed_gauge!(psi::UnitCellMPS; kwargs...)

Brings `psi` back to the mixed canonical form, in place, from its right-canonical tensors
alone, or from its left-canonical ones with `from = "AL"`. Use it after changing some
tensors of `psi` by hand, which leaves `AL`, `AR` and `C` inconsistent.

The state is the one defined by the tensors chosen with `from`. Only its gauge changes. The
gauge fixing finds the fixed points of the transfer matrix of that cell by QR and LQ sweeps
around it.

#### Arguments:
 - `psi::UnitCellMPS`: The state. Modified.

#### Named arguments and their default values:
 - `from::String = "AR"`: The cell to start from, `"AR"` or `"AL"`.
 - `gauge_tol::Float64 = 10 * Float64_threshold()` (`1e-14` by default): Tolerance of the
   gauge fixing: the change of ``C^\\dagger C``, or ``C C^\\dagger``, at the cell edge in
   one round of sweeps.
 - `gauge_maxiter::Int = 1000`: Maximum number of rounds.
 - `check_injective::Bool = true`: Whether to raise an error if the state is not injective
   (degenerate dominant eigenvalue of the transfer matrix).

#### Return values:
 - `::UnitCellMPS`: `psi`.

#### Example:
    psi.AR[2] = new_tensor  # any tensor with the indices of AR[2]
    mixed_gauge!(psi)
"""
function mixed_gauge!(psi::UnitCellMPS; kwargs...)::UnitCellMPS
    fname = "mixed_gauge!"
    _check_known_options(fname, kwargs, union(_gauge_options, Set([:from])))
    from::String = get(kwargs, :from, "AR")
    from in ("AR", "AL") || error("`$fname()`: `from` must be \"AR\" or \"AL\" !!")
    gauge_tol::Float64 = get(kwargs, :gauge_tol, _default_gauge_tol())
    gauge_maxiter::Int = get(kwargs, :gauge_maxiter, _default_gauge_maxiter)
    check_injective::Bool = get(kwargs, :check_injective, true)
    A = from == "AR" ? psi.AR : psi.AL
    cell = CellVector([A[ii] for ii = 1 : length(psi)])
    new = _mixed_gauge(fname, cell, psi.sites; tol = gauge_tol, maxiter = gauge_maxiter,
                       check_injective = check_injective)
    _replace_tensors!(psi, new)
    return psi
end
