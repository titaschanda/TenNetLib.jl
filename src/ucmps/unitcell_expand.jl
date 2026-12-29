#################################################################################
#
# Growth of the bond dimension of a unit-cell MPS (Zauner-Stauber et al., Phys. Rev. B 97,
# 045145 (2018)).
#
# For the bond right of each site `i`, the two-site effective Hamiltonian is applied once to
# `AC[i] AR[i+1]` and projected onto the complement of the state on both sides (of `AL[i]` on
# the left, of `AR[i+1]` on the right). The dominant directions of its SVD, `U` and `V`, are
# added to the bond with zero weight:
#     AL[i]   -> [AL[i] U; 0 0],   C[i] -> [C[i] 0; 0 0],   AR[i+1] -> [AR[i+1] 0; V 0]
# (rows: old and new directions of the left link; columns: those of the right link). The state
# does not change and stays in the mixed canonical form. The next updates fill the new
# directions.
#
#################################################################################

# The two embeddings `Ex` (indices `dag(x)`, `m`) and `En` (`dag(n)`, `m`) into the index
# `m` = `x` ⊕ `n`. `x` and `n` are both held with the arrow `In`, by the tensor left of the
# bond. `m` has one block per symmetry sector, with the old states of a sector first, then
# the new ones. One block per sector keeps the links from fragmenting over many growths.
function _embed_bond(x::Index, n::Index, ltags::TagSet)::Tuple{ITensor, ITensor}
    if !hasqns(x)
        m = Index(dim(x) + dim(n); tags = ltags)
        Ex, En = ITensor(Float64, dag(x), m), ITensor(Float64, dag(n), m)
        for jj = 1 : dim(x)
            Ex[dag(x) => jj, m => jj] = 1.0
        end
        for jj = 1 : dim(n)
            En[dag(n) => jj, m => dim(x) + jj] = 1.0
        end
        return Ex, En
    end
    px, pn = _sector_elements(x), _sector_elements(n)
    qns = unique([[q for (q, _) in space(x)]; [q for (q, _) in space(n)]])
    nx(q) = length(get(px, q, Int[]))
    nn(q) = length(get(pn, q, Int[]))
    m = Index([q => nx(q) + nn(q) for q in qns]; dir = dir(x), tags = ltags)
    Ex, En = ITensor(Float64, dag(x), m), ITensor(Float64, dag(n), m)
    offset = 0
    for q in qns
        for (k, jj) in enumerate(get(px, q, Int[]))
            Ex[dag(x) => jj, m => offset + k] = 1.0
        end
        for (k, jj) in enumerate(get(pn, q, Int[]))
            En[dag(n) => jj, m => offset + nx(q) + k] = 1.0
        end
        offset += nx(q) + nn(q)
    end
    return Ex, En
end

#################################################################################

# The new directions of the bond right of site `pos` from the two-site tensor `X`, which has
# the indices of `AC[pos] AR[pos + 1]`. `X` is projected onto the complement of the state on
# both sides (of `AL[pos]` and of `AR[pos + 1]`), then split by an SVD into `U` (left link of
# `AL[pos]`, site `pos`, new link held `In`) and `V` (new link held `Out`, site `pos + 1`,
# right link of `AR[pos + 1]`). At most `nadd` directions are kept. The smallest ones, whose
# weights (squared singular values) add up to at most `cutoff` times the total weight, are
# dropped: the relative cutoff of ITensors' SVD. Returns `nothing` if the projected tensor
# vanishes, or if `nadd` would split the largest degenerate group of singular values: with
# QNs, ITensors' SVD then keeps none.
function _projected_directions(psi::UnitCellMPS, pos::Int, X::ITensor, nadd::Int,
                               cutoff::Float64)::Union{Nothing, Tuple{ITensor, ITensor}}
    AL, AR = psi.AL[pos], psi.AR[pos + 1]
    nrm = norm(X)
    X = _project_twosite(psi, pos, X)
    norm(X) <= 1e-12 * max(nrm, 1.0) && return nothing

    lft = (_shared_ind("subspace_expand!", AL, psi.AL[pos - 1]),
           psi.sites[pos])
    ltags = "Link,c=1,l=$pos"
    U, S, V = svd(X, lft...; maxdim = nadd, cutoff = cutoff, use_absolute_cutoff = false,
                  lefttags = ltags, righttags = ltags)
    v = commonind(S, V)
    dim(v) == 0 && return nothing

    # Orthogonal to the state to full precision, orthonormal; the new links get the arrows of
    # the convention from the (non-diagonal) factors R of the QR and LQ decompositions
    U = _left_complement(AL, U)
    V = _right_complement(V, AR)
    U, RU = qr(U, lft...; positive = true, tags = ltags)
    U, _ = _arrow_left_in(U, RU)
    RV, V = lq(V, commoninds(V, (v,)); positive = true, tags = ltags)
    RV, V = _arrow_left_in(RV, V)
    return U, V
end

#################################################################################

# The two-site tensor `X` of the bond right of site `pos` projected onto the complement of
# the state on both sides (of `AL[pos]` on the left, of `AR[pos + 1]` on the right). This is
# the part that needs new states on the bond.
function _project_twosite(psi::UnitCellMPS, pos::Int, X::ITensor)::ITensor
    return _right_complement(_left_complement(psi.AL[pos], X), psi.AR[pos + 1])
end

#################################################################################

# The two-site effective Hamiltonian of the bond right of site `pos` applied once to
# `AC[pos] AR[pos + 1]` (the gradient of the energy for the two sites)
function _gradient_twosite(sysenv::UnitCellEnvs, pos::Int)::ITensor
    psi = sysenv.psi
    return _heff_twosite(sysenv, pos)(psi.AL[pos] * psi.C[pos] * psi.AR[pos + 1])
end

#################################################################################

# A random two-site tensor of zero flux with the indices of `AC[pos] AR[pos + 1]`
function _random_twosite(psi::UnitCellMPS, pos::Int)::ITensor
    AL, AR = psi.AL[pos], psi.AR[pos + 1]
    elt = promote_type(scalartype(AL), scalartype(AR))
    return random_itensor(elt, uniqueinds(AL, psi.C[pos])..., uniqueinds(AR, psi.C[pos])...)
end

#################################################################################

# The state with the new directions `dirs[i] = (U, V)` (or `nothing`) added to the bond right
# of each site `i` with zero weight:
#     AL[i] -> [AL[i] U; 0 0],   C[i] -> [C[i] 0; 0 0],   AR[i+1] -> [AR[i+1] 0; V 0]
# (rows: old and new directions of the left link; columns: those of the right link). The state
# does not change and stays in the mixed canonical form.
function _add_directions(psi::UnitCellMPS{I},
                         dirs::Vector{Union{Nothing, Tuple{ITensor, ITensor}}}
                         )::UnitCellMPS{I} where I <: Index
    fname = "subspace_expand!"
    L = length(psi)

    # Embeddings of the bonds that grow: AL links (`ELx`, `ELn`) and AR links (`ERx`, `ERn`)
    ELx = Vector{ITensor}(undef, L)
    ELn = Vector{ITensor}(undef, L)
    ERx = Vector{ITensor}(undef, L)
    ERn = Vector{ITensor}(undef, L)
    for ii = 1 : L
        isnothing(dirs[ii]) && continue
        U, V = dirs[ii]
        x = _held(psi.AL[ii], _shared_ind(fname, psi.AL[ii], psi.C[ii]))
        y = _held(psi.C[ii], _shared_ind(fname, psi.C[ii], psi.AR[ii + 1]))
        n = _held(U, only(uniqueinds(U, psi.AL[ii])))
        np = dag(_held(V, only(uniqueinds(V, psi.AR[ii + 1]))))
        ELx[ii], ELn[ii] = _embed_bond(x, n, tags(x))
        ERx[ii], ERn[ii] = _embed_bond(y, np, tags(y))
    end

    AL = Vector{ITensor}(undef, L)
    AR = Vector{ITensor}(undef, L)
    C = Vector{ITensor}(undef, L)
    for ii = 1 : L
        jj = mod1(ii - 1, L)
        # The tensors of the bond left of site ii (for site 1: the cell edge, in cell 0)
        left(T) = ii == 1 ? _translate_cell(T, -1) : T
        grows, leftgrows = !isnothing(dirs[ii]), !isnothing(dirs[jj])

        # AL: new columns U, zero rows for the new directions of the left bond
        A = psi.AL[ii]
        grows && (A = A * ELx[ii] + dirs[ii][1] * ELn[ii])
        leftgrows && (A = A * dag(left(ELx[jj])))
        AL[ii] = A

        # C: zero rows and columns
        Cii = psi.C[ii]
        grows && (Cii = Cii * dag(ELx[ii]) * ERx[ii])
        C[ii] = Cii

        # AR: new rows V (from the bond left of the site), zero columns
        B = psi.AR[ii]
        leftgrows &&
            (B = B * dag(left(ERx[jj])) + left(dirs[jj][2]) * dag(left(ERn[jj])))
        grows && (B = B * ERx[ii])
        AR[ii] = B
    end
    return UnitCellMPS(CellVector(AL), CellVector(AR), CellVector(C), psi.sites)
end

#################################################################################

"""
    function subspace_expand!(sysenv::UnitCellEnvs; kwargs...)

Grows the bond dimensions of the state of `sysenv` without changing the state, recomputes
the environments, and returns the number of directions added to each bond. This is the
growth that `vumps!` uses (Zauner-Stauber et al., Phys. Rev. B 97, 045145 (2018)).

For every bond, the two-site effective Hamiltonian is applied once to the two sites and
projected onto the complement of the state on both sides. The dominant directions of its SVD
are added to the bond with zero weight, so the state does not change.

A bond does not grow in two cases:
 - Where the projected two-site update vanishes, e.g., if the state is an eigenstate of the
   local terms.
 - With QNs, where the room left below `maxdim` (or `expand_dim`) would split the largest
   degenerate group of directions: ITensors' SVD keeps degenerate groups whole.

No warning is given then. `vumps!` warns if the bonds cannot grow before convergence.

By default the bonds are computed one after the other. With `using_threaded_loop(true)` and
Julia started with several threads, they are computed in parallel threads. BLAS, Strided and
block-sparse threading are then off inside the loop.

#### Arguments:
 - `sysenv::UnitCellEnvs`: Holds the state and its environments. Modified.

#### Named arguments and their default values:
 - `expand_dim::Int = 10`: Maximum number of directions added to each bond.
 - `expand_cutoff::Float64 = 1e-6`: Relative cutoff of the SVD of the projected two-site
   update. Its smallest directions, whose weights (squared singular values) add up to at
   most this fraction of its total weight, are not added. With QNs, degenerate groups of
   directions are added whole or not at all.
 - `maxdim::Int = typemax(Int)`: Maximum bond dimension after the growth.
 - `envs_tol::Float64 = 1e-12`: Tolerance of the linear solve of the environments.

#### Return values:
 - `::Vector{Int}`: The number of directions added to the bond right of each site.

#### Example:
    sysenv = UnitCellEnvs(psi, H)
    added = subspace_expand!(sysenv; expand_dim = 8, maxdim = 32)
"""
function subspace_expand!(sysenv::UnitCellEnvs; kwargs...)::Vector{Int}
    fname = "subspace_expand!"
    _check_known_options(fname, kwargs, (:expand_dim, :expand_cutoff, :maxdim, :envs_tol))
    _check_settled(fname, sysenv)
    expand_dim::Int = get(kwargs, :expand_dim, 10)
    expand_cutoff::Float64 = get(kwargs, :expand_cutoff, _default_expand_cutoff)
    maxdim::Int = get(kwargs, :maxdim, typemax(Int))
    envs_tol::Float64 = get(kwargs, :envs_tol, _default_envs_tol)

    psi = sysenv.psi
    L = length(psi)
    dirs = Vector{Union{Nothing, Tuple{ITensor, ITensor}}}(undef, L)
    # The bonds are independent: each writes its own slot (threads with `@threaded_loop`)
    @threaded_loop for ii = 1 : L
        nadd = min(expand_dim, maxdim - dim(_shared_ind(fname, psi.AL[ii], psi.C[ii])))
        dirs[ii] = nothing
        nadd > 0 && (dirs[ii] = _projected_directions(psi, ii, _gradient_twosite(sysenv, ii),
                                                       nadd, expand_cutoff))
    end
    added = Int[isnothing(dirs[ii]) ? 0 : dim(only(uniqueinds(dirs[ii][1], psi.AL[ii])))
                for ii = 1 : L]
    all(isnothing, dirs) && return added
    _set_state!(sysenv, _add_directions(psi, dirs); envs_tol = envs_tol)
    return added
end

#################################################################################
#################################################################################

# A product state of the cell with zero charge (on sites from `unitcell_siteinds`): the state
# numbers, found by following the reachable charges site by site
function _neutral_states(fname::String, sites::Vector{<:Index})::Vector{Int}
    L = length(sites)
    hasqns(sites[1]) || return ones(Int, L)
    reach = Vector{Dict{QN, Tuple{QN, Int}}}(undef, L)    # charge => (charge before, state)
    prev = Dict{QN, Tuple{QN, Int}}(QN() => (QN(), 0))
    for ii = 1 : L
        cur = Dict{QN, Tuple{QN, Int}}()
        for (q, _) in prev, jj = 1 : dim(sites[ii])
            qn = q + flux(onehot(sites[ii] => jj))
            haskey(cur, qn) || (cur[qn] = (q, jj))
        end
        reach[ii] = cur
        prev = cur
    end
    charges = collect(keys(reach[L]))
    pos = findfirst(_iszero_qn, charges)
    isnothing(pos) && error("`$fname()`: No product state of the cell has zero charge !!")
    q = charges[pos]
    states = zeros(Int, L)
    for ii = L : -1 : 1
        q, states[ii] = reach[ii][q]
    end
    return states
end

#################################################################################

"""
    function random_unitcell_mps(::Type{ElT}, sites::Vector{I}; linkdims::Int = 1)
    function random_unitcell_mps(::Type{ElT}, sites::Vector{I}, states::Vector;
                                 linkdims::Int = 1)
    function random_unitcell_mps(sites::Vector{I}; linkdims::Int = 1)
    function random_unitcell_mps(sites::Vector{I}, states::Vector; linkdims::Int = 1)

Returns a random `UnitCellMPS`, e.g., as the initial state of [`vumps`](@ref), with bond
dimensions up to `linkdims` and the charge per cell given to `unitcell_siteinds`. The bond
dimensions can stay below `linkdims` if the symmetry sectors of a bond allow fewer states.

The symmetry sectors of the links are found by growing a product state of the cell with
random directions. That product state is `states`, or one found from the site indices. Then
every tensor of the cell is filled at random, so the state is not a product state, and the
state is brought to the mixed canonical form. An error is raised in the unlikely case that
the random cell is not injective.

#### Arguments:
 - `ElT = Float64`: The element type.
 - `sites::Vector{I}`: The site indices of the cell, from `unitcell_siteinds`.
 - `states::Vector`: A product state of the cell with the charge of the site indices, as
   state names or numbers. By default, one is found.

#### Named arguments and their default values:
 - `linkdims::Int = 1`: The largest bond dimension.

#### Return values:
 - `::UnitCellMPS{I}`: The state.

#### Example:
    sites = siteinds("S=1/2", 2; conserve_qns = true)
    sites = unitcell_siteinds(sites)
    psi = random_unitcell_mps(sites; linkdims = 16)
"""
function random_unitcell_mps(::Type{ElT}, sites::Vector{I}, states::Vector;
                             linkdims::Int = 1
                             )::UnitCellMPS{I} where {ElT <: Number, I <: Index}
    fname = "random_unitcell_mps"
    linkdims >= 1 || error("`$fname()`: `linkdims` must be at least 1 !!")
    psi = UnitCellMPS(sites, states)
    L = length(psi)
    for _ = 1 : 4 * linkdims
        dims = ITensorMPS.linkdims(psi)
        all(>=(linkdims), dims) && break
        dirs = Vector{Union{Nothing, Tuple{ITensor, ITensor}}}(undef, L)
        for ii = 1 : L
            nadd = linkdims - dims[ii]
            dirs[ii] = nadd > 0 ? _projected_directions(psi, ii, _random_twosite(psi, ii),
                                                        nadd, Float64_threshold()) : nothing
        end
        all(isnothing, dirs) && break
        psi = _add_directions(psi, dirs)
    end
    A = CellVector([random_itensor(ElT, inds(psi.AL[ii])...) for ii = 1 : L])
    return _mixed_gauge(fname, A, psi.sites)
end

function random_unitcell_mps(::Type{ElT}, sites::Vector{I};
                             linkdims::Int = 1)::UnitCellMPS{I} where {ElT <: Number,
                                                                       I <: Index}
    states = _neutral_states("random_unitcell_mps", sites)
    return random_unitcell_mps(ElT, sites, states; linkdims = linkdims)
end

random_unitcell_mps(sites::Vector{I}, states::Vector; linkdims::Int = 1) where I <: Index =
    random_unitcell_mps(Float64, sites, states; linkdims = linkdims)

random_unitcell_mps(sites::Vector{I}; linkdims::Int = 1) where I <: Index =
    random_unitcell_mps(Float64, sites; linkdims = linkdims)

#################################################################################
