#################################################################################
#
# Measurements on a unit-cell MPS: a finite window of the infinite state (`make_finite_mps`),
# measured with the functions of a finite MPS; the transfer matrix of one cell
# (`transfer_matrix`); and, directly from the state, the entanglement at a bond
# (`entanglement_entropy`, `bond_spectrum`) and single-site expectation values (`measure`).
#
#################################################################################

"""
    function make_finite_mps(psi::UnitCellMPS, N::Int; ortho_center::Int = N)

Returns the sites `1 : N` of the infinite MPS `psi` as a finite `MPS` of `N + 2` sites. The
functions of a finite MPS (`measure`, `entanglement_entropy`, `bond_spectrum`, ...) then give
the exact values of the infinite state in the window.
 - Site `j` of the chain is site `j + 1` of the window, and bond `j` (right of site `j`) is
   its bond `j + 1`.
 - The first and the last site of the window are the links to the rest of the chain, not
   physical sites: do not measure there.
 - The tensors are `AL` left of the orthogonality center, `AL C` at it, and `AR` right of it.

#### Arguments:
 - `psi::UnitCellMPS`: The infinite state.
 - `N::Int`: The number of sites of the window (any, also more than one cell).

#### Named arguments and their default values:
 - `ortho_center::Int = N`: The orthogonality center, as a site of the chain (`1 : N`). It
   is site `ortho_center + 1` of the window.

#### Return values:
 - `::MPS`: The window, of `N + 2` sites.

#### Example:
    phi = make_finite_mps(psi, 20)
    czz = measure(phi, ["Sz" => 2, "Sz" => 11])  # sites 1 and 10 of the chain
"""
function make_finite_mps(psi::UnitCellMPS, N::Int; ortho_center::Int = N)::MPS
    fname = "make_finite_mps"
    N >= 1 || error("`$fname()`: The window needs at least one site !!")
    ortho_center in 1 : N ||
        error("`$fname()`: `ortho_center` must be a site of the window `1 : $N` !!")
    c = ortho_center
    A = ITensor[ii < c ? psi.AL[ii] : (ii == c ? psi.AL[c] * psi.C[c] : psi.AR[ii])
                for ii = 1 : N]
    # The links at the ends become the indices of two extra sites
    l0 = _held(A[1], _shared_ind(fname, A[1], psi.AL[0]))
    lN = _held(A[N], _shared_ind(fname, A[N], psi.AR[N + 1]))
    t0, tN = sim(l0), sim(lN)
    A[1] = replaceind(A[1], l0, t0)
    A[N] = replaceind(A[N], lN, tN)
    B0 = denseblocks(delta(dag(t0), l0))
    BN = denseblocks(delta(dag(tN), lN))
    return MPS([B0; A; BN]; ortho_lims = (c + 1) : (c + 1))
end

#################################################################################

"""
    function transfer_matrix(psi::UnitCellMPS, phi::UnitCellMPS = psi; sector::QN = QN())

Returns the transfer matrix of one cell, as a linear map on the matrices `x` of the bond
between two cells, and a random start vector, e.g., for `eigsolve` of KrylovKit. Each site of
the cell maps ``x`` to ``\\sum_s A_L^{s\\dagger}[\\phi] \\, x \\, A_L^s[\\psi]``, with the
left-canonical tensors of `psi` in the ket and those of `phi` in the bra.

Its eigenvalues of largest magnitude give the correlation lengths (see `correlation_length`)
and, for two states, the overlap per cell (see `inner`). With QNs, the map keeps the flux of
`x`, which `sector` chooses. `QN()` is the sector of the identity, the fixed point for
`phi = psi`.

#### Arguments:
 - `psi::UnitCellMPS`: The state of the ket.
 - `phi::UnitCellMPS = psi`: The state of the bra (the same sites as `psi`).

#### Named arguments and their default values:
 - `sector::QN = QN()`: The flux of the vectors (only with QNs).

#### Return values:
 - `::Function`: `x -> T(x)`.
 - `::ITensor`: A random start vector of the flux `sector`.

#### Example:
    T, x0 = transfer_matrix(psi)
    vals, vecs, info = eigsolve(T, x0, 4, :LM)
"""
function transfer_matrix(psi::UnitCellMPS, phi::UnitCellMPS = psi;
                         sector::QN = QN())::Tuple{Function, ITensor}
    fname = "transfer_matrix"
    T, x0 = _transfer_matrix(fname, psi, phi, sector)
    norm(x0) > 0 || error("`$fname()`: No vector of the bond has the flux $sector !!")
    return T, x0
end

# `transfer_matrix`, with a start vector that is zero if no vector of the bond has the flux
# `sector`
function _transfer_matrix(fname::String, psi::UnitCellMPS, phi::UnitCellMPS,
                          sector::QN)::Tuple{Function, ITensor}
    L = length(psi)
    (length(phi) == L && all(ii -> psi.sites[ii] == phi.sites[ii], 1 : L)) ||
        error("`$fname()`: The two states must have the same sites !!")
    qns = hasqns(psi.AL[1])
    hasqns(phi.AL[1]) == qns ||
        error("`$fname()`: The two states must both have QNs or both not !!")
    (qns || sector == QN()) || error("`$fname()`: `sector` needs states with QNs !!")
    # The bond at the cell edge, as the last tensor of each state holds it
    a = _bond_link(fname, psi.AL, L)
    b = _bond_link(fname, phi.AL, L)
    T(x::ITensor)::ITensor = _transfer_cell(x, psi.AL, nothing, psi.sites, true, phi.AL)
    elt =promote_type(scalartype(psi.AL[1]), scalartype(phi.AL[1]))
    x0 = qns ? random_itensor(elt, sector, a, dag(b)') : random_itensor(elt, a, dag(b)')
    return T, x0
end

#################################################################################

# The spectrum of the reduced density matrix at the bond right of site `bond` of the cell: the
# squared singular values of `C`. With `by_charge`, they are grouped by the QN of the link,
# the charge of the half-infinite chain left of the bond, as `bond_spectrum` of a finite MPS
# does.
function _bond_spectrum(fname::String, psi::UnitCellMPS, bond::Int; by_charge::Bool = false)
    L = length(psi)
    1 <= bond <= L || error("`$fname()`: Bond $bond is outside of the bonds `1 : $L` !!")
    C = psi.C[bond]
    a = _held(C, _shared_ind(fname, psi.AL[bond], C))
    _, S, _, spec, u, _ = svd(C, a)
    by_charge || return spec.eigs
    hasqns(u) ||
        error("`$fname()`: `by_charge` cannot be `true` for a state without QNs !!")
    return _spectrum_by_charge(S, u)
end

#################################################################################

"""
    function entanglement_entropy(psi::UnitCellMPS, bond::Int)

Returns the von Neumann entropy ``S = -\\sum_k \\lambda_k \\ln \\lambda_k`` of the infinite
MPS `psi` at `bond`, the bond right of site `bond` of the cell. Bond `L` is the bond between
two cells. The ``\\lambda_k`` are the eigenvalues of the reduced density matrix of the
half-infinite chain, i.e., the squared singular values of the bond tensor ``C``. The
logarithm is natural. If `psi` is not normalized, the eigenvalues are normalized, with a
warning.

#### Arguments:
 - `psi::UnitCellMPS`: The infinite MPS.
 - `bond::Int`: The bond, right of site `bond` of the cell (`1 : L`).

#### Return values:
 - `::Float64`: The entropy.
"""
entanglement_entropy(psi::UnitCellMPS, bond::Int)::Float64 =
    _entropy(_bond_spectrum("entanglement_entropy", psi, bond))

#################################################################################

"""
    function entanglement_entropy(psi::UnitCellMPS;
                                  bonds::Union{Nothing, Vector{Int}} = nothing)

Returns the von Neumann entropies of the infinite MPS `psi` at the bonds of one cell
(`1 : L`), or at the given `bonds`, e.g., `bonds = [1, 2, 3]`. Each entropy is as in
[`entanglement_entropy(psi, bond)`](@ref entanglement_entropy(psi::UnitCellMPS, bond::Int)).

#### Return values:
 - `::Vector{Float64}`: The entropy at each bond.
"""
function entanglement_entropy(psi::UnitCellMPS;
                              bonds::Union{Nothing, Vector{Int}} = nothing)::Vector{Float64}
    bonds_to_evaluate = isnothing(bonds) ? collect(1 : length(psi)) : bonds
    return map(bond -> entanglement_entropy(psi, bond), bonds_to_evaluate)
end

#################################################################################

"""
    function bond_spectrum(psi::UnitCellMPS, bond::Int; by_charge::Bool = false)

Returns the eigenvalues ``\\lambda_k`` of the reduced density matrix of the infinite MPS
`psi` cut at `bond`, the bond right of site `bond` of the cell (`1 : L`). Bond `L` is the
bond between two cells. The eigenvalues are the squared singular values of the bond tensor
``C``.

With `by_charge = false`, the eigenvalues are returned as a `Vector{Float64}`. With
`by_charge = true`, they are grouped by symmetry sector, as for a finite MPS, in a
`Vector{Pair{QN, Vector{Float64}}}`: each pair holds the QN of the link and the eigenvalues
of that sector. The QN of the link is the total QN of the half-infinite chain left of the
bond, with the QNs of the sites from `unitcell_siteinds`. `by_charge = true` needs a state
with QNs.
"""
bond_spectrum(psi::UnitCellMPS, bond::Int; by_charge::Bool = false) =
    _bond_spectrum("bond_spectrum", psi, bond; by_charge)

#################################################################################

"""
    function bond_spectrum(psi::UnitCellMPS;
                           bonds::Union{Nothing, Vector{Int}} = nothing,
                           by_charge::Bool = false)

Returns the spectra of the reduced density matrices of the infinite MPS `psi` cut at the
bonds of one cell (`1 : L`), or at the given `bonds`, e.g., `bonds = [1, 2, 3]`. The result
is a vector with one entry per bond, each as returned by
[`bond_spectrum(psi, bond; by_charge)`](@ref bond_spectrum(psi::UnitCellMPS, bond::Int)).
"""
function bond_spectrum(psi::UnitCellMPS; bonds::Union{Nothing, Vector{Int}} = nothing,
                       by_charge::Bool = false)
    bonds_to_evaluate = isnothing(bonds) ? collect(1 : length(psi)) : bonds
    return map(bond -> bond_spectrum(psi, bond; by_charge), bonds_to_evaluate)
end

#################################################################################

"""
    function measure(psi::UnitCellMPS, opstr::String, pos::Int)

Returns the expectation value of the operator named `opstr` on the site `pos` of the
infinite MPS `psi`, which need not be normalized. The value is a `ComplexF64`, computed from
``A_L C`` of the site. `pos` can be any site of the chain: `pos` and `mod1(pos, L)` give the
same value.

This is the only form of `measure` for an infinite MPS. The other forms of a finite MPS raise
an error: those with a type `T`, operator tensors, several sites or several operators.
Instead, measure the finite window `make_finite_mps(psi, N)`, without its first and last
sites. Site `j` of the chain is site `j + 1` of the window.
"""
function measure(psi::UnitCellMPS, opstr::String, pos::Int)::ComplexF64
    n = mod1(pos, length(psi))
    s = psi.sites[n]
    AC = psi.AL[n] * psi.C[n]
    # Divided by the norm, so the state need not be normalized
    return complex(scalar(dag(prime(AC, s)) * op(opstr, s) * AC)) / norm(AC)^2
end

#################################################################################

# The other forms of `measure` of a finite MPS: through the finite window
_measure_window_error() =
    error("`measure()`: Only `measure(psi, opstr, pos)` for an infinite MPS; otherwise " *
          "measure `make_finite_mps(psi, N)`, without its first and last sites (site `j` " *
          "of the chain is its site `j + 1`) !!")

measure(::Type{T}, psi::UnitCellMPS, opten::ITensor) where T = _measure_window_error()

measure(psi::UnitCellMPS, opten::ITensor) = _measure_window_error()

measure(::Type{T}, psi::UnitCellMPS, opstr::String, pos::Int) where T = _measure_window_error()

measure(::Type{T}, psi::UnitCellMPS, opstr::String; kwargs...) where T =
    _measure_window_error()

measure(psi::UnitCellMPS, opstr::String; kwargs...) = _measure_window_error()

measure(::Type{T}, psi::UnitCellMPS, optens::Vector{ITensor}) where T =
    _measure_window_error()

measure(psi::UnitCellMPS, optens::Vector{ITensor}) = _measure_window_error()

measure(::Type{T}, psi::UnitCellMPS, oppairs::Vector{Pair{String, Int}};
        isfermions::Bool = true) where T = _measure_window_error()

measure(psi::UnitCellMPS, oppairs::Vector{Pair{String, Int}}; isfermions::Bool = true) =
    _measure_window_error()

#################################################################################

# The magnitudes of the `n` eigenvalues of largest magnitude of the transfer matrix of `AL`
# over one cell in the sector `sector`. In the sector of zero charge, the first eigenvalue is
# deflated: it is exactly 1 in the canonical form, with the identity as right eigenvector and
# `C C'` as left eigenvector. A degenerate first eigenvalue, which a Krylov method started
# from one vector does not see, then appears among the others as 1.
function _transfer_magnitudes(fname::String, psi::UnitCellMPS, sector::QN,
                              n::Int)::Vector{Float64}
    n >= 1 || error("`$fname()`: `n` must be positive !!")
    L = length(psi)
    T, x0 = _transfer_matrix(fname, psi, psi, sector)
    norm(x0) == 0 && return Float64[]
    if sector == QN()
        l = _bond_link(fname, psi.AL, L)
        dim(l) == 1 && return Float64[]
        Id = _env_identity(l)
        rho = _bond_rho(psi.C[L], l)
        Tp = T
        T = x -> (y = Tp(x); y - scalar(rho * y) * Id)
        x0 -= scalar(rho * x0) * Id
        norm(x0) == 0 && return Float64[]
    end
    vals, _, _ = eigsolve(T, x0, n, :LM; ishermitian = false, tol = _transfer_tol,
                          krylovdim = max(_krylov_dim, 2n + 10), maxiter = _krylov_maxiter)
    r = sort(abs.(vals); rev = true)
    return r[1 : min(n, length(r))]
end

# The correlation length in sites of the magnitude `r` of an eigenvalue of the transfer matrix
_xi(r::Float64, L::Int)::Float64 = r >= 1 - 1e-12 ? Inf : (r <= 0 ? 0.0 : -L / log(r))

#################################################################################

"""
    function correlation_length(psi::UnitCellMPS; sector::QN = QN())

Returns the correlation length of `psi` in sites, ``\\xi = -L / \\ln |\\lambda|``, from an
eigenvalue ``\\lambda`` of the transfer matrix of one cell of `L` sites (see
[`transfer_matrix`](@ref)) in the symmetry sector `sector`:
 - In the sector of zero charge, the eigenvalue of second-largest magnitude. The largest
   is 1.
 - In another sector, the eigenvalue of largest magnitude, which gives the decay of the
   correlations of operators of that charge.

#### Named arguments and their default values:
 - `sector::QN = QN()`: The symmetry sector (only with QNs).

#### Return values:
 - `::Float64`: The correlation length: `0` for a product state or a sector without vectors
   on the bond, `Inf` for a state that is not injective (degenerate dominant eigenvalue).

#### Example:
    xi = correlation_length(psi)

    # with QNs: decay of the correlations of operators of charge QN("Sz", 2), e.g., S+
    xi_flip = correlation_length(psi; sector = QN("Sz", 2))
"""
function correlation_length(psi::UnitCellMPS; sector::QN = QN())::Float64
    r = _transfer_magnitudes("correlation_length", psi, sector, 1)
    return isempty(r) ? 0.0 : _xi(r[1], length(psi))
end

#################################################################################

"""
    function correlation_lengths(psi::UnitCellMPS; sector::QN = QN(), n::Int)

Returns the `n` largest correlation lengths of `psi` in sites, from the `n` eigenvalues of
largest magnitude of the transfer matrix of one cell in the symmetry sector `sector`, as
`correlation_length` does for one. In the sector of zero charge, the first eigenvalue, which
is 1, is left out. If the sector has fewer eigenvalues, fewer lengths are returned.

#### Named arguments and their default values:
 - `sector::QN = QN()`: The symmetry sector (only with QNs).
 - `n::Int`: The number of correlation lengths.

#### Return values:
 - `::Vector{Float64}`: The correlation lengths, largest first.
"""
correlation_lengths(psi::UnitCellMPS; sector::QN = QN(), n::Int)::Vector{Float64} =
    [_xi(r, length(psi)) for r in _transfer_magnitudes("correlation_lengths", psi, sector, n)]

#################################################################################

"""
    function inner(psi::UnitCellMPS, phi::UnitCellMPS)

Returns the overlap per cell of two infinite MPS: the eigenvalue of largest magnitude of the
transfer matrix of one cell, with `phi` in the ket and `psi` in the bra. Its magnitude is 1
for the same state and below 1 otherwise. Its phase depends on the gauge of the tensors.

Unlike `inner` of two finite MPS, this is not the overlap ``\\langle\\psi|\\phi\\rangle``. For
two infinite states, that overlap is 0 or 1 in magnitude: the overlap of ``M`` cells decays
as the ``M``-th power of the overlap per cell.

#### Return values:
 - `::ComplexF64`: The overlap per cell.
"""
function ITensors.inner(psi::UnitCellMPS, phi::UnitCellMPS)::ComplexF64
    T, x0 = transfer_matrix(phi, psi)
    vals, _, _ = eigsolve(T, x0, 1, :LM; ishermitian = false, tol = _transfer_tol,
                          krylovdim = _krylov_dim, maxiter = _krylov_maxiter)
    return complex(vals[1])
end

#################################################################################

"""
    function inner(psi::UnitCellMPS, H::UnitCellMPO, phi::UnitCellMPS)

Returns the value per site of the infinite MPO `H`, a sum of terms such as a Hamiltonian, in
the infinite MPS `psi`. For a Hamiltonian, it is the energy per site. It is computed from the
fixed-point environments of `psi`.

`phi` must be the same state as `psi`: the same object, or a copy with the same tensors.
Otherwise an error is raised, since for two different infinite states the value means nothing
(see `inner(psi, phi)`).

#### Return values:
 - `::Float64`: The value per site: its real part, with a warning if the imaginary part is
   not negligible.
"""
function ITensors.inner(psi::UnitCellMPS, H::UnitCellMPO, phi::UnitCellMPS)::Float64
    fname = "inner"
    L = length(psi)
    same = psi === phi ||
           (length(phi) == L && all(ii -> phi.AL[ii] == psi.AL[ii] && phi.C[ii] == psi.C[ii],
                                    1 : L))
    same || error("`$fname()`: The value of a `UnitCellMPO` needs the same state on both " *
                  "sides !!")
    (length(H) == L && all(ii -> H.sites[ii] == psi.sites[ii], 1 : L)) ||
        error("`$fname()`: The state and the MPO must have the same sites !!")
    _, e = _left_environments(psi, H, nothing; tol = _default_envs_tol)
    return e / L
end

#################################################################################

# An index of a cell of `L` sites in the cell `k` times larger. The cell tag `c=m` becomes
# that of the large cell, `c=fld1(m, k)`. The position tags `n=j` (sites) and `l=b` (links)
# are moved by the sites of the cells before it in the large cell. The id is kept.
function _enlarged_index(i::Index, L::Int, k::Int)::Index
    m = _cell(i)
    isnothing(m) && return i
    j = replacetags(i, _celltag(m), _celltag(fld1(m, k)))
    shift = (mod1(m, k) - 1) * L
    shift == 0 && return j
    for t in tags(i)
        tm = match(r"^([nl])=(\d+)$", string(t))
        isnothing(tm) && continue
        j = replacetags(j, string(t), "$(tm[1])=$(parse(Int, tm[2]) + shift)")
    end
    return j
end

_enlarged_tensor(T::ITensor, L::Int, k::Int)::ITensor =
    replaceinds(T, inds(T) => map(x -> _enlarged_index(x, L, k), inds(T)))

#################################################################################

"""
    function enlarge_cell(psi::UnitCellMPS, k::Int)
    function enlarge_cell(H::UnitCellMPO, k::Int)

Returns the infinite MPS `psi`, or the infinite MPO `H`, with a unit cell `k` times larger
(`k L` sites): the same infinite state or operator, with the cell repeated `k` times.

The indices keep their ids and get the tags of the large cell: the cell tag `c=`, the
positions `n=` of the sites and `l=` of the links. So a state and an MPO enlarged by the same
factor match. The site indices must tell the sites of the cell apart by a tag `n=`, as those
of `siteinds` do.

#### Arguments:
 - `psi::UnitCellMPS` or `H::UnitCellMPO`: The state or the MPO.
 - `k::Int`: The factor.

#### Example:
    psi2 = enlarge_cell(psi, 2)
    H2 = enlarge_cell(H, 2)
    sysenv = UnitCellEnvs(psi2, H2)
"""
function enlarge_cell(psi::UnitCellMPS, k::Int)::UnitCellMPS
    sites = _enlarged_sites("enlarge_cell", psi.sites, k)
    n = length(sites)
    L = length(psi)
    enlarged(A::CellVector) = CellVector([_enlarged_tensor(A[p], L, k) for p = 1 : n])
    return UnitCellMPS(enlarged(psi.AL), enlarged(psi.AR), enlarged(psi.C), sites)
end

function enlarge_cell(H::UnitCellMPO, k::Int)::UnitCellMPO
    sites = _enlarged_sites("enlarge_cell", H.sites, k)
    L = length(H)
    W = CellVector([_enlarged_tensor(H.W[p], L, k) for p = 1 : length(sites)])
    return UnitCellMPO(W, sites, repeat(H.idpos, k), repeat(H.cpos, k), H.maxrange)
end

# The site indices of the cell `k` times larger
function _enlarged_sites(fname::String, sites::Vector{I}, k::Int)::Vector{I} where I <: Index
    k >= 1 || error("`$fname()`: The factor must be positive !!")
    L = length(sites)
    enlarged = I[_enlarged_index(_translate_cell(sites[mod1(p, L)], fld1(p, L) - 1), L, k)
                 for p = 1 : k * L]
    allunique(enlarged) ||
        error("`$fname()`: The site indices need a tag `n=` to tell the sites apart !!")
    return enlarged
end
