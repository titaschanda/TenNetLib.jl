# Models, exact references and small utilities shared by the test files.
#
# A model is a vector of terms `(coefficient, [("Op", site), ...])`. The exact references
# are built from these terms with `OpSum` and `MPO` of ITensorMPS, independently of the code
# under test, and compared in the basis of `combiner(sd...)` on the dense sites `sd`.

using ITensors
using ITensorMPS
using TenNetLib
using LinearAlgebra
using Random
using Test

import TenNetLib: position!, product, invalidate_env!

ITensors.disable_warn_order()

const TNL = TenNetLib

# Tolerance of energies of converged calculations
const ETOL = 1e-8

#################################################################################
# Models

function heisenberg(N::Int; J2::Float64 = 0.0)
    t = Any[]
    for jj = 1 : N - 1
        push!(t, (1.0, [("Sz", jj), ("Sz", jj + 1)]),
              (0.5, [("S+", jj), ("S-", jj + 1)]), (0.5, [("S-", jj), ("S+", jj + 1)]))
    end
    if J2 != 0.0
        for jj = 1 : N - 2
            push!(t, (J2, [("Sz", jj), ("Sz", jj + 2)]),
                  (J2 / 2, [("S+", jj), ("S-", jj + 2)]), (J2 / 2, [("S-", jj), ("S+", jj + 2)]))
        end
    end
    return t
end

# Heisenberg chain with a field on site 1, which removes the degeneracies
heisenberg_field(N::Int; h::Float64 = 0.7) =
    push!(heisenberg(N; J2 = 0.2), (h, [("Sz", 1)]))

# Spin-1/2 couplings decaying as 1/r^alpha, and a uniform field
function long_range(N::Int; alpha = 2.0, field = 0.3)
    t = Any[]
    for ii = 1 : N - 1, jj = ii + 1 : N
        J = 1.0 / (jj - ii)^alpha
        push!(t, (J, [("Sz", ii), ("Sz", jj)]), (J / 2, [("S+", ii), ("S-", jj)]),
              (J / 2, [("S-", ii), ("S+", jj)]))
    end
    for ii = 1 : N
        push!(t, (field, [("Sz", ii)]))
    end
    return t
end

# Spinless fermions with complex hopping to the nearest and the third neighbors
function complex_fermions(N::Int; theta = 0.7)
    t = Any[]
    for jj = 1 : N - 1
        push!(t, (-exp(im * theta), [("Cdag", jj), ("C", jj + 1)]),
              (-exp(-im * theta), [("Cdag", jj + 1), ("C", jj)]),
              (0.5, [("N", jj), ("N", jj + 1)]))
    end
    for jj = 1 : N - 3
        push!(t, (-0.3im, [("Cdag", jj), ("C", jj + 3)]), (0.3im, [("Cdag", jj + 3), ("C", jj)]))
    end
    return t
end

# Hubbard chain. With `longrange = true`, hopping to every neighbor, decaying with the
# distance and with the complex phase `phase`, and pair hopping to the second neighbor.
function hubbard(N::Int; U = 4.0, phase = 0.0, longrange::Bool = false)
    t = Any[]
    for ii = 1 : N - 1, jj = ii + 1 : N, (a, b) in (("Cdagup", "Cup"), ("Cdagdn", "Cdn"))
        (longrange || jj == ii + 1) || continue
        c = longrange ? -0.7 / (jj - ii) * exp(im * phase * (ii + jj)) : -exp(im * phase)
        push!(t, (c, [(a, ii), (b, jj)]), (conj(c), [(a, jj), (b, ii)]))
    end
    for ii = 1 : N
        push!(t, (U, [("Nupdn", ii)]))
    end
    if longrange
        for ii = 1 : N - 2
            push!(t, (0.3, [("Cdagup", ii), ("Cdagdn", ii), ("Cdn", ii + 2), ("Cup", ii + 2)]),
                  (0.3, [("Cdagup", ii + 2), ("Cdagdn", ii + 2), ("Cdn", ii), ("Cup", ii)]))
        end
    end
    return t
end

function bose_hubbard(N::Int)
    t = Any[]
    for jj = 1 : N - 1
        push!(t, (-1.0, [("Adag", jj), ("A", jj + 1)]), (-1.0, [("Adag", jj + 1), ("A", jj)]))
    end
    for jj = 1 : N
        push!(t, (1.0, [("N", jj), ("N", jj)]), (-1.0, [("N", jj)]))
    end
    return t
end

# Transverse-field Ising chain: no conserved QN
ising(N::Int; J = 1.0, h = 0.45) =
    vcat(Any[(-J, [("Sz", jj), ("Sz", jj + 1)]) for jj = 1 : N - 1],
         Any[(-h, [("Sx", jj)]) for jj = 1 : N])

#################################################################################
# Conversions

function opstrings(terms)::OpStrings
    os = OpStrings()
    for (c, ops) in terms
        os += (c, [o[1] => o[2] for o in ops]...)
    end
    return os
end

function opsum(terms)::OpSum
    q = OpSum()
    for (c, ops) in terms
        args = Any[c]
        for o in ops
            push!(args, o[1], o[2])
        end
        q += Tuple(args)
    end
    return q
end

coupling_model(terms, sites; kwargs...)::CouplingModel =
    CouplingModel(opstrings(terms), sites; kwargs...)

#################################################################################
# CAMPS

# A random circuit of `K` gates on `N` sites, with class names and products of standard gates
function random_circuit(N::Int, K::Int)::CliffordCircuit
    tokens = ["Id", "H1", "H2", "S1", "S2", "CX12", "CX21", "CZ", "SWAP", "iSWAP"]
    c = CliffordCircuit()
    for _ = 1 : K
        name = rand() < 0.5 ? rand(TNL._clifford_class_names) :
            join(rand(tokens, rand(1 : 4)), " * ")
        push!(c, rand(1 : N - 1) => name)
    end
    return c
end

# The cluster model: its ground state is a stabilizer state
function cluster(N::Int)::OpStrings
    os = OpStrings()
    os += (-1.0, "X" => 1, "Z" => 2)
    os += (-1.0, "Z" => N - 1, "X" => N)
    for jj = 2 : N - 1
        os += (-1.0, "Z" => jj - 1, "X" => jj, "Z" => jj + 1)
    end
    return os
end

# The MPS part `C |ψ>` of `|ψ>`, without truncation
frame(C::CliffordCircuit, psi::MPS) = apply(C, psi; cutoff = 1e-15)

#################################################################################
# Exact references

# Dense matrix of the terms, from the MPO of ITensorMPS, on the dense sites `sd`
function exact_matrix(terms, sd::Vector{<:Index})::Matrix
    W = prod(MPO(opsum(terms), sd))
    C = combiner(sd...)
    Cp = combiner(prime.(sd)...)
    return Matrix(matrix(W * C * Cp, combinedind(Cp), combinedind(C)))
end

# The basis states in which the total of each one-site operator of `sector`, a vector of
# `("Op", value)` with diagonal operators, is `value`
function sector_indices(sd::Vector{<:Index}, sector)::Vector{Int}
    idx = collect(1 : prod(dim, sd))
    for (o, q) in sector
        d = real(diag(exact_matrix([(1.0, [(o, jj)]) for jj = 1 : length(sd)], sd)))
        filter!(i -> abs(d[i] - q) < 1e-8, idx)
    end
    return idx
end

# The `nev` lowest eigenpairs of the terms in a sector, the vectors in the whole space
function exact_lowest(terms, sd::Vector{<:Index}; sector = [], nev::Int = 1)
    H = exact_matrix(terms, sd)
    norm(H - H') < 1e-12 * norm(H) || error("`exact_lowest()`: The terms are not Hermitian !!")
    idx = sector_indices(sd, sector)
    F = eigen(Hermitian(H[idx, idx]))
    vecs = zeros(ComplexF64, size(H, 1), nev)
    vecs[idx, :] = F.vectors[:, 1 : nev]
    return F.values[1 : nev], vecs
end

expectation(v::Vector, terms, sd::Vector{<:Index}) =
    dot(v, exact_matrix(terms, sd) * v) / dot(v, v)

# The state as a vector, in the order of its sites, without QNs
function statevector(psi::MPS)::Vector
    X = ITensor(1.0)
    for n = 1 : length(psi)
        X *= removeqns(psi[n])
    end
    sd = removeqns.(siteinds(psi))
    C = combiner(sd...)
    return Vector(array(X * C, combinedind(C)))
end

function statevector(psi::AbstractLFTN)::Vector
    X = ITensor(1.0)
    for node in nodes_from_bfs(psi.graph, minimum(psi.graph.nodes))
        X *= removeqns(psi[node])
    end
    for q in filter(hastags("QN"), inds(X))
        X *= onehot(q => 1)
    end
    sd = removeqns.(siteinds(psi))
    C = combiner(sd...)
    return Vector(array(X * C, combinedind(C)))
end

# |<a|b>| / (|a| |b|)
fidelity(a::Vector, b::Vector) = abs(dot(a, b)) / (norm(a) * norm(b))

relerr(a, b) = norm(a - b) / norm(b)

# Von Neumann entropy of the probabilities `p`
entropy_of(p) = -sum(x -> x > 0 ? x * log(x) : 0.0, p)

# Squared Schmidt values of the vector `v` between the sites `A` and the others
function schmidt_weights(v::Vector, sd::Vector{<:Index}, A::Vector{Int})::Vector{Float64}
    X = itensor(v, sd...)       # `combiner(sd...)` runs fastest over the first site
    _, S, _ = svd(X, sd[A]...)
    return sort(diag(array(S)) .^ 2; rev = true)
end

#################################################################################
# Graphs

function graph_from_edges(edges)::LFTNGraph{LFTNNode}
    g = LFTNGraph{LFTNNode}()
    for (a, b) in edges
        addnode!(g, a)
        addnode!(g, b)
    end
    for (a, b) in edges
        addedge!(g, a, b)
    end
    return g
end

# The sites on the side of `link.first` of a link of a network
function side_sites(psi::AbstractLFTN, link::LFTNLink)::Vector{Int}
    seen = Set([link.first])
    stack = [link.first]
    while !isempty(stack)
        n = pop!(stack)
        for x in psi.graph[n]
            (x == link.second || x in seen) && continue
            push!(seen, x)
            push!(stack, x)
        end
    end
    return sort(vcat([psi.nodesites[n] for n in seen]...))
end

#################################################################################
# A user-defined environment of a network: another environment shifted by a constant

struct ShiftedTreeEnv{E} <: AbstractLFTNProjEnv
    PH::E
    shift::Float64
end
Base.copy(P::ShiftedTreeEnv) = ShiftedTreeEnv(copy(P.PH), P.shift)
position!(P::ShiftedTreeEnv, psi::AbstractLFTN, node::LFTNNode) = (position!(P.PH, psi, node); P)
product(P::ShiftedTreeEnv, psi::AbstractLFTN, v::ITensor) = product(P.PH, psi, v) + P.shift * v
invalidate_env!(P::ShiftedTreeEnv, link::LFTNLink) = (invalidate_env!(P.PH, link); P)
invalidate_env!(P::ShiftedTreeEnv) = (invalidate_env!(P.PH); P)

#################################################################################
# Small calculations

# A state of the sites `s` with full bond dimensions (in the sector `flux` for QN sites),
# for which one-site TDVP is exact
function full_mps(s::Vector{<:Index}; flux = QN("Sz", 0))::MPS
    A = hasqns(s) ? random_itensor(flux, s...) : random_itensor(s...)
    return MPS(A / norm(A), s; cutoff = 0.0)
end

# DMRG in three stages, with noise, which converges for the small systems of the tests
dmrg_params() = DMRGParams(; maxdim = [16, 32, 64], nsweeps = [4, 4, 6], cutoff = 1e-14,
                           noise = [1e-3, 1e-4, 1e-5], noisedecay = 2.0,
                           disable_noise_after = [4, 4, 3])

# The ground state of a network, with single-site DMRG
ground_state(psi0, H; kwargs...) = dmrg1(psi0, H, dmrg_params(); outputlevel = 0, kwargs...)

# Energy at the orthogonality center of a `StateEnvs` of a network
function center_energy(sysenv::StateEnvs)::Float64
    phi = sysenv.psi[orthocenter(sysenv.psi)]
    return real(scalar(dag(phi) * product(sysenv, phi))) / norm(phi)^2
end

# What `f()` prints
function printed(f::Function)::String
    return mktemp() do path, io
        redirect_stdout(f, io)
        flush(io)
        read(path, String)
    end
end

# Total weight of `v` for each value of the charge of the sites `A`, where `charge(n, k)` is
# the charge of the `k`-th state of site `n`
function charge_weights(v::Vector, sd::Vector{<:Index}, A::Vector{Int},
                        charge::Function)::Dict{Int, Float64}
    w = Dict{Int, Float64}()
    for (i, I) in enumerate(CartesianIndices(Tuple(dim.(sd))))
        q = sum(n -> charge(n, I[n]), A; init = 0)
        w[q] = get(w, q, 0.0) + abs2(v[i])
    end
    return w
end

# Twice the Sz of the states "Up" and "Dn" of a spin 1/2
spin_charge(n::Int, k::Int) = k == 1 ? 1 : -1

# The number of particles and twice the Sz of the states "Emp", "Up", "Dn" and "UpDn" of an
# electron
electron_number(n::Int, k::Int) = (0, 1, 1, 2)[k]
electron_spin(n::Int, k::Int) = (0, 1, -1, 0)[k]

# Whether every field of `x` has a concrete type, or a union of concrete types (as
# `Union{Nothing, ITensor}`); with `inner`, also the fields of the fields named in `inner`
function concrete_fields(x; inner::Tuple = ())::Bool
    concrete(F) = isconcretetype(F) || (F isa Union && all(isconcretetype, Base.uniontypes(F)))
    all(concrete, fieldtypes(typeof(x))) || return false
    return all(f -> concrete_fields(getfield(x, f)), inner)
end

# The bond dimensions of the links of a network or of an operator with the structure of one,
# sorted
linkdims_of(x::Union{AbstractLFTN, AbstractLFTNO})::Vector{Int} =
    sort([dim(commonind(x.tensors[a], x.tensors[b])) for a in x.graph.nodes for b in x.graph[a]
          if a < b])

#################################################################################
# Unit-cell (infinite) MPS: exact energies per site, models (each term once, with its first
# site in the cell), cells of tensors, and values computed by brute force

# Transverse-field Ising chain H = -sum Z Z - h sum X (Pauli matrices)
function ising_energy(h; n = 200_000)
    ks = range(-pi, pi; length = n + 1)[1 : n]
    return -sum(k -> sqrt(1 + h^2 + 2 * h * cos(k)), ks) / n
end

# Bessel functions from their integral representation (trapezoid rule on a periodic integrand)
function besselj_int(n, x; M = 400)
    tau = range(0, pi; length = M + 1)
    f = [cos(n * t - x * sin(t)) for t in tau]
    return (sum(f) - (f[1] + f[end]) / 2) / M
end

# Lieb-Wu: Hubbard chain at half filling (t = 1), U > 0
function lieb_wu(U; wmax = 60.0, M = 60_000)
    h = wmax / M
    s = 0.0
    for j = 1 : M
        w = (j - 0.5) * h
        s += besselj_int(0, w) * besselj_int(1, w) / (w * (1 + exp(w * U / 2)))
    end
    return -4 * s * h
end

function ising_os(L, h)
    os = OpStrings()
    for j = 1 : L
        os += -1.0, "Z" => j, "Z" => j + 1
        os += -h, "X" => j
    end
    return os
end

# Ising with the Sz parity conserved: -sum 4 Sx Sx - 2h sum Sz (the spectrum of ising_os)
function ising_parity_os(L, h)
    os = OpStrings()
    for j = 1 : L
        os += -4.0, "Sx" => j, "Sx" => j + 1
        os += -2.0 * h, "Sz" => j
    end
    return os
end

function heisenberg_os(L; J = [1.0], field = 0.0)
    os = OpStrings()
    for j = 1 : L, (r, Jr) in enumerate(J)
        os += Jr, "Sz" => j, "Sz" => j + r
        os += 0.5 * Jr, "S+" => j, "S-" => j + r
        os += 0.5 * Jr, "S-" => j, "S+" => j + r
    end
    field != 0 && for j = 1 : L
        os += (field, "Sz" => j)
    end
    return os
end

# XX chain: sum (Sx Sx + Sy Sy); e = -1/pi
function xx_os(L)
    os = OpStrings()
    for j = 1 : L
        os += 0.5, "S+" => j, "S-" => j + 1
        os += 0.5, "S-" => j, "S+" => j + 1
    end
    return os
end

# AKLT: sum S.S + (S.S)^2 / 3 (S = 1); e = -2/3, an exact MPS of bond dimension 2
function aklt_os(L)
    pair = [(1.0, "Sz", "Sz"), (0.5, "S+", "S-"), (0.5, "S-", "S+")]
    os = OpStrings()
    for j = 1 : L
        for (c, a, b) in pair
            os += c, a => j, b => j + 1
        end
        for (c1, a1, b1) in pair, (c2, a2, b2) in pair
            os += c1 * c2 / 3, a1 => j, a2 => j, b1 => j + 1, b2 => j + 1
        end
    end
    return os
end

function hubbard_os(L, t, U)
    os = OpStrings()
    for j = 1 : L, (r, tr) in enumerate(t), s in ("up", "dn")
        tr == 0 && continue
        os += -tr, "Cdag$s" => j, "C$s" => j + r
        os += -tr, "Cdag$s" => j + r, "C$s" => j
    end
    U != 0 && for j = 1 : L
        os += (U, "Nupdn" => j)
    end
    return os
end

# A random cell of tensors with the given link spaces (`nothing`: dense, dimension `chi`)
function random_cell(sites, linkspaces, chi, elt)
    L = length(sites)
    links = [isnothing(linkspaces) ? Index(chi; tags = "Link,c=1,l=$ii") :
             Index(linkspaces[ii]; tags = "Link,c=1,l=$ii") for ii = 1 : L]
    A = ITensor[]
    for ii = 1 : L
        lprev = ii == 1 ? TNL._translate_cell(links[L], -1) : links[ii - 1]
        push!(A, random_itensor(elt, lprev, sites[ii], dag(links[ii])))
    end
    return CellVector(A)
end

# Link spaces of an irreducible random Sz cell: sectors spaced by the step of the site charges
function sz_linkspaces(sites, states; width = 2, mult = 2)
    L = length(sites)
    acc = cumsum([ITensors.val(flux(state(sites[ii], states[ii])), "Sz") for ii = 1 : L])
    q1 = [first(p) for p in space(sites[1])]
    step = abs(ITensors.val(q1[1] - q1[2], "Sz"))
    return [[QN("Sz", acc[ii] + d * step) => mult for d in -width : width] for ii = 1 : L]
end

# The AKLT state (S = 1), cell of L sites; with Sz conserved the links carry Sz = +-1/2
# (the transposed matrices, i.e. the reflected state, which is again the AKLT state)
function aklt_cell(sites)
    L = length(sites)
    qn = hasqns(sites[1])
    links = [qn ? Index([QN("Sz", 1) => 1, QN("Sz", -1) => 1]; tags = "Link,c=1,l=$ii") :
             Index(2; tags = "Link,c=1,l=$ii") for ii = 1 : L]
    sp = [0 1; 0 0]; sm = [0 0; 1 0]; sz = [1 0; 0 -1]
    mats = qn ? Dict(1 => sqrt(2 / 3) * sm, 2 => -sqrt(1 / 3) * sz, 3 => -sqrt(2 / 3) * sp) :
                Dict(1 => sqrt(2 / 3) * sp, 2 => -sqrt(1 / 3) * sz, 3 => -sqrt(2 / 3) * sm)
    A = ITensor[]
    for ii = 1 : L
        lprev = ii == 1 ? TNL._translate_cell(links[L], -1) : links[ii - 1]
        T = ITensor(Float64, lprev, sites[ii], dag(links[ii]))
        for k = 1 : 3, a = 1 : 2, b = 1 : 2
            v = mats[k][a, b]
            v != 0 && (T[lprev => a, sites[ii] => k, dag(links[ii]) => b] = v)
        end
        push!(A, T)
    end
    return CellVector(A)
end

# <psi| ops |psi> for operators on sites of the infinite chain, from C[j1-1] AR[j1] ... AR[jk]
function expect_ops(psi, ops)
    L = length(psi)
    j1 = minimum(x -> x.second, ops)
    jk = maximum(x -> x.second, ops)
    opat = Dict{Int, String}()
    for (name, n) in ops
        opat[n] = haskey(opat, n) ? opat[n] * " * " * name : name
    end
    C = psi.C[j1 - 1]
    r = only(commoninds(C, psi.AR[j1]))
    E = C * prime(dag(C), r)
    for n = j1 : jk
        A = psi.AR[n]
        s = TNL._translate_cell(psi.sites[mod1(n, L)], fld1(n, L) - 1)
        lft = only(commoninds(A, psi.AR[n - 1]))
        rgt = only(commoninds(A, psi.AR[n + 1]))
        links = n == jk ? (lft,) : (lft, rgt)
        if haskey(opat, n)
            E = E * A * op(opat[n], s) * prime(dag(A), (links..., s))
        else
            E = E * A * prime(dag(A), links)
        end
    end
    return scalar(E)
end

# Energy per cell of a bosonic `os` (no Jordan-Wigner strings) by brute force
energy_per_cell(psi, os) = sum(t -> t.coeff * expect_ops(psi, t.ops), os)

# The same for fermionic terms: each term with its Jordan-Wigner strings (`bosonize`, on the
# sites of the chain taken modulo L)
function energy_per_cell_fermions(psi, os)
    L = length(psi)
    e = zero(ComplexF64)
    for term in os
        ext = [psi.sites[mod1(n, L)] for n = 1 : maximum(x -> x.second, term.ops)]
        b = bosonize(term, ext)
        e += b.coeff * expect_ops(psi, b.ops)
    end
    return e
end

# The window of sites 1..n of an infinite MPO, from the identity channel on the left to the
# complete channel on the right: the sum of the terms inside the window
function window_operator(H::UnitCellMPO, n::Int)
    L = length(H)
    w0 = dag(TNL._held(H.W[1], only(commoninds(H.W[1], H.W[0]))))
    T = onehot(w0 => H.idpos[L])
    for k = 1 : n
        T *= H.W[k]
    end
    wn = only(commoninds(H.W[n], H.W[n + 1]))
    return T * onehot(dag(wn) => H.cpos[mod1(n, L)])
end

# The same from a finite MPO of the translated terms inside the window
function window_reference(os, sites, n::Int)
    L = length(sites)
    wsites = [TNL._translate_cell(sites[mod1(m, L)], fld1(m, L) - 1) for m = 1 : n]
    osw = OpStrings()
    for term in os, k = 0 : n
        ops = [name => j + k * L for (name, j) in term.ops]
        all(x -> 1 <= x.second <= n, ops) && push!(osw, OpString(ComplexF64(term.coeff), ops))
    end
    return prod(MPO(osw, wsites))
end

# ‖A' A - 1‖ on the link `l` of a canonical tensor
function isometry_error(A::ITensor, l::Index)
    T = A * prime(dag(A), l)
    li = only(commoninds(T, A))
    return norm(T - denseblocks(delta(li, dag(li)')))
end

# Largest isometry errors of the AL (right link) and AR (left link) of a state
function canonical_errors(psi)
    errL = maximum(ii -> isometry_error(psi.AL[ii], TNL._shared_ind("t", psi.AL[ii], psi.C[ii])),
                   1 : length(psi))
    errR = maximum(ii -> isometry_error(psi.AR[ii], TNL._shared_ind("t", psi.AR[ii],
                                                                     psi.AR[ii - 1])),
                   1 : length(psi))
    return max(errL, errR)
end

# `f()` with the warnings and other messages on stderr discarded
noerr(f) = redirect_stderr(f, devnull)

# The energy per site and the Galerkin error of the state of `sysenv`
final(sysenv) = (sysenv.energy / length(sysenv.psi), galerkin_error(sysenv))
