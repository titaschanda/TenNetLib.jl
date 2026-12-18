using ITensors
using ITensorMPS
using TenNetLib
using LinearAlgebra
using Random
using Test

ITensors.disable_warn_order()

# A model is a vector of terms `(coefficient, [("Op", site), ...])`.

function opstrings(terms)::OpStrings
    os = OpStrings()
    for (c, ops) in terms
        os += (c, [o[1] => o[2] for o in ops]...)
    end
    return os
end

coupling_model(terms, sites)::CouplingModel = CouplingModel(opstrings(terms), sites)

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

# Dense matrix of the terms on the dense sites `sd`
function ed_matrix(terms, sd::Vector{<:Index})::Matrix
    T = prod(MPO(opsum(terms), sd))
    C = combiner(sd...)
    Cp = combiner(prime.(sd)...)
    return Matrix(matrix(T * C * Cp, combinedind(Cp), combinedind(C)))
end

# Lowest `nev` eigenpairs of the terms, in the sector given by `sector`, a vector of
# `("Op", value)`: the total of the one-site operator "Op" is fixed to `value`.
function ed_lowest(terms, sd::Vector{<:Index}; sector = [], nev::Int = 1, penalty = 100.0)
    H = ed_matrix(terms, sd)
    for (o, q) in sector
        Q = ed_matrix([(1.0, [(o, jj)]) for jj = 1 : length(sd)], sd)
        H += penalty * (Q - q * I)^2
    end
    F = eigen(Hermitian((H + H') / 2))
    return F.values[1 : nev], F.vectors[:, 1 : nev]
end

ed_expect(v::Vector, terms, sd::Vector{<:Index}) = dot(v, ed_matrix(terms, sd) * v)

function heisenberg(N::Int; J2::Float64 = 0.0)
    t = Any[]
    for jj = 1 : N-1
        push!(t, (1.0, [("Sz", jj), ("Sz", jj+1)]),
              (0.5, [("S+", jj), ("S-", jj+1)]), (0.5, [("S-", jj), ("S+", jj+1)]))
    end
    if J2 != 0.0
        for jj = 1 : N-2
            push!(t, (J2, [("Sz", jj), ("Sz", jj+2)]),
                  (J2/2, [("S+", jj), ("S-", jj+2)]), (J2/2, [("S-", jj), ("S+", jj+2)]))
        end
    end
    return t
end

function complex_fermions(N::Int; theta = 0.7)
    t = Any[]
    for jj = 1 : N-1
        push!(t, (-exp(im*theta), [("Cdag", jj), ("C", jj+1)]),
              (-exp(-im*theta), [("Cdag", jj+1), ("C", jj)]),
              (0.5, [("N", jj), ("N", jj+1)]))
    end
    for jj = 1 : N-3
        push!(t, (-0.3im, [("Cdag", jj), ("C", jj+3)]), (0.3im, [("Cdag", jj+3), ("C", jj)]))
    end
    return t
end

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

function graph_from_edges(edges)
    g = Graph{LFTNNode}()
    for (a, b) in edges
        addnode!(g, a)
        addnode!(g, b)
    end
    for (a, b) in edges
        addedge!(g, a, b)
    end
    return g
end

# Energy at the center, for every center of the sweep path, from both StateEnvs
function max_energy_difference(psi, H1, H2)
    se1 = StateEnvs(psi, H1)
    se2 = StateEnvs(psi, H2)
    energy(se, node) = (phi = se.psi[node];
                        scalar(dag(phi) * product(se, phi)) / norm(phi)^2)
    worst = 0.0
    for node in default_sweeppath(psi)
        move_center!(se1, node)
        move_center!(se2, node)
        worst = max(worst, abs(energy(se1, node) - energy(se2, node)))
    end
    return worst
end

test_params() = DMRGParams(; maxdim = [16, 32, 64], nsweeps = [4, 4, 6], cutoff = 1e-14,
                                  noise = [1e-3, 1e-4, 1e-5], noisedecay = 2.0,
                                  disable_noise_after = [4, 4, 3])

ground_state(psi0, H; kwargs...) =
    dmrg1(psi0, H, test_params(); outputlevel = 0, kwargs...)

const ETOL = 1e-8
