
#################################################################################

"""
    struct CouplingModel{T}
        sites::Vector{Index{T}}
        terms::Vector{IDTensors}
    end

A Hamiltonian stored as a list of separate terms, built from an `OpStrings` or from MPOs.
The MPS algorithms take it in place of an `MPO`, and the algorithms of loop-free networks in
place of an `LFTNO` or a `BTTNO`. They apply its terms one at a time, or in parallel threads
(see [`using_threaded_loop`](@ref)).
 - `sites::Vector{Index{T}}`: The site indices.
 - `terms::Vector{IDTensors}`: The terms: `terms[n]` maps the id of each term to its tensor
   on site `n`. The tensors with the same id on different sites form one term.
"""
struct CouplingModel{T}
    sites::Vector{Index{T}}
    terms::Vector{IDTensors}
end

#################################################################################

"""
    function Base.length(model::CouplingModel)

Returns the number of sites of the `CouplingModel`.
"""
Base.length(model::CouplingModel) = length(model.sites)

#################################################################################

"""
    function Base.copy(model::CouplingModel)

Returns a shallow copy of the `CouplingModel`.
"""
Base.copy(model::CouplingModel) = CouplingModel(Base.copy(model.sites), Base.copy(model.terms))

#################################################################################

"""
    function Base.getindex(model::CouplingModel, n)

Returns the terms on site `n`: an `IDTensors` that maps the id of each term to its tensor on
that site. For a range or a vector of sites `n`, returns a vector of them.
"""
Base.getindex(model::CouplingModel, n) = model.terms[n]

#################################################################################

"""
    function ITensorMPS.siteinds(model::CouplingModel)

Returns the site indices of the `CouplingModel`.
"""
ITensorMPS.siteinds(model::CouplingModel) = model.sites

#################################################################################

"""
    function Base.show(io::IO, model::CouplingModel)

Prints the number of sites and of terms of a `CouplingModel`.
"""
function Base.show(io::IO, model::CouplingModel)
    ids = Set{IDType}()
    for ii = 1 : length(model)
        union!(ids, keys(model[ii]))
    end
    print(io, "CouplingModel with ", length(model), " sites and ", length(ids),
          length(ids) == 1 ? " term" : " terms")
end

#################################################################################

# Sums the terms `cmterms` of a `CouplingModel` on the same sites, and compresses the sum by
# SVDs, in chunks of `chunksize` terms, recursively. An empty vector stands for terms that
# cancel: the norm of their sum is at most `Float64_threshold()` times the sum of `scales`.
# The `scales` stand for the norms of the original terms. By default, each is the product of
# the norms of the tensors of its term, which bounds the norm of the term.
function _chunksum_cm_terms(cmterms::Vector2{ITensor},
                            chunksize::Int,
                            maxdim::Int,
                            mindim::Int,
                            cutoff::Float64,
                            svd_alg::String;
                            scales::Vector{Float64} =
                                Float64[prod(ITensors.norm, t) for t in cmterms]
                            )::Vector{ITensor}

    if length(cmterms) <= chunksize
        # A single term is compressed too, so that its links have the same arrows as those of
        # the compressed chunks it is summed with
        summed_cmterms = length(cmterms) == 1 ? copy(cmterms[begin]) : _directsum(cmterms)
        numsites = length(summed_cmterms)
        tol = Float64_threshold() * sum(scales)

        # After the left-to-right pass, the tensor left of bond b is an isometry times
        # sqrt(n_b), with n_b the norm of the singular values at b: the norm of the whole
        # term is n_{N-1} times the product of sqrt(n_b) for b < N-1
        fullnorm = numsites == 1 ? ITensors.norm(summed_cmterms[begin]) : 1.0
        for dir = ["left", "right"]
            if dir == "right" && fullnorm <= tol
                return ITensor[]
            end
            locs = dir == "left" ? (1 : numsites - 1) : reverse(1 : numsites - 1)
            for b in locs

                phi = summed_cmterms[b] * summed_cmterms[b+1]
                uinds = uniqueinds(summed_cmterms[b],
                                   summed_cmterms[b+1])

                U, S, V = svd(phi, uinds;
                              maxdim = maxdim,
                              mindim = mindim,
                              cutoff = cutoff,
                              alg = svd_alg,
                              lefttags = "OpLink",
                              righttags = "OpLink")

                norm = ITensors.norm(S)
                iszero(norm) && return ITensor[]
                dir == "left" && (fullnorm *= b == numsites - 1 ? norm : sqrt(norm))
                S /= norm
                if dir == "left"
                    V *= S
                else
                    U *= S
                end
                summed_cmterms[b] = U * norm^0.5
                summed_cmterms[b+1] = V * norm^0.5
            end
        end
        return summed_cmterms
    else
        chunks = _divide_by_chunksize(collect(1 : length(cmterms)),
                                      chunksize)
        new_cmterms = Vector2{ITensor}(undef, length(chunks))
        # The norms of the original terms of each chunk
        new_scales = Float64[sum(scales[chunk]) for chunk in chunks]

        @threaded_loop for ii = 1 : length(chunks)
            new_cmterms[ii] = _chunksum_cm_terms(cmterms[chunks[ii]],
                                                 chunksize,
                                                 maxdim,
                                                 mindim,
                                                 cutoff,
                                                 svd_alg;
                                                 scales = scales[chunks[ii]])
        end

        keep = .!isempty.(new_cmterms)
        any(keep) || return ITensor[]
        return _chunksum_cm_terms(new_cmterms[keep],
                                  chunksize,
                                  maxdim,
                                  mindim,
                                  cutoff,
                                  svd_alg;
                                  scales = new_scales[keep])
    end
end

#################################################################################

# The terms of the `CouplingModel` of `os` on the site indices `sites`, as one `IDTensors`
# per site. The named arguments are those of `CouplingModel(os, sites)`.
function _initCouplingModel(os::OpStrings{T1},
                            sites::Vector{Index{T2}};
                            merge::Bool = true,
                            maxdim::Int = typemax(Int),
                            mindim::Int = 1,
                            cutoff::Float64 = Float64_threshold(),
                            svd_alg::String = "divide_and_conquer",
                            chunksize::Int = 12
                            )::Vector{IDTensors} where {T1 <: Number, T2}

    # With one term per chunk, the sums in chunks would never end
    chunksize < 2 && error("`CouplingModel()`: `chunksize` must be at least 2 !!")

    numsites::Int = length(sites)
    collected_tensors = Dict{Vector{Int}, Vector2{ITensor}}()
    # Sum of the norms of the terms added on each single site
    onesite_scales = Dict{Vector{Int}, Float64}()

    os = removeIdsZeros(os)

    for term in os
        if minsite(term) < 1 || maxsite(term) > numsites
            error("`CouplingModel()`: Out-of-bounds error in OpStrings !!")
        end
    end

    os = bosonize(os, sites)
    os = mergeterms(os)
    os = removeIdsZeros(os) # Terms may cancel each other after merging

    for term in os

        coeff = coefficient(term)
        # A real coefficient stored as complex must keep the tensors real
        isreal(coeff) && (coeff = real(coeff))
        ops = operators(term)

        positions = Int[x.second for x in ops]
        tensors = ITensor[op(x.first, sites[x.second]) for x in ops]
        signcoeff = sign(coeff)
        abscoeff = abs(coeff)^(1.0/length(term))
        tensors .*= abscoeff
        tensors[begin] *= signcoeff

        _add_oplinks!(tensors)

        if !haskey(collected_tensors, positions)
            collected_tensors[positions] = Vector2{ITensor}()
            push!(collected_tensors[positions], tensors)
            length(positions) == 1 && (onesite_scales[positions] = norm(tensors[begin]))
        else
            if length(positions) == 1
                collected_tensors[positions][begin] .+= tensors
                onesite_scales[positions] += norm(tensors[begin])
            else
                push!(collected_tensors[positions], tensors)
            end
        end
    end

    terms = Vector{IDTensors}(undef, numsites)
    for ii = 1 : numsites
        terms[ii] = IDTensors()
    end

    # Terms on one site are added directly, even with merge = false. A sum below
    # `Float64_threshold()` times the norms of its terms is zero up to rounding.
    filter!(collected_tensors) do (positions, tensors)
        length(positions) != 1 ||
            norm(only(only(tensors))) > Float64_threshold() * onesite_scales[positions]
    end
    if merge
        termdict = Dict{Vector{Int}, Vector{ITensor}}()
        for (positions, tensors) in collected_tensors

            if length(tensors) == 1
                termdict[positions] = tensors[begin]
            else
                termdict[positions] = _chunksum_cm_terms(tensors,
                                                         chunksize,
                                                         maxdim,
                                                         mindim,
                                                         cutoff,
                                                         svd_alg)
            end
        end

        for (positions, tensors) in termdict
            isempty(tensors) && continue
            id = gen_rand_id()
            for ii = 1 : length(positions)
                b = positions[ii]
                terms[b][id] = tensors[ii]
            end
        end
    else
        for positions in keys(collected_tensors)
            for tensors in collected_tensors[positions]
                id = gen_rand_id()
                for ii = 1 : length(positions)
                    b = positions[ii]
                    terms[b][id] = tensors[ii]
                end
            end
        end
    end

    return terms
end

#################################################################################

"""
    function CouplingModel(os::OpStrings,
                           sites::Vector{Index};
                           merge::Bool = true,
                           maxdim::Int = typemax(Int),
                           mindim::Int = 1,
                           cutoff::Float64 = Float64_threshold(),
                           svd_alg::String = "divide_and_conquer",
                           chunksize::Int = 12)

Returns the `CouplingModel` of the operator `os` on the site indices `sites`. The
Jordan-Wigner strings of fermionic operators are added. By default, the terms that act on
the same sites are summed into one term, which is compressed by SVDs (see `merge`).

Vanishing terms are dropped in two steps. First, the terms with the same operators on the
same sites are merged into one term, whose coefficient is the sum of theirs, and a term
whose coefficient is at most `Float64_threshold()` in absolute value is dropped. Second, the
terms on the same sites are dropped if their sum is zero up to rounding, that is, if the
norm of the sum is at most `Float64_threshold()` times the sum of their norms. With
`merge = false`, this second step sums only the terms on one site. If no term remains, an
error is raised.

#### Named arguments and their default values:
 - `merge::Bool = true`: Whether to merge the terms that act on the same sites into one term
   of larger bond dimension. With `false`, the terms with different operators are kept
   apart, each with bond dimension one, but the terms on one site are still summed.
 - `maxdim::Int = typemax(Int)`: Maximum bond dimension of the merged terms.
 - `mindim::Int = 1`: Minimum bond dimension of the merged terms.
 - `cutoff::Float64 = Float64_threshold()`: Cutoff of the SVDs that compress the merged
   terms.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.
 - `chunksize::Int = 12`: Terms on the same sites are summed and compressed in chunks of
   this size, which must be at least `2`.

#### Example:
    sites = siteinds("S=1/2", N; conserve_qns = true)

    os = OpStrings()
    for j = 1 : N - 1
        os += 1.0, "Sz" => j, "Sz" => j + 1
        os += 0.5, "S+" => j, "S-" => j + 1
        os += 0.5, "S-" => j, "S+" => j + 1
    end

    H = CouplingModel(os, sites)

    # used as an MPO would be
    energy, psi = dmrg2(psi0, H, params)
"""
function CouplingModel(os::OpStrings{T1},
                       sites::Vector{Index{T2}};
                       merge::Bool = true,
                       maxdim::Int = typemax(Int),
                       mindim::Int = 1,
                       cutoff::Float64 = Float64_threshold(),
                       svd_alg::String = "divide_and_conquer",
                       chunksize::Int = 12
                       )::CouplingModel{T2} where {T1 <: Number, T2}

    terms = _initCouplingModel(os, sites;
                               merge,
                               maxdim,
                               mindim,
                               cutoff,
                               svd_alg,
                               chunksize
                               )
    # Checked after the Jordan-Wigner strings, with which terms may cancel each other
    if all(isempty, terms)
        error("`CouplingModel()`: No non-zero term in OpStrings !!")
    end
    return CouplingModel(sites, terms)
end

CouplingModel(os::OpStrings, sites::Vector{Index}; kwargs...)::CouplingModel =
    CouplingModel(os, _concrete_inds("CouplingModel", sites); kwargs...)

#################################################################################

"""
    function CouplingModel(os::OpStrings,
                           mpo::MPO;
                           merge::Bool = true,
                           maxdim::Int = typemax(Int),
                           mindim::Int = 1,
                           cutoff::Float64 = Float64_threshold(),
                           svd_alg::String = "divide_and_conquer",
                           chunksize::Int = 12)

Returns the `CouplingModel` of the sum of the operator `os` and the `MPO` `mpo`. The terms
of `os` are built on the sites of `mpo`, as in `CouplingModel(os, sites)`. The MPO is kept
as one more term.

#### Named arguments and their default values:
They apply to the terms of `os` only.
 - `merge::Bool = true`: Whether to merge the terms that act on the same sites into one term
   of larger bond dimension. With `false`, the terms with different operators are kept
   apart, each with bond dimension one, but the terms on one site are still summed.
 - `maxdim::Int = typemax(Int)`: Maximum bond dimension of the merged terms.
 - `mindim::Int = 1`: Minimum bond dimension of the merged terms.
 - `cutoff::Float64 = Float64_threshold()`: Cutoff of the SVDs that compress the merged
   terms.
 - `svd_alg::String = "divide_and_conquer"`: SVD algorithm, as in `svd` of ITensors.
 - `chunksize::Int = 12`: Terms on the same sites are summed and compressed in chunks of
   this size, which must be at least `2`.

#### Example:
    # os_zz, os_flip: OpStrings of the Sz Sz terms and of the spin-flip terms
    H_zz = MPO(os_zz, sites)
    H = CouplingModel(os_flip, H_zz)
"""
function CouplingModel(os::OpStrings{T1},
                       mpo::MPO;
                       merge::Bool = true,
                       maxdim::Int = typemax(Int),
                       mindim::Int = 1,
                       cutoff::Float64 = Float64_threshold(),
                       svd_alg::String = "divide_and_conquer",
                       chunksize::Int = 12
                       )::CouplingModel where {T1 <: Number}

    sites = dag.(siteinds(first, mpo; plev = 0))
    numsites = length(sites)
    terms = _initCouplingModel(os, sites;
                               merge,
                               maxdim,
                               mindim,
                               cutoff,
                               svd_alg,
                               chunksize
                               )

    mpo = replacetags(linkinds, mpo, "Link", "OpLink")
    id = gen_rand_id()
    for b = 1 : numsites
        terms[b][id] = mpo[b]
    end

    return CouplingModel(sites, terms)
end

#################################################################################

"""
    function CouplingModel(mpos::MPO...)

Returns the `CouplingModel` of the sum of the MPOs `mpos`, each kept as one term. The MPOs
must have the same sites, and either all of them or none have QNs. The terms can be applied
in parallel threads (see [`using_threaded_loop`](@ref)).

#### Example:
    # os_zz, os_flip: OpStrings of the Sz Sz terms and of the spin-flip terms
    H_zz = MPO(os_zz, sites)
    H_flip = MPO(os_flip, sites)
    H = CouplingModel(H_zz, H_flip)
"""
function CouplingModel(mpos::MPO...)::CouplingModel

    sites = dag.(siteinds(first, first(mpos); plev = 0))
    if !all(mpo -> dag.(siteinds(first, mpo; plev = 0)) == sites, mpos)
        error("`CouplingModel()`: The MPOs have different sites !!")
    end
    # `==` of `Index` ignores the QNs
    if !all(mpo -> hasqns(mpo) == hasqns(first(mpos)), mpos)
        error("`CouplingModel()`: Only some of the MPOs have QNs !!")
    end

    numsites = length(sites)
    terms::Vector{IDTensors} = Vector{IDTensors}(undef, numsites)
    for ii = 1 : numsites
        terms[ii] = IDTensors()
    end

    for mpo in mpos
        mpo = replacetags(linkinds, mpo, "Link", "OpLink")
        id = gen_rand_id()
        for b = 1 : numsites
            terms[b][id] = mpo[b]
        end
    end

    return CouplingModel(sites, terms)
end

#################################################################################
