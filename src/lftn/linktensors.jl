#################################################################################

# Internal environment of a sum of terms (`CouplingModel` or a product of operators).
#
# Each link holds the terms contracted on the side of the link away from `center`, indexed
# by the id of the term. Completed terms are summed into one tensor with a new id.
# `centerterms` caches, for the current center, the tensors of each term at the center.
mutable struct _LinkTensors <: _AbstractLinkEnv
    tensors::Dict{LFTNLink, IDTensors}
    center::LFTNNode
    centerterms::Union{Nothing, Vector{Vector{ITensor}}}
end

Base.copy(env::_LinkTensors) =
    _LinkTensors(Base.copy(env.tensors), env.center, env.centerterms)

_reset_cache!(env::_LinkTensors) = (env.centerterms = nothing)

#################################################################################

function _collect_link_tensors(env::_LinkTensors,
                               links::Vector{LFTNLink})::Dict{IDType, Vector{ITensor}}
    idtens = Dict{IDType, Vector{ITensor}}()
    for link in links
        if haskey(env.tensors, link)
            for term in env.tensors[link]
                if !haskey(idtens, term.first)
                    idtens[term.first] = ITensor[term.second]
                else
                    push!(idtens[term.first], term.second)
                end
            end
        end
    end
    return idtens
end

#################################################################################

# Computes the link from `node` toward the neighboring `nextnode`
function _compute_link!(env::_LinkTensors, psi::AbstractLFTN,
                        node::LFTNNode, nextnode::LFTNNode)::Nothing
    phi = psi[node]
    env.tensors[LFTNLink(node, nextnode)] =
        _link_tensor(env, psi, node, nextnode, phi, commonind(phi, psi[nextnode]))
    return nothing
end

#################################################################################

# The terms of the side of `node`, toward `nextnode`, with the tensor `phi` at `node` and its
# index `nextind` toward `nextnode`
function _link_tensor(env::_LinkTensors, psi::AbstractLFTN, node::LFTNNode,
                      nextnode::LFTNNode, phi::ITensor, nextind::Index)::IDTensors

    _, prev_links = _get_links(psi, node, nextnode)
    idtens = _collect_link_tensors(env, prev_links)

    terms = IDTensors()
    local_tensor = ITensor()
    idkeys = collect(keys(idtens))

    using_threaded_loop() && (mutex = Threads.SpinLock())
    @threaded_loop for id in idkeys
        inds_to_prime = typeof(nextind)[commonind(phi, x) for x in idtens[id]]
        push!(inds_to_prime, nextind)
        phidag = dag(prime(phi, inds_to_prime))

        phidag = ITensors.contract(phidag,
                                   idtens[id]...;
                                   sequence = ITensors.default_sequence())
        phidag *= phi

        if using_threaded_loop()
            lock(mutex) do
                if order(phidag) > 2
                    terms[id] = phidag
                else
                    local_tensor += phidag
                end
            end
        else
            if order(phidag) > 2
                terms[id] = phidag
            else
                local_tensor += phidag
            end
        end
    end

    if order(local_tensor) != 0
        terms[gen_rand_id()] = local_tensor
    end
    return terms
end

#################################################################################

# Returns the product of the terms with `v` at the orthogonality center of `psi`
function product(env::_LinkTensors, psi::AbstractLFTN, v::ITensor)::ITensor

    _check_center(env, psi)
    if isnothing(env.centerterms)
        _ensure_center!(env, psi)
        idtens = _collect_link_tensors(env, _get_links(psi, env.center))
        env.centerterms = collect(values(idtens))
    end
    centerterms = env.centerterms

    sum_tensor = ITensor()

    using_threaded_loop() && (mutex = Threads.SpinLock())
    @threaded_loop for tens in centerterms

        Hv = ITensors.contract(v, tens...;
                               sequence = ITensors.default_sequence())

        if using_threaded_loop()
            lock(mutex) do
                sum_tensor += noprime(Hv)
            end
        else
            sum_tensor += noprime(Hv)
        end
    end

    if order(sum_tensor) != order(v)
        error(
            string(
                "`product()`: The order of the product P*v ",
                "is not equal to the order of the ITensor v, ",
                "this is probably due to an index mismatch !!"
            ),
        )
    end

    return sum_tensor
end

#################################################################################

# Environment of the terms of a `CouplingModel`. The network and the terms must both have QNs
# or both not.
function _LinkTensors(psi::AbstractLFTN, M::CouplingModel)::_LinkTensors

    if siteinds(psi) != siteinds(M)
        error("`LFTNProjCouplingModel()`: The network and `CouplingModel` have different " *
              "site indices !!")
    end
    if !hasnode(psi, orthocenter(psi))
        error("`LFTNProjCouplingModel()`: The network does not have an orthogonality " *
              "center !!")
    end

    _check_qns("LFTNProjCouplingModel", hasqns(psi), hasqns(siteinds(M)),
               "the network and the `CouplingModel`")
    tensors = Dict{LFTNLink, IDTensors}()
    for n = 1 : numsites(psi)
        length(M[n]) == 0 && continue
        terms = M[n]
        # A `CouplingModel` whose terms were changed by hand
        if any(x -> hasqns(x) != hasqns(psi), values(terms))
            error(string("`LFTNProjCouplingModel()`: Only one of the network and some terms ",
                         "of the `CouplingModel` at site $n has QNs !!"))
        end
        tensors[LFTNLink((0, n), sitenode(psi, n))] = terms
    end

    return _LinkTensors(tensors, orthocenter(psi), nothing)
end

#################################################################################

# Environment of a product of single-site operators, used by `measure`. The operators and the
# network must both have QNs or both be dense.
function _LinkTensors(psi::AbstractLFTN, optens::Vector{ITensor})::_LinkTensors

    if !hasnode(psi, orthocenter(psi))
        error("`measure()`: The network does not have an orthogonality center !!")
    end

    #************************************************************

    oppairs = Vector{Pair{ITensor, Int}}()
    for o in optens
        pos = findsite(psi, o)
        pass = !isnothing(pos) && hasind(o, siteind(psi, pos)) &&
            hasind(o, siteind(psi, pos)') && ndims(o) == 2
        if !pass
            error("`measure()`: Error in operator tensors !!")
        end
        push!(oppairs, o => pos)
    end
    sort!(oppairs, by = x -> x.second)

    #************************************************************

    opdict = Dict{Int, ITensor}()
    for o in oppairs
        if !haskey(opdict, o.second)
            opdict[o.second] = o.first
        else
            opdict[o.second] = prime(opdict[o.second])
            opdict[o.second] *= o.first
            opdict[o.second] = mapprime(opdict[o.second], 2, 1)
        end
    end

    positions = sort(collect(keys(opdict)))
    for ii = 2 : length(positions)
        dummyindex = hasqns(psi) ?
            Index(QN() => 1; tags = "OpLink") :
            Index(1; tags = "OpLink")
        opdict[positions[ii-1]] *= onehot(dummyindex => 1)
        opdict[positions[ii]] *= onehot(dag(dummyindex) => 1)
    end

    #************************************************************

    tensors = Dict{LFTNLink, IDTensors}()
    id = gen_rand_id()
    for n in keys(opdict)
        tensors[LFTNLink((0, n), sitenode(psi, n))] = IDTensors(id => opdict[n])
    end

    return _LinkTensors(tensors, orthocenter(psi), nothing)
end

#################################################################################
