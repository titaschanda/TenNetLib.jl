
#################################################################################

"""
    const _LinkTensors = Dict{LFTNLink, IDTensors}

Holds the environment tensors at different links of the network.
"""
const _LinkTensors = Dict{LFTNLink, IDTensors}

#################################################################################

"""
    Base.getindex(env::_LinkTensors, node1::LFTNNode, node2::LFTNNode)

Returns the environment tensors at a link.
"""
Base.getindex(env::_LinkTensors, node1::LFTNNode, node2::LFTNNode) =
    Base.getindex(env, LFTNLink(node1, node2))

#################################################################################

"""
    Base.setindex!(env::_LinkTensors, tensors::IDTensors, node1::LFTNNode, node2::LFTNNode)

Sets the environment tensors at a link.
"""
Base.setindex!(env::_LinkTensors, tensors::IDTensors, node1::LFTNNode, node2::LFTNNode) =
    Base.setindex!(env, tensors, LFTNLink(node1, node2))

#################################################################################

function _collect_link_tensors(env::_LinkTensors,
                               links::Vector{LFTNLink},
                               hasqn::Bool
                               )::Tuple{Dict{IDType, Vector{ITensor}}, Bool}    
    removeqn = false
    idtens = Dict{IDType, Vector{ITensor}}()
    for link in links
        if haskey(env, link)
            for term in env[link]
                !hasqns(term.second) && hasqn && (removeqn = true)
                if !haskey(idtens, term.first)
                    idtens[term.first] = ITensor[term.second]
                else
                    push!(idtens[term.first], term.second)
                end
            end
        end
    end

    return idtens, removeqn
end

#################################################################################

"""
    function _move_linktensors_to_next!(env::_LinkTensors, psi::AbstractLFTN,
                                       node::LFTNNode, nextnode::LFTNNode)::Nothing

Moves the environment tensors to a neighboring node.
"""
function _move_linktensors_to_next!(env::_LinkTensors, psi::AbstractLFTN,
                                   node::LFTNNode, nextnode::LFTNNode)::Nothing
    
    if !hasnode(psi, node) || !hasnode(psi, nextnode)
        error("`_move_linktensors_to_next!()`: Input position is ill-defined !!")
    end
    if !isneighbor(psi, node, nextnode)
        error("`_move_linktensors_to_next!()`: Input nodes are not neighbors !!")
    end

    next_link, prev_links  = _get_links(psi, node, nextnode)
    idtens, removeqn = _collect_link_tensors(env, prev_links, hasqns(psi))
        
    length(idtens) == 0 && (return nothing)
    conditional_removeqns(A) = removeqn && hasqns(A) ? removeqns(A) : A

    env[next_link] = IDTensors()    
    nextind = conditional_removeqns(commonind(psi[node], psi[nextnode]))
    local_tensor = ITensor()
    idkeys = collect(keys(idtens))

    using_threaded_loop() && (mutex = Threads.SpinLock())
    @threaded_loop for id in idkeys
        phi = conditional_removeqns(psi[node])
        inds_to_prime = typeof(nextind)[commonind(phi, x) for x in idtens[id]]
        push!(inds_to_prime, nextind)
        phidag = conditional_removeqns(dag(prime(phi, inds_to_prime)))

        phidag = ITensors.contract(phidag,
                                   conditional_removeqns.(idtens[id])...;
                                   sequence = ITensors.default_sequence())        
        phidag *= phi

        if using_threaded_loop()
            lock(mutex) do
                if order(phidag) > 2
                    env[next_link][id] = phidag                
                else
                    local_tensor += phidag
                end  
            end
        else
            if order(phidag) > 2
                env[next_link][id] = phidag                
            else
                local_tensor += phidag
            end 
        end
    end

    if order(local_tensor) != 0
        newid = gen_rand_id()
        env[next_link][newid] = local_tensor
    end
    return nothing
end

#################################################################################

"""
    function _move_linktensors!(env::_LinkTensors, psi::AbstractLFTN,
                               source_node::LFTNNode,
                               destination_node::LFTNNode;
                               kwargs...)::Nothing

Moves the environment tensors from `source_node` to `destination_node`.
"""
function _move_linktensors!(env::_LinkTensors, psi::AbstractLFTN,
                           source_node::LFTNNode,
                           destination_node::LFTNNode;
                           kwargs...)::Nothing

    if !hasnode(psi, source_node) || !hasnode(psi, destination_node)
        error("`_move_linktensors!()`: Input position is ill-defined !!")
    end

    if source_node == destination_node
        return nothing
    end

    to_omit::Union{LFTNNode, Nothing} = get(kwargs, :node_to_skip, nothing)    
    path = shortest_path(psi.graph, source_node, destination_node)    
    for dummy = 1 : length(path) - 1
        node1 = path[dummy]
        node2 = path[dummy+1]        
        if node1 == to_omit
            continue
        end
        _move_linktensors_to_next!(env, psi, node1, node2)
    end
    return nothing
end

#################################################################################

"""
    function Base.eltype(env::_LinkTensors, psi::AbstractLFTN)

Element type (i.e., `Float64` or `ComplexF64`).
"""
function Base.eltype(env::_LinkTensors, psi::AbstractLFTN)
    oc = orthocenter(psi)
    links = _get_links(psi, oc)
    elt = Bool
    for ll in links
        if haskey(env, ll)
            elt = promote_type(elt, _scalartype(env[ll]))
        end
    end
    return elt
end
    
#################################################################################

"""
    function product(env::_LinkTensors, psi::AbstractLFTN, v::ITensor)::ITensor

Returns the product of the environment tensors with input `v`. The contraction is performed at
the orthogonality center of `psi`.
"""
function product(env::_LinkTensors, psi::AbstractLFTN, v::ITensor)::ITensor   
    
    oc = orthocenter(psi)
    links = _get_links(psi, oc)

    idtens, removeqn = _collect_link_tensors(env, links, hasqns(v))    
    conditional_removeqns(A) = removeqn && hasqns(A) ? removeqns(A) : A
    
    sum_tensor = ITensor()    
    idkeys = collect(keys(idtens))

    using_threaded_loop() && (mutex = Threads.SpinLock())   
    @threaded_loop for key in idkeys
        
        Hv = ITensors.contract(conditional_removeqns(v),
                               conditional_removeqns.(idtens[key])...;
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
                "The order of the _LinkTensors-ITensor product P*v ", 
                "is not equal to the order of the ITensor v, ",
                "this is probably due to an index mismatch."
            ),
        )
    end
            
    return sum_tensor
end

#################################################################################

"""
    function _LinkTensors(psi::AbstractLFTN, M::CouplingModel)::_LinkTensors
    function _LinkTensors(psi::AbstractLFTN, optens::Vector{ITensor})::_LinkTensors
    function _LinkTensors(psi::AbstractLFTN, oppairs::Vector{Pair{String, Int}};
                            isfermions::Bool = true)::_LinkTensors

Constructors for the `_LinkTensors`.
"""
function _LinkTensors(psi::AbstractLFTN, M::CouplingModel)::_LinkTensors

    if siteinds(psi) != siteinds(M)
        error("`_LinkTensors()`: The network and `CouplingModel` have different site indices !!")
    end
    
    if !hasnode(psi, orthocenter(psi))
        error("`_LinkTensors()`: The network does not have an orthogonality center !!")
    end

    env = _LinkTensors()
    
    nodelist = Set{LFTNNode}()
    for n in 1 : numsites(psi)
        node = sitenode(psi, n)

        if length(M[n]) > 0
            env[(0, n), node] = M[n]
            push!(nodelist, node)
        end
    end

    oc = orthocenter(psi)
    path = nodes_from_bfs(psi.graph, oc, nodelist; reverse=true)
    for dummy = 1 : length(path) - 1
        node1 = path[dummy]
        node2 = nextnode_in_path(psi.graph, node1, oc)
        _move_linktensors_to_next!(env, psi, node1, node2)
    end

    return env
end

#################################################################################

function _LinkTensors(psi::AbstractLFTN, optens::Vector{ITensor})::_LinkTensors

    if !hasnode(psi, orthocenter(psi))
        error("`_LinkTensors()`: The network does not have an orthogonality center !!")
    end

    #************************************************************
    
    oppairs = Vector{Pair{ITensor, Int}}()
    removeqn = false
    for o in optens
        pos = findsite(psi, o)
        pass = !isnothing(pos) && hasind(o, siteind(psi, pos)) &&
            hasind(o, siteind(psi, pos)') && ndims(o) == 2
        if !pass
            error("`_LinkTensors()`: Error in operator tensors !!")
        end
        !hasqns(o) && hasqns(psi) && (removeqn = true)
        push!(oppairs, o => pos)
    end
    sort!(oppairs, by = x -> x.second)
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

    positions = sort(collect(keys(opdict)))
    for ii = 2 : length(positions)
        dummyindex = hasqns(psi) && !removeqn ?
            Index(QN() => 1; tags = "OpLink") : 
            Index(1; tags = "OpLink")
        opdict[positions[ii-1]] *= onehot(dummyindex => 1)
        opdict[positions[ii]] *= onehot(dag(dummyindex) => 1)
    end
    
    #************************************************************
    
    env = _LinkTensors()
    id  = gen_rand_id()
    
    for n in keys(opdict)
        node = sitenode(psi, n)        
        env[(0, n), node] = IDTensors(id => opdict[n])
    end

    #************************************************************

    oc = orthocenter(psi)
    path = nodes_from_bfs(psi.graph, oc,
                          sitenodes(psi,
                                         collect(keys(opdict)));
                          reverse=true)
    for dummy = 1 : length(path) - 1
        node1 = path[dummy]
        node2 = nextnode_in_path(psi.graph, node1, oc)
        _move_linktensors_to_next!(env, psi, node1, node2)
    end

    return env
end

#################################################################################

function _LinkTensors(psi::AbstractLFTN, oppairs::Vector{Pair{String, Int}};
                        isfermions::Bool = true)::_LinkTensors

    if isfermions
        perm, oppairs = bosonize(oppairs, siteinds(psi))
    end
    optens = ITensor[op(x.first, siteind(psi, x.second)) for x in oppairs]
    isfermions && (optens[begin] *= perm)
    return _LinkTensors(psi, optens)
end

#################################################################################

