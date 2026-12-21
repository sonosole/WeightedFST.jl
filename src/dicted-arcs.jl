"""
    qi2arcs(fst::WFST{N,I,O,W}) :: Dict{Tuple{N,I}, Vector{Arc{N,I,O,W}}} where {N,I,O,W}
Use a (stateid, isymbol) keyed dict to store arcs of `fst`.
"""
function qi2arcs(fst::WFST{N,I,O,W}) where {N,I,O,W}
    darcs = Dict{Tuple{N,I}, Vector{Arc{N,I,O,W}}}()
    Sᵏᵉʸ = keys(darcs)
    for (q, arcs) ∈ statesof(fst), arc ∈ arcs
        key = tuple(q, arc.i)
        if key ∉ Sᵏᵉʸ
            darcs[key] = Arc{N,I,O,W}[]
        end
        push!(darcs[key], arc)
    end
    return darcs
end


"""
    qo2arcs(fst::WFST{N,I,O,W}) :: Dict{Tuple{N,O}, Vector{Arc{N,I,O,W}}} where {N,I,O,W}
Use a (stateid, osymbol) keyed dict to store arcs of `fst`.
"""
function qo2arcs(fst::WFST{N,I,O,W}) where {N,I,O,W}
    darcs = Dict{Tuple{N,O}, Vector{Arc{N,I,O,W}}}()
    Sᵏᵉʸ = keys(darcs)
    for (q, arcs) ∈ statesof(fst), arc ∈ arcs
        key = tuple(q, arc.o)
        if key ∉ Sᵏᵉʸ
            darcs[key] = Arc{N,I,O,W}[]
        end
        push!(darcs[key], arc)
    end
    return darcs
end


"""
    qio2arcs(fst::WFST{N,I,O,W}) :: Dict{Tuple{N,I,O}, Vector{Arc{N,I,O,W}}} where {N,I,O,W}
Use a (stateid, isymbol, osymbol) keyed dict to store arcs of `fst`.
"""
function qio2arcs(fst::WFST{N,I,O,W}) where {N,I,O,W}
    darcs = Dict{Tuple{N,I,O}, Vector{Arc{N,I,O,W}}}()
    Sᵏᵉʸ = keys(darcs)
    for (q, arcs) ∈ statesof(fst), arc ∈ arcs
        key = tuple(q, arc.i, arc.o)
        if key ∉ Sᵏᵉʸ
            darcs[key] = Arc{N,I,O,W}[]
        end
        push!(darcs[key], arc)
    end
    return darcs
end


"""
    qi2arc(fst::WFST{N,I,O,W}) :: Dict{Tuple{N,I}, Arc{N,I,O,W}} where {N,I,O,W}
Use a (stateid, isymbol) keyed dict to store arcs of `fst`.
!!! note 
    the input `fst` shall be deterministic.
"""
function qi2arc(fst::WFST{N,I,O,W}) where {N,I,O,W}
    darcs = Dict{Tuple{N,I}, Arc{N,I,O,W}}()
    for (q, arcs) ∈ statesof(fst), arc ∈ arcs
        darcs[tuple(q, arc.i)] = arc
    end
    return darcs
end


"""
    qio2arc(fst::WFST{N,I,O,W}) :: Dict{Tuple{N,I,O}, Arc{N,I,O,W}} where {N,I,O,W}
Use a (stateid, isymbol) keyed dict to store arcs of `fst`.
!!! note 
    the input `fst` shall be deterministic.
"""
function qio2arc(fst::WFST{N,I,O,W}) where {N,I,O,W}
    darcs = Dict{Tuple{N,I,O}, Arc{N,I,O,W}}()
    for (q, arcs) ∈ statesof(fst), arc ∈ arcs
        darcs[tuple(q, arc.i, arc.o)] = arc
    end
    return darcs
end

