"""
    irand(T::WFST{N,I,O,W}) :: Vector{I}
Randomly sampling an input sequence from a successful path.
"""
function irand(T::WFST{N,I,O,W}) where {N,I,O,W}
    labels = Vector{I}()
    E = statesof(T)
    F = finalsof(T)
    S = startsof(T)
    # s ──e──► n
    s = rand(keys(S)) # get a random start
    e = rand(E[s])    # get a random edge, 
    n = next(e)       # then its next state
    while !haskey(F, n)
        i = ilabel(e)
        !isone(i) && push!(labels, i)
        e = rand(E[n])
        n = next(e)
    end
    i = ilabel(e)
    !isone(i) && push!(labels, i)

    finalarcs = E[n]
    c = length(finalarcs) + 1
    if rand() > (1/c)
        e = rand(finalarcs)
        i = ilabel(e)
        !isone(i) && push!(labels, i)
    end
    return labels
end


"""
    orand(T::WFST{N,I,O,W}) :: Vector{O}
Randomly sampling a output sequence from a successful path.
"""
function orand(T::WFST{N,I,O,W}) where {N,I,O,W}
    labels = Vector{O}()
    E = statesof(T)
    F = finalsof(T)
    S = startsof(T)
    # s ──e──► n
    s = rand(keys(S)) # get a random start
    e = rand(E[s])    # get a random edge, 
    n = next(e)       # then its next state
    while !haskey(F, n)
        o = olabel(e)
        !isone(o) && push!(labels, o)
        e = rand(E[n])
        n = next(e)
    end
    o = olabel(e)
    !isone(o) && push!(labels, o)

    finalarcs = E[n]
    c = length(finalarcs) + 1
    if rand() > (1/c)
        e = rand(finalarcs)
        o = olabel(e)
        !isone(o) && push!(labels, o)
    end
    return labels
end


"""
    wrand(T::WFST{N,I,O,W}) :: W
Randomly sampling a successful path's score.
"""
function wrand(T::WFST{N,I,O,W}) where {N,I,O,W}
    w = one(W)
    E = statesof(T)
    F = finalsof(T)
    S = startsof(T)
    # s ──e──► n
    s = rand(keys(S)) # get a random start
    e = rand(E[s])    # get a random edge, 
    n = next(e)       # then its next state
    while !haskey(F, n)
        w *= weight(e)
        e = rand(E[n])
        n = next(e)
    end
    w *= weight(e) * F[n]

    #= suppose there is an empty arc
    so empty arc chosen prob is 1/c=#
    finalarcs = E[n]
    c = length(finalarcs) + 1
    if rand() > (1/c)
        e = rand(finalarcs)
        w *= weight(e)
    end
    return w
end

