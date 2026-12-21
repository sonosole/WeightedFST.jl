# <char-level> for fast prototyping
function _syncio(T::WFST{N,I,O,W}) where {N <:Integer,I,O,W}
    NIO = Tuple{N,I,O}
    R = WFST{NIO,I,O,W}()  # Returned WFST
    Q = Vector{NIO}()      # Queue for state iteration
    for (start, w) ∈ startsof(T)  
        push!(Q,    tuple(start, one(I), one(O)))
        addstart(R, tuple(start, one(I), one(O)), w)
    end

    # ╭──── introduce an extra final state with 𝟏 weight ─────╮
    f = maxid(T) + 1
    addfinal(T, f, one(W)) # ─── f would be deleted at end ───╯

    E = statesof(T)
    F = finalsof(T)
    Fᵏᵉʸ = keys(F)
    Sᵏᵉʸ = keys(statesof(R))
    while !isempty(Q)
        p, x, y = pxy = pop!(Q)
        lx₊ly = length(x) + length(y)
        pisfinal = p ∈ Fᵏᵉʸ
        # ╭───────── deal with finals ────────────────────────╮
        if pisfinal && iszero(lx₊ly)  # no residual
            addfinal(R, pxy, F[p])
        elseif pisfinal && lx₊ly > 0  # still have residuals
            a = oneornil(x); a⁻¹x = two2end(x);  # a*a⁻¹x ≡ x
            b = oneornil(y); b⁻¹y = two2end(y);  # b*b⁻¹y ≡ y         
            qxy = tuple(f, a⁻¹x, b⁻¹y)
            qxy ∉ Sᵏᵉʸ && push!(Q, qxy)
            addarc(R, pxy, qxy, a, b, F[p])
        end # ────────────────────────────────────────────────╯

        # ╭───── deal with arcs (p,x,y)─i:o/w─►(q,?,?) ───────╮
        for e ∈ E[p]
            xi = x * ilabel(e)
            yo = y * olabel(e)
            q = next(e)
            w = weight(e)
            if length(xi)>0 && length(yo)>0
                a = oneornil(xi); a⁻¹x = two2end(xi);
                b = oneornil(yo); b⁻¹y = two2end(yo);
                qxy = tuple(q, a⁻¹x, b⁻¹y)
                qxy ∉ Sᵏᵉʸ && push!(Q, qxy)
                addarc(R, pxy, qxy, a, b, w)
            else
                qxy = tuple(q, xi, yo)
                qxy ∉ Sᵏᵉʸ && push!(Q, qxy)
                addarc(R, pxy, qxy, one(I), one(O), w)
            end
        end #─────────────────────────────────────────────────╯
    end
    # dont't forget to delete f
    rmfinal(T, f)
    rmstate(T, f)
    return R
end



# <symbol-level> in production usage, with stateid details (q,I[*],O[*])
function rawsyncio(T::WFST{N,I,O,W}) where {N <:Integer,I,O,W}
    LI = Vector{I}
    LO = Vector{O}
    NIO = Tuple{N,LI,LO}
    R = WFST{NIO,I,O,W}()  # Returned WFST
    Q = Vector{NIO}()      # Queue for state iteration
    for (start, w) ∈ startsof(T)  
        push!(Q,    tuple(start, I[], O[])   )
        addstart(R, tuple(start, I[], O[]), w)
    end

    # ╭──── introduce an extra final state with 𝟏 weight ─────╮
    f = maxid(T) + 1
    addfinal(T, f, one(W)) # ─── f would be deleted at end ───╯

    E = statesof(T)
    F = finalsof(T)
    TFinalᵏᵉʸ = keys(F)
    RFinalᵏᵉʸ = keys(finalsof(R))
    RStateᵏᵉʸ = keys(statesof(R))
    while !isempty(Q)
        p, x, y = pxy = pop!(Q)
        lx₊ly = length(x) + length(y)
        pisfinal = p ∈ TFinalᵏᵉʸ
        # ╭───────────── deal with finals ────────────────────╮🥕
        if pisfinal && iszero(lx₊ly)
            pxy ∉ RFinalᵏᵉʸ && addfinal(R, pxy, F[p])
        elseif pisfinal && lx₊ly > 0
            qxy = tuple(f, two2end(x), two2end(y))
            qxy ∉ RStateᵏᵉʸ && push!(Q, qxy)
            addarc(R, pxy, qxy, oneornil(x), oneornil(y), F[p])
        end # ────────────────────────────────────────────────╯🥕

        isequal(p, f) && continue  # f has no arcs to iterate

        # ╭───── deal with arcs (p,x,y)─i:o/w─►(q,?,?) ────╮📌
        for e ∈ E[p]
            xi = x ⊡ ilabel(e)
            yo = y ⊡ olabel(e)
            q = next(e)
            w = weight(e)
            if length(xi)>0 && length(yo)>0
                qxy = tuple(q, two2end(xi), two2end(yo))
                qxy ∉ RStateᵏᵉʸ && push!(Q, qxy)
                addarc(R, pxy, qxy, first(xi), first(yo), w)
            else
                qxy = tuple(q, xi, yo)
                qxy ∉ RStateᵏᵉʸ && push!(Q, qxy)
                addarc(R, pxy, qxy, one(I), one(O), w)
            end
        end #──────────────────────────────────────────────╯📌
    end

    # removal is not safe for parallel computing
    rmfinal(T, f)
    rmstate(T, f)
    return R
end





# <symbol-level> in production usage
"""
    syncio(T::WFST{Integer,I,O,W}) -> R::WFST{Int,I,O,W}

Producing a synchronized form where labels are emitted in a controlled manner. 
This solves the problem of inconsistent-consumption-rate between input and output 
symbols and makes reading-and-writing-in-pairs as much as possible. It provides a 
more regular structure for subsequent operations.
!!! note 
    Synchronization requires bounded delay to terminate.
"""
function syncio(T::WFST{N,I,O,W}) where {N <:Integer,I,O,W}
    LI  = Vector{I}
    LO  = Vector{O}
    NIO = Tuple{N,LI,LO}

    idxof = Dict{NIO, Int}()
    Sᵏᵉʸ  = keys(idxof)
    count = zero(Int)

    R = WFST{Int,I,O,W}()  # Returned WFST
    Q = Vector{NIO}()      # Queue for state iteration
    
    for (start, w) ∈ startsof(T)
        pxy = tuple(start, I[], O[])
        idxof[pxy] = count
        count += 1
        addstart(R, idxof[pxy], w)
        push!(Q, pxy)
    end
    # ╭─ add an virtual final state ─╮
    f = typemax(N)   # ──────────────╯
    E = statesof(T)
    F = finalsof(T)
    TFinalᵏᵉʸ = keys(F)
    RFinalᵏᵉʸ = keys(finalsof(R))
    while !isempty(Q)
        p, x, y = pxy = pop!(Q)
        lx₊ly = length(x) + length(y)
        pisf = isequal(p, f)
        pisfinal = (p ∈ TFinalᵏᵉʸ) || pisf
        # ╭─────────────────── deal with finals ───────────────────────────────╮
        if pisfinal
            wf = pisf ? one(W) : F[p]
            if !iszero(lx₊ly)
                # ──── still has residuals to expand ──────────────────────────
                fxy = tuple(f, two2end(x), two2end(y))
                if fxy ∉ Sᵏᵉʸ
                    idxof[fxy] = count
                    count += 1
                    push!(Q, fxy)
                end
                addarc(R, idxof[pxy], idxof[fxy], oneornil(x), oneornil(y), wf)
            else
                # ──── no residual anymore ────────────────────────────────────
                idxof[pxy] ∉ RFinalᵏᵉʸ && addfinal(R, idxof[pxy], wf)
            end
        end # ─────────────────────────────────────────────────────────────────╯

        pisf && continue # f is virtual, so it has no arcs to iterate

        # ╭───── deal with arcs (p,x,y)─i:o/w─►(q,?,?) ─────────────╮
        for e ∈ E[p]
            xi = x ⊡ ilabel(e)
            yo = y ⊡ olabel(e)
            q = next(e)
            w = weight(e)
            if length(xi)>0 && length(yo)>0
                # both have residuals, both input and output can consume one label
                qxy = tuple(q, two2end(xi), two2end(yo))
                if qxy ∉ Sᵏᵉʸ
                    idxof[qxy] = count
                    count += 1
                    push!(Q, qxy)
                end
                addarc(R, idxof[pxy], idxof[qxy], first(xi), first(yo), w)
            else
                #= anyone has no residual, keep collecting on downstream
                path, both input and output can NOT consume one label =#
                qxy = tuple(q, xi, yo)
                if qxy ∉ Sᵏᵉʸ
                    idxof[qxy] = count
                    count += 1
                    push!(Q, qxy)
                end
                addarc(R, idxof[pxy], idxof[qxy], one(I), one(O), w)
            end
        end #───────────────────────────────────────────────────────╯
    end

    return R
end

