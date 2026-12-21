"""
    xeps(T::WFST{N,I,O,W}; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-2) -> Q::WFST{N,I,O,W}

Apply epsilon removal to `T`. Keyword argument `atol` or `rtol` is used to control the accuracy, 
this is especially useful when dealing with cyclic WFST. `xϵ` is an alias of `xeps`. `rmeps` 
usually leaves a lot of redundant states and arcs, but this version does not.

!!! note
    For cyclic WFST, this algorithm is effective if the weight of WFST is guaranteed to be k-closed, so 
    small difference between weights shall be ignored to speed up the convergence, i.e. we assume 
        ``x = y`` if ``|x - y| < δ`` 
    where ``δ`` is a small value that can be ignored. A too big ``δ`` may miss some states of the ϵ-closure.
"""
function xeps(T::WFST{N,I,O,W}; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-2) where {N,I,O,W}
    Q = WFST{N,I,O,W}()
    S = Vector{N}()      # for iteration of useful States
    C = Set{N}()         # Collect states with no repeation
    # init S and C with all initial states
    for (start, w) ∈ startsof(T)  
        push!(S, start)
        push!(C, start)
        addstart(Q, start, w)
    end

    Qᶠ = finalsof(Q)
    F  = finalsof(T)
    E  = statesof(T)
    TFinalᵏᵉʸ = keys(F)
    QFinalᵏᵉʸ = keys(Qᶠ)
    while !isempty(S)
        p = pop!(S)
        # 🌵 add non ϵ:ϵ arcs (p)──i:o/w──►(q)
        for arc ∈ E[p]
            iseps(arc) && continue
            addarc(Q, p, arc)
            q = next(arc)
            if q ∉ C
                push!(C, q)
                push!(S, q)
            end
        end
        # 🌵 deal with ϵ:ϵ arcs closure
        for (q, w̌) ∈ ϵdists(T, p; atol, rtol)
            iszero(w̌) && continue
            # ╭─ repalce (p)── ⋯ϵ:ϵ⋯ ──►(q,w̌)──i:o/w──►(r) 
            # ╰─ with    (p)───────────────────i:o/w̌*w──►(r)
            for e ∈ E[q]
                # ϵ:ϵ arcs must be excluded
                iseps(e) && continue
                r = next(e)
                addarc(Q, p, r, ilabel(e), olabel(e), w̌ * weight(e))
                if r ∉ C
                    push!(C, r)
                    push!(S, r)
                end
            end
            # 🦩 (p)──⋯──►《q》, q is final
            if q ∈ TFinalᵏᵉʸ
                if p ∉ QFinalᵏᵉʸ
                    addfinal(Q, p, zero(W))
                end
                Qᶠ[p] += w̌ * F[q]
            end
        end
        # 🦩《p》is final itself
        if p ∈ TFinalᵏᵉʸ
            if p ∉ QFinalᵏᵉʸ
                addfinal(Q, p, F[p])
            end
        end
    end
    return Q
end


const xϵ = xeps


# TODO: 有bug, 或许就不该存在
"""
    rmieps(T::WFST; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-2)

Returns an equivalent WFST that is input ϵ-removed, 
Keyword argument `atol` or `rtol` is used to control the accuracy, 
this is especially useful when dealing with cyclic WFST. 

!!! note
    For cyclic WFST, this algorithm is effective if the weight of WFST is guaranteed to be k-closed, so 
    small difference between weights shall be ignored to speed up the convergence, i.e. we assume 
        ``x = y`` if ``|x - y| < δ`` 
    where ``δ`` is a small value that can be ignored. A too big ``δ`` may miss some states of the ϵ-closure.
"""
function rmieps(T::WFST{N,I,O,W}; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-2) where {N,I,O,W}
    Q = WFST{N,I,O,W}()
    S = Vector{N}()      # for iteration of useful states
    C = Set{N}()         # record states with no repeation
    # init S and C with all initial states
    for (start, w) ∈ startsof(T)  
        push!(S, start)
        push!(C, start)
        addstart(Q, start, w)
    end

    Qᶠ = finalsof(Q)
    F  = finalsof(T)
    E  = statesof(T)    
    while !isempty(S)
        p = pop!(S)
        # 🌵 add non ϵ:y arcs (p)──i:o/w──►(q)
        for arc ∈ E[p]
            isieps(arc) && continue
            addarc(Q, p, arc)
            q = next(arc)
            if q ∉ C
                push!(C, q)
                push!(S, q)
            end
        end
        # 🌵 deal with ϵ:y arcs
        for (q, yw̌) ∈ iepsdists(T, p; atol, rtol)
            # ╭─ repalce (p)── ⋯ ϵ:y ⋯ ──►(q,w̌)──i:o/w──►(r) 
            # ╰─ with    (p)────────────────────i:yo/w̌*w──►(r)
            for (y, w̌) ∈ yw̌
                iszero(w̌) && continue     # discard useless path
                for e ∈ E[q]
                    isieps(e) && continue # exclude ϵ:y arcs
                    r = next(e)
                    addarc(Q, p, r, ilabel(e), y * olabel(e), w̌ * weight(e))
                    if r ∉ C
                        push!(C, r)
                        push!(S, r)
                    end
                end
                # 🦩 (p)──⋯──►《q》, q is final
                if isfinal(T, q)
                    if !isfinal(Q, p)
                        addfinal(Q, p, zero(W))
                    end
                    Qᶠ[p] += w̌ * F[q]
                end
            end
        end
        # 🦩 p is final itself
        if isfinal(T, p)
            if !isfinal(Q, p)
                addfinal(Q, p, F[p])
            end
        end
    end
    return Q
end

# TODO: 有bug, 或许就不该存在
"""
    rmoeps(T::WFST; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-2)

Returns an equivalent WFST that is output ϵ-removed.
Keyword argument `atol` or `rtol` is used to control the accuracy, 
this is especially useful when dealing with cyclic WFST. 

!!! note
    For cyclic WFST, this algorithm is effective if the weight of WFST is guaranteed to be k-closed, so 
    small difference between weights shall be ignored to speed up the convergence, i.e. we assume 
        ``x = y`` if ``|x - y| < δ`` 
    where ``δ`` is a small value that can be ignored. A too big ``δ`` may miss some states of the ϵ-closure.
"""
function rmoeps(T::WFST{N,I,O,W}; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-2) where {N,I,O,W}
    Q = WFST{N,I,O,W}()
    S = Vector{N}()      # for iteration of useful states
    C = Set{N}()         # record states with no repeation
    # init S and C with all initial states
    for (start, w) ∈ startsof(T)  
        push!(S, start)
        push!(C, start)
        addstart(Q, start, w)
    end

    Qᶠ = finalsof(Q)
    F  = finalsof(T)
    E  = statesof(T)    
    while !isempty(S)
        p = pop!(S)
        # 🌵 add non x:ϵ arcs (p)──i:o/w──►(q)
        for arc ∈ E[p]
            isoeps(arc) && continue
            addarc(Q, p, arc)
            q = next(arc)
            if q ∉ C
                push!(C, q)
                push!(S, q)
            end
        end
        # 🌵 deal with x:ϵ arcs
        for (q, xw̌) ∈ oepsdists(T, p; atol, rtol)
            # ╭─ repalce (p)── ⋯ x:ϵ ⋯ ──►(q,w̌)──i:o/w──►(r) 
            # ╰─ with    (p)────────────────────xi:o/w̌*w──►(r)
            for (x, w̌) ∈ xw̌
                iszero(w̌) && continue # discard useless path
                for e ∈ E[q]
                    isoeps(e) && continue # exclude x:ϵ arcs
                    r = next(e)
                    addarc(Q, p, r, x * ilabel(e), olabel(e), w̌ * weight(e))
                    if r ∉ C
                        push!(C, r)
                        push!(S, r)
                    end
                end
                # 🦩 (p)──⋯──►《q》, q is final
                if isfinal(T, q)
                    if !isfinal(Q, p)
                        addfinal(Q, p, zero(W))
                    end
                    Qᶠ[p] += w̌ * F[q]
                end
            end
        end
        # 🦩 p is final itself
        if isfinal(T, p)
            if !isfinal(Q, p)
                addfinal(Q, p, F[p])
            end
        end
    end
    return Q
end
