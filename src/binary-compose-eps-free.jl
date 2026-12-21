# for showing state pairs (q₁,q₂) of ε-free-compose
function _compose1(T₁::WFST{N₁, Li, L, W₁},
                   T₂::WFST{N₂, L, Lo, W₂}) where {N₁, N₂, Li, L, Lo, W₁, W₂}
    N = Tuple{N₁, N₂}
    W = promote_type(W₁, W₂)
    T = WFST{N, Li, Lo, W}()

    E₁ = statesof(T₁); I₁ = startsof(T₁); F₁ = finalsof(T₁)
    E₂ = statesof(T₂); I₂ = startsof(T₂); F₂ = finalsof(T₂)

    Q = Vector{N}()    # Vector as a Queue
    S = Set{N}()       # States Set for checking existence

    #= ONLY the initial states with composable arcs 
    are collected for the subsequent while loop =#
    for (q₁, w₁) ∈ I₁, (q₂, w₂) ∈ I₂
        for e₁ ∈ E₁[q₁], e₂ ∈ E₂[q₂]
            if ismatched(e₁, e₂)
                q₁q₂ = tuple(q₁, q₂)
                addstart(T, q₁q₂, w₁ * w₂)
                if q₁q₂ ∉ S
                    push!(Q, q₁q₂)
                    push!(S, q₁q₂)
                end
            end
        end
    end

    while !isempty(Q)
        q₁, q₂ = q₁q₂ = popfirst!(Q)
        if haskey(F₁, q₁) && haskey(F₂, q₂)
            addfinal(T, q₁q₂, F₁[q₁] * F₂[q₂])
        end

        #= states with no leaving arcs are still recorded with an empty Arc
        Vector, otherwise we would HAVE TO add the below line of code:
        `(!haskey(E₁,q₁) || !haskey(E₂,q₂)) && continue`
        here to avoid iterating into a non-exist Arc Vector in the following code =#
        for e₁ ∈ E₁[q₁], e₂ ∈ E₂[q₂]
            if olabel(e₁) == ilabel(e₂)
                n₁n₂ = tuple(next(e₁), next(e₂))
                if n₁n₂ ∉ S
                    push!(Q, n₁n₂)
                    push!(S, n₁n₂)
                end
                addarc(T, q₁q₂, n₁n₂, ilabel(e₁), olabel(e₂), weight(e₁) * weight(e₂))
            end
        end
    end # while
    return T
end


# slow version
function _compose2(T₁::WFST{N₁, Li, L, W₁},
                   T₂::WFST{N₂, L, Lo, W₂}) where {N₁, N₂, Li, L, Lo, W₁, W₂}
    N = Tuple{N₁, N₂}
    W = promote_type(W₁, W₂)
    T = WFST{Int, Li, Lo, W}()

    E₁ = statesof(T₁); I₁ = startsof(T₁); F₁ = finalsof(T₁)
    E₂ = statesof(T₂); I₂ = startsof(T₂); F₂ = finalsof(T₂)

    indx = -1          # state index of T
    D = Dict{N,Int}()  # Tuple{N₁,N₂} => Int
    Q = Vector{N}()    # Vector as a Queue
    S = Set{N}()       # States Set for checking existence

    #= ONLY the initial states with composable arcs 
    are collected for the subsequent while loop =#
    for (q₁, w₁) ∈ I₁, (q₂, w₂) ∈ I₂
        for e₁ ∈ E₁[q₁], e₂ ∈ E₂[q₂]
            if ismatched(e₁, e₂)
                q₁q₂ = tuple(q₁, q₂)
                if !haskey(D, q₁q₂)
                    indx = indx + 1
                    D[q₁q₂] = indx
                end
                addstart(T, D[q₁q₂], w₁ * w₂)
                if q₁q₂ ∉ S
                    push!(Q, q₁q₂)
                    push!(S, q₁q₂)
                end
            end
        end
    end

    while !isempty(Q)
        q₁, q₂ = q₁q₂ = popfirst!(Q)
        if haskey(F₁, q₁) && haskey(F₂, q₂)
            addfinal(T, D[q₁q₂], F₁[q₁] * F₂[q₂])
        end
        for e₁ ∈ E₁[q₁], e₂ ∈ E₂[q₂]
            if olabel(e₁) == ilabel(e₂)
                n₁n₂ = tuple(next(e₁), next(e₂))
                if !haskey(D, n₁n₂)
                    indx = indx + 1
                    D[n₁n₂] = indx
                end
                if n₁n₂ ∉ S
                    push!(Q, n₁n₂)
                    push!(S, n₁n₂)
                end
                addarc(T, D[q₁q₂], D[n₁n₂], ilabel(e₁), olabel(e₂), weight(e₁) * weight(e₂))
            end
        end
    end
    return T
end



"""
    ∘(T₁ :: WFST, T₂ :: WFST) -> T :: WFST
Compose two WFSTs, `T₁`'s input labels shall match `T₂`'s output labels. 
The composing order of `A ∘ B ∘ C` is `(A ∘ B) ∘ C`.
"""
function Base.:∘(T₁::WFST, T₂::WFST)
    return compose(T₁, T₂)
end


"""
    >>(T₁ :: WFST, T₂ :: WFST) -> T :: WFST
Compose two WFSTs, `T₁`'s input labels shall match `T₂`'s output labels. 
The composing order of `A >> B >> C` is `(A >> B) >> C`.
"""
function Base.:>>(T₁::WFST, T₂::WFST)
    return compose(T₁, T₂)
end



"""
    epsmatcher(T₁::WFST{N₁, String, String, W₁},
               T₂::WFST{N₂, String, String, W₂},
               ε₁::String = "ε₁", 
               ε₂::String = "ε₂") -> M::WFST{Int, String, String, promote_type(W₁, W₂)}
Return an epsilon matching filter according to the two inputs.
!!! note
    For debugging usage only, not for production environment. 
    `ε₁` and `ε₂` are both unique and different from any symbols 
    of `T₁` and `T₂`
"""
function epsmatcher(T₁::WFST{N₁, String, String, W₁},
                    T₂::WFST{N₂, String, String, W₂},
                    ε₁::String = "ε₁",
                    ε₂::String = "ε₂") where {N₁, N₂, W₁, W₂}
    Fmatch = WFST{Int, String, String, promote_type(W₁, W₂)}()
    # ╭─── finals & starts ─────╮
    addfinal(Fmatch, 0)
    addfinal(Fmatch, 1)
    addfinal(Fmatch, 2)
    addstart(Fmatch, 0)
    # ╭────── eps self-loops ─────╮
    addarc(Fmatch, 0,0, ε₂, ε₁)
    addarc(Fmatch, 1,1, ε₁, ε₁)
    addarc(Fmatch, 2,2, ε₂, ε₂)
    addarc(Fmatch, 0,1, ε₁, ε₁)
    addarc(Fmatch, 0,2, ε₂, ε₂)
    # ╭─────── non eps symbols ──────────╮
    for x ∈ olabelsof(T₁) ∩ ilabelsof(T₂)
        addarc(Fmatch, 0,0, x,x)
        addarc(Fmatch, 1,0, x,x)
        addarc(Fmatch, 2,0, x,x)
    end
    return Fmatch
end


"""
    matchcompose(T₁::WFST{N₁, String, String, W₁},
                 T₂::WFST{N₂, String, String, W₂},
                 ε₁::String = "ε₁",
                 ε₂::String = "ε₂") -> T::WFST{Int, String, String, promote_type(W₁, W₂)}
Compose T₁ and T₂.
!!! note
    For debugging usage only, not for production environment. 
    `ε₁` and `ε₂` are both unique and different from any symbols 
    of `T₁` and `T₂`
"""
function matchcompose(T₁::WFST{N₁, String, String, W₁},
                      T₂::WFST{N₂, String, String, W₂},
                      ε₁::String = "ε₁",
                      ε₂::String = "ε₂") where {N₁, N₂, W₁, W₂}  
    M = epsmatcher(T₁, T₂, ε₁, ε₂)
    for (q, arcs) ∈ statesof(T₁)
        addarc(T₁, q, q, "", ε₁)
        for e ∈ arcs
            isone(olabel(e)) && (e.o = ε₂)
        end
    end
    for (q, arcs) ∈ statesof(T₂)
        addarc(T₂, q, q, ε₂, "")
        for e ∈ arcs
            isone(ilabel(e)) && (e.i = ε₁)
        end
    end
    return compose(compose(T₁,M),T₂)
end


# 一次性哈希化 T₂ 的边，按需的更好点
function _compose3(T₁::WFST{N₁, Li, L, W₁},
                   T₂::WFST{N₂, L, Lo, W₂}) where {N₁, N₂, Li, L, Lo, W₁, W₂}
    N = Tuple{N₁, N₂}
    W = promote_type(W₁, W₂)
    T = WFST{Int, Li, Lo, W}()

    E₁ = statesof(T₁); I₁ = startsof(T₁); F₁ = finalsof(T₁)
    E₂ = statesof(T₂); I₂ = startsof(T₂); F₂ = finalsof(T₂)
    
    nullarcs = Vector{Arc{N₂, L, Lo, W₂}}()
    dictarcs = qi2arcs(T₂)

    count = -1             # state index of T
    idxof = Dict{N,Int}()  # Tuple{N₁,N₂} => Int
    S = keys(idxof)        # States Set for checking existence
    Q = Vector{N}()        # Vector as a Queue

    #= ONLY the initial states with composable arcs 
    are collected for the subsequent while loop =#
    for (q₁, w₁) ∈ I₁, (q₂, w₂) ∈ I₂
        for e₁ ∈ E₁[q₁], e₂ ∈ E₂[q₂]
            if ismatched(e₁, e₂)
                q₁q₂ = tuple(q₁, q₂)
                if q₁q₂ ∉ S
                    push!(Q, q₁q₂)
                    count = count + 1
                    idxof[q₁q₂] = count
                end
                addstart(T, idxof[q₁q₂], w₁ * w₂)
            end
        end
    end

    while !isempty(Q)
        q₁, q₂ = q₁q₂ = popfirst!(Q)
        if haskey(F₁, q₁) && haskey(F₂, q₂)
            addfinal(T, idxof[q₁q₂], F₁[q₁] * F₂[q₂])
        end
        for e₁ ∈ E₁[q₁], e₂ ∈ get(dictarcs, tuple(q₂, olabel(e₁)), nullarcs)
            n₁n₂ = tuple(next(e₁), next(e₂))
            if n₁n₂ ∉ S
                push!(Q, n₁n₂)
                count = count + 1
                idxof[n₁n₂] = count
            end
            addarc(T, idxof[q₁q₂], idxof[n₁n₂], ilabel(e₁), olabel(e₂), weight(e₁) * weight(e₂))
        end
    end
    return T
end


# 按需哈希 T₂ 的边
function _compose4(T₁::WFST{N₁, Li, L, W₁},
                   T₂::WFST{N₂, L, Lo, W₂}) where {N₁, N₂, Li, L, Lo, W₁, W₂}
    N = Tuple{N₁, N₂}
    W = promote_type(W₁, W₂)
    T = WFST{Int, Li, Lo, W}()

    E₁ = statesof(T₁); I₁ = startsof(T₁); F₁ = finalsof(T₁)
    E₂ = statesof(T₂); I₂ = startsof(T₂); F₂ = finalsof(T₂)
    
    nullarcs   = Vector{Arc{N₂,L,Lo,W₂}}()
    dictarcs   = Dict{Tuple{N₂,L}, Vector{Arc{N₂,L,Lo,W₂}}}()
    qi2arcsᵏᵉʸ = keys(dictarcs)

    count = -1             # state index of T
    idxof = Dict{N,Int}()  # Tuple{N₁,N₂} => Int
    S = keys(idxof)        # States Set for checking existence
    Q = Vector{N}()        # Vector as a Queue
    M = Set{N₂}()          # mark states have seen visited

    #= ONLY the initial states with composable arcs 
    are collected for the subsequent while loop =#
    for (q₁, w₁) ∈ I₁, (q₂, w₂) ∈ I₂
        for e₁ ∈ E₁[q₁], e₂ ∈ E₂[q₂]
            if ismatched(e₁, e₂)
                q₁q₂ = tuple(q₁, q₂)
                if q₁q₂ ∉ S
                    push!(Q, q₁q₂)
                    count += 1
                    idxof[q₁q₂] = count
                end
                addstart(T, idxof[q₁q₂], w₁ * w₂)
            end
        end
    end

    while !isempty(Q)
        q₁, q₂ = q₁q₂ = popfirst!(Q)
        if haskey(F₁, q₁) && haskey(F₂, q₂)
            addfinal(T, idxof[q₁q₂], F₁[q₁] * F₂[q₂])
        end
        
        if q₂ ∉ M  # ─────── make dict on demand ──────────────╮
            for e₂ ∈ E₂[q₂]
                qi = tuple(q₂, ilabel(e₂))
                if qi ∉ qi2arcsᵏᵉʸ
                    dictarcs[qi] = Vector{Arc{N₂,L,Lo,W₂}}()
                end
                push!(dictarcs[qi], e₂)
            end
            push!(M, q₂)
        end  # ─────────────────────────────────────────────────╯

        for e₁ ∈ E₁[q₁], e₂ ∈ get(dictarcs, tuple(q₂, olabel(e₁)), nullarcs)
            n₁n₂ = tuple(next(e₁), next(e₂))
            if n₁n₂ ∉ S
                push!(Q, n₁n₂)
                count += 1
                idxof[n₁n₂] = count
            end
            addarc(T, idxof[q₁q₂], idxof[n₁n₂], ilabel(e₁), olabel(e₂), weight(e₁) * weight(e₂))
        end
    end
    return T
end


"""
    compose(T₁ :: WFST{N₁, Li, L, W₁},
            T₂ :: WFST{N₂, L, Lo, W₂}) -> T :: WFST{Int, Li, Lo, W}

Compose `T₁` and `T₂` by matching the output labels of `T₁` with the input labels of `T₂` lazily. 
This process is similar to matrix multiplication. `W` = promote_type(`W₁`, `W₂`)
# Math
`T[x,y] = ⨁ ₖ (T₁[x,k] ⨀ T₂[k,y])` just like matrix multiplication \n
`[AB]ₘₙ = ∑ₖ Aₘₖ * Bₖₙ`
"""
function compose(T₁::WFST{N₁, Li, L, W₁},
                 T₂::WFST{N₂, L, Lo, W₂}) where {N₁, N₂, Li, L, Lo, W₁, W₂}
    N = Tuple{N₁, N₂}
    W = promote_type(W₁, W₂)
    T = WFST{Int, Li, Lo, W}()

    E₁ = statesof(T₁); I₁ = startsof(T₁); F₁ = finalsof(T₁); F₁ᴷᵉʸ = keys(F₁);
    E₂ = statesof(T₂); I₂ = startsof(T₂); F₂ = finalsof(T₂); F₂ᴷᵉʸ = keys(F₂);

    # hash T₁'s arcs by (stateid, osymbol)
    nullarcs₁  = Vector{Arc{N₁,Li,L,W₁}}()
    dictarcs₁  = Dict{Tuple{N₁,L}, Vector{Arc{N₁,Li,L,W₁}}}()
    qo2arcsᵏᵉʸ = keys(dictarcs₁)

    # hash T₂'s arcs by (stateid, isymbol)
    nullarcs₂  = Vector{Arc{N₂,L,Lo,W₂}}()
    dictarcs₂  = Dict{Tuple{N₂,L}, Vector{Arc{N₂,L,Lo,W₂}}}()
    qi2arcsᵏᵉʸ = keys(dictarcs₂)

    count = -1             # state index of T
    idxof = Dict{N,Int}()  # Tuple{N₁,N₂} => Int
    S = keys(idxof)        # States Set for checking existence
    Q = Vector{N}()        # Vector as a Queue
    M₁ = Set{N₁}()         # mark states have seen visited of T₁
    M₂ = Set{N₂}()         # mark states have seen visited of T₂

    #= ONLY the initial states with composable arcs 
    are collected for the subsequent while loop =#
    for (q₁, w₁) ∈ I₁, (q₂, w₂) ∈ I₂
        for e₁ ∈ E₁[q₁], e₂ ∈ E₂[q₂]
            if ismatched(e₁, e₂)
                q₁q₂ = tuple(q₁, q₂)
                if q₁q₂ ∉ S
                    push!(Q, q₁q₂)
                    count += 1
                    idxof[q₁q₂] = count
                end
                addstart(T, idxof[q₁q₂], w₁ * w₂)
            end
        end
    end

    while !isempty(Q)
        q₁, q₂ = q₁q₂ = popfirst!(Q)
        if q₁ ∈ F₁ᴷᵉʸ && q₂ ∈ F₂ᴷᵉʸ
            addfinal(T, idxof[q₁q₂], F₁[q₁] * F₂[q₂])
        end
        # ── self-adaptive hashing, longer one is hashed ──
        if length(E₁[q₁]) < length(E₂[q₂])
            # ─────── make dict on demand ───────
            if q₂ ∉ M₂
                for e₂ ∈ E₂[q₂]
                    qi = tuple(q₂, ilabel(e₂))
                    if qi ∉ qi2arcsᵏᵉʸ
                        dictarcs₂[qi] = Vector{Arc{N₂,L,Lo,W₂}}()
                    end
                    push!(dictarcs₂[qi], e₂)
                end
                push!(M₂, q₂)
            end
            # ───── iter over short egdes of q₁ & hash-match from longer egdes of q₂ ─────
            for e₁ ∈ E₁[q₁], e₂ ∈ get(dictarcs₂, tuple(q₂, olabel(e₁)), nullarcs₂)
                n₁n₂ = tuple(next(e₁), next(e₂))
                if n₁n₂ ∉ S
                    push!(Q, n₁n₂)
                    count += 1
                    idxof[n₁n₂] = count
                end
                addarc(T, idxof[q₁q₂], idxof[n₁n₂], ilabel(e₁), olabel(e₂), weight(e₁) * weight(e₂))
            end
        else
            # ─────── make dict on demand ───────
            if q₁ ∉ M₁
                for e₁ ∈ E₁[q₁]
                    qo = tuple(q₁, olabel(e₁))
                    if qo ∉ qo2arcsᵏᵉʸ
                        dictarcs₁[qo] = Vector{Arc{N₁, Li, L, W₁}}()
                    end
                    push!(dictarcs₁[qo], e₁)
                end
                push!(M₁, q₁)
            end
            # ───── iter over short egdes of q₂ & hash-match from longer egdes of q₁ ─────
            for e₂ ∈ E₂[q₂], e₁ ∈ get(dictarcs₁, tuple(q₁, ilabel(e₂)), nullarcs₁)
                n₁n₂ = tuple(next(e₁), next(e₂))
                if n₁n₂ ∉ S
                    push!(Q, n₁n₂)
                    count += 1
                    idxof[n₁n₂] = count
                end
                addarc(T, idxof[q₁q₂], idxof[n₁n₂], ilabel(e₁), olabel(e₂), weight(e₁) * weight(e₂))
            end
        end
    end
    return T
end

