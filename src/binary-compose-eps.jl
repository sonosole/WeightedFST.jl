# for detail showing of composition about state-pairs (q₁, q₂, qᶠ)
function _compose1(T₁::WFST{N₁, Li, L, W₁},
                   T₂::WFST{N₂, L, Lo, W₂},
                    Φ::FILTER) where {N₁, N₂, Li, L, Lo, W₁, W₂, FILTER <:EpsilonFilter}
    N = Tuple{N₁,N₂,Int}
    W = promote_type(W₁, W₂)
    T = WFST{N, Li, Lo, W}()
    I = startsof(Φ); I₁ = startsof(T₁); I₂ = startsof(T₂); E₁ = statesof(T₁);
    F = finalsof(Φ); F₁ = finalsof(T₁); F₂ = finalsof(T₂); E₂ = statesof(T₂);
    ⊥ = blockid(Φ)
    Fᴷᵉʸ  = keys(F)
    F₁ᴷᵉʸ = keys(F₁)
    F₂ᴷᵉʸ = keys(F₂)
    S = keys(statesof(T))  # States Set for checking existence
    Q = Vector{N}()        # Vector as a Queue
    for (q₁, w₁) ∈ I₁, (q₂, w₂) ∈ I₂, (qᶠ, wᶠ) ∈ I
        for e₁ ∈ ArcsArcIter(E₁[q₁], epsloopT1(Φ, q₁, Li)), 
            e₂ ∈ ArcsArcIter(E₂[q₂], epsloopT2(Φ, q₂, Lo))
            o₁ = oepsT1(Φ, olabel(e₁))
            i₂ = iepsT2(Φ, ilabel(e₂))
            isequal(⊥, next(Φ, o₁, i₂, qᶠ)) && continue
            q₁q₂qᶠ = tuple(q₁, q₂, qᶠ)
            q₁q₂qᶠ ∉ S && push!(Q, q₁q₂qᶠ)
            addstart(T, q₁q₂qᶠ, w₁ * w₂ * wᶠ)
        end
    end
    while !isempty(Q)
        q₁, q₂, qᶠ = q₁q₂qᶠ = popfirst!(Q)
        (q₁ ∈ F₁ᴷᵉʸ && q₂ ∈ F₂ᴷᵉʸ && qᶠ ∈ Fᴷᵉʸ) && addfinal(T, q₁q₂qᶠ, F₁[q₁] * F₂[q₂] * F[qᶠ])
        for e₁ ∈ ArcsArcIter(E₁[q₁], epsloopT1(Φ, q₁, Li)),
            e₂ ∈ ArcsArcIter(E₂[q₂], epsloopT2(Φ, q₂, Lo))
            o₁ = oepsT1(Φ, olabel(e₁))
            i₂ = iepsT2(Φ, ilabel(e₂))
            nᶠ = next(Φ, o₁, i₂, qᶠ)
            isequal(nᶠ, ⊥) && continue
            n₁n₂nᶠ = tuple(next(e₁), next(e₂), nᶠ)
            n₁n₂nᶠ ∉ S && push!(Q, n₁n₂nᶠ)
            addarc(T, q₁q₂qᶠ, n₁n₂nᶠ, ilabel(e₁), olabel(e₂), weight(e₁) * weight(e₂))
        end
    end
    return T
end


function _compose2(T₁::WFST{N₁, Li, L, W₁},
                   T₂::WFST{N₂, L, Lo, W₂},
                    Φ::FILTER) where {N₁, N₂, Li, L, Lo, W₁, W₂, FILTER <:EpsilonFilter}
    N = Tuple{N₁,N₂,Int}
    W = promote_type(W₁, W₂)
    T = WFST{Int, Li, Lo, W}()
    I = startsof(Φ); I₁ = startsof(T₁); I₂ = startsof(T₂); E₁ = statesof(T₁)
    F = finalsof(Φ); F₁ = finalsof(T₁); F₂ = finalsof(T₂); E₂ = statesof(T₂)
    ⊥ = blockid(Φ)
    Fᴷᵉʸ  = keys(F)
    F₁ᴷᵉʸ = keys(F₁)
    F₂ᴷᵉʸ = keys(F₂)
    count = 0              # state index of T
    idxof = Dict{N,Int}()  # Tuple{N₁,N₂,Int} => Int
    S = keys(idxof)        # States Set for checking existence
    Q = Vector{N}()        # Vector as a Queue
    for (q₁, w₁) ∈ I₁, (q₂, w₂) ∈ I₂, (qᶠ, wᶠ) ∈ I
        for e₁ ∈ ArcsArcIter(E₁[q₁], epsloopT1(Φ, q₁, Li)), 
            e₂ ∈ ArcsArcIter(E₂[q₂], epsloopT2(Φ, q₂, Lo))
            o₁ = oepsT1(Φ, olabel(e₁))
            i₂ = iepsT2(Φ, ilabel(e₂))
            isequal(⊥, next(Φ, o₁, i₂, qᶠ)) && continue
            q₁q₂qᶠ = tuple(q₁, q₂, qᶠ)
            if q₁q₂qᶠ ∉ S
                push!(Q, q₁q₂qᶠ)
                idxof[q₁q₂qᶠ] = count
                count += 1
            end
            addstart(T, idxof[q₁q₂qᶠ], w₁ * w₂ * wᶠ)
        end
    end
    while !isempty(Q)
        q₁, q₂, qᶠ = q₁q₂qᶠ = popfirst!(Q)
        if (q₁ ∈ F₁ᴷᵉʸ) && (q₂ ∈ F₂ᴷᵉʸ) && (qᶠ ∈ Fᴷᵉʸ)
            addfinal(T, idxof[q₁q₂qᶠ], F₁[q₁] * F₂[q₂] * F[qᶠ])
        end
        for e₁ ∈ ArcsArcIter(E₁[q₁], epsloopT1(Φ, q₁, Li)),
            e₂ ∈ ArcsArcIter(E₂[q₂], epsloopT2(Φ, q₂, Lo))
            o₁ = oepsT1(Φ, olabel(e₁))
            i₂ = iepsT2(Φ, ilabel(e₂))
            nᶠ = next(Φ, o₁, i₂, qᶠ)
            isequal(nᶠ, ⊥) && continue
            n₁n₂nᶠ = tuple(next(e₁), next(e₂), nᶠ)
            if n₁n₂nᶠ ∉ S
                push!(Q, n₁n₂nᶠ)
                idxof[n₁n₂nᶠ] = count
                count += 1
            end
            addarc(T, idxof[q₁q₂qᶠ], idxof[n₁n₂nᶠ], ilabel(e₁), olabel(e₂), weight(e₁) * weight(e₂))
        end
    end
    return T
end


# hash both T₁ and T₂, not the best solution
function _compose3(T₁::WFST{N₁, Li, L, W₁},
                   T₂::WFST{N₂, L, Lo, W₂},
                    Φ::FILTER) where {N₁, N₂, Li, L, Lo, W₁, W₂, FILTER <:EpsilonFilter}
    N = Tuple{N₁,N₂,Int}
    W = promote_type(W₁, W₂)
    T = WFST{Int, Li, Lo, W}()

    I = startsof(Φ); I₁ = startsof(T₁); F₁ = finalsof(T₁); E₁ = statesof(T₁)
    F = finalsof(Φ); I₂ = startsof(T₂); F₂ = finalsof(T₂); E₂ = statesof(T₂)
    εs =  geteps(Φ); # all epsilons of filter
    ⊥ = blockid(Φ); # block state of epsilon filter
    Fᴷᵉʸ  = keys(F)
    F₁ᴷᵉʸ = keys(F₁)
    F₂ᴷᵉʸ = keys(F₂)
   
    # hash T₁'s arcs by (stateid, osymbol)
    nullarcs₁  = Vector{Arc{N₁,Li,L,W₁}}()
    dictarcs₁  = Dict{Tuple{N₁,L}, Vector{Arc{N₁,Li,L,W₁}}}()
    qo2arcsᵏᵉʸ = keys(dictarcs₁)

    # hash T₂'s arcs by (stateid, isymbol)
    nullarcs₂  = Vector{Arc{N₂,L,Lo,W₂}}()
    dictarcs₂  = Dict{Tuple{N₂,L}, Vector{Arc{N₂,L,Lo,W₂}}}()
    qi2arcsᵏᵉʸ = keys(dictarcs₂)

    count = 0              # state index of T
    idxof = Dict{N,Int}()  # Tuple{N₁,N₂,Int} => Int
    S = keys(idxof)        # States Set for checking existence
    Q = Vector{N}()        # Vector as a Queue
    M₁ = Set{N₁}()         # mark states have seen visited of T₁
    M₂ = Set{N₂}()         # mark states have seen visited of T₂
    for (q₁, w₁) ∈ I₁, (q₂, w₂) ∈ I₂, (qᶠ, wᶠ) ∈ I
        for e₁ ∈ ArcsArcIter(E₁[q₁], epsloopT1(Φ, q₁, Li)), 
            e₂ ∈ ArcsArcIter(E₂[q₂], epsloopT2(Φ, q₂, Lo))
            o₁ = oepsT1(Φ, olabel(e₁))
            i₂ = iepsT2(Φ, ilabel(e₂))
            isequal(⊥, next(Φ, o₁, i₂, qᶠ)) && continue
            q₁q₂qᶠ = tuple(q₁, q₂, qᶠ)
            if q₁q₂qᶠ ∉ S
                push!(Q, q₁q₂qᶠ)
                idxof[q₁q₂qᶠ] = count
                count += 1
            end
            addstart(T, idxof[q₁q₂qᶠ], w₁ * w₂ * wᶠ)
        end
    end

    while !isempty(Q)
        q₁, q₂, qᶠ = q₁q₂qᶠ = popfirst!(Q)
        if (q₁ ∈ F₁ᴷᵉʸ) && (q₂ ∈ F₂ᴷᵉʸ) && (qᶠ ∈ Fᴷᵉʸ)
            addfinal(T, idxof[q₁q₂qᶠ], F₁[q₁] * F₂[q₂] * F[qᶠ])
        end
        # ──────────── get matching symbols of T₁ and T₂ ────────────
        oset = Set{L}(); for e₁ ∈ E₁[q₁] push!(oset, olabel(e₁)) end # contain x and maybe ε
        iset = Set{L}(); for e₂ ∈ E₂[q₂] push!(iset, ilabel(e₂)) end # contain x and maybe ε
        xset = intersect(oset, iset)  # contain x and maybe ε
        setdiff!(xset, one(L))        # remove real ε if it exists
        union!(xset, εs)              # add filter's virtual epsilons, now xset = {x,ε₁,ε₂}
        # ──────────── hash arcs of T₁ ────────────
        if q₁ ∉ M₁
            for e₁ ∈ ArcsArcIter(E₁[q₁], epsloopT1(Φ, q₁, Li)) # with q─ε:ε₁─►q
                qo = tuple(q₁, oepsT1(Φ, olabel(e₁))) # (q₁, x/ε₁/ε₂)
                if qo ∉ qo2arcsᵏᵉʸ
                    dictarcs₁[qo] = Vector{Arc{N₁,Li,L,W₁}}()
                end
                push!(dictarcs₁[qo], e₁)
            end
            push!(M₁, q₁)
        end
        # ──────────── hash arcs of T₂ ────────────
        if q₂ ∉ M₂
            for e₂ ∈ ArcsArcIter(E₂[q₂], epsloopT2(Φ, q₂, Lo)) # with q─ε₂:ε─►q
                qi = tuple(q₂, iepsT2(Φ, ilabel(e₂))) # (q₂, x/ε₁/ε₂)
                if qi ∉ qi2arcsᵏᵉʸ
                    dictarcs₂[qi] = Vector{Arc{N₂,L,Lo,W₂}}()
                end
                push!(dictarcs₂[qi], e₂)
            end
            push!(M₂, q₂)
        end

        for x ∈ xset,
            e₁ ∈ get(dictarcs₁, (q₁,x), nullarcs₁),
            e₂ ∈ get(dictarcs₂, (q₂,x), nullarcs₂)

            o₁ = oepsT1(Φ, olabel(e₁)) # o₁ or Φ.ε₂
            i₂ = iepsT2(Φ, ilabel(e₂)) # i₂ or Φ.ε₁
            nᶠ = next(Φ, o₁, i₂, qᶠ)
            isequal(nᶠ, ⊥) && continue

            n₁n₂nᶠ = tuple(next(e₁), next(e₂), nᶠ)
            if n₁n₂nᶠ ∉ S
                push!(Q, n₁n₂nᶠ)
                idxof[n₁n₂nᶠ] = count
                count += 1
            end
            i = ilabel(e₁)
            o = olabel(e₂)
            w = weight(e₁) * weight(e₂)
            addarc(T, idxof[q₁q₂qᶠ], idxof[n₁n₂nᶠ], i, o, w)
        end
    end
    return T
end



"""
    compose(T₁::WFST{N₁, Li, L, W₁},
            T₂::WFST{N₂, L, Lo, W₂},
             Φ::FILTER) where {N₁, N₂, Li, L, Lo, W₁, W₂, FILTER <:EpsilonFilter}

Generic composition of two WFSTs, i.e. `T = T₁ ∘ T₂` by an `Φ::EpsilonFilter`
"""
function compose(T₁::WFST{N₁, Li, L, W₁},
                 T₂::WFST{N₂, L, Lo, W₂},
                  Φ::FILTER) where {N₁, N₂, Li, L, Lo, W₁, W₂, FILTER <:EpsilonFilter}
    N = Tuple{N₁,N₂,Int}
    W = promote_type(W₁, W₂)
    T = WFST{Int, Li, Lo, W}()
    I = startsof(Φ); I₁ = startsof(T₁); I₂ = startsof(T₂); E₁ = statesof(T₁)
    F = finalsof(Φ); F₁ = finalsof(T₁); F₂ = finalsof(T₂); E₂ = statesof(T₂)
    Fᴷᵉʸ  = keys(F)
    F₁ᴷᵉʸ = keys(F₁)
    F₂ᴷᵉʸ = keys(F₂)
    # ──── hash T₁'s arcs by (stateid, osymbol)
    nullarcs₁  = Vector{Arc{N₁,Li,L,W₁}}()
    dictarcs₁  = Dict{Tuple{N₁,L}, Vector{Arc{N₁,Li,L,W₁}}}()
    qo2arcsᵏᵉʸ = keys(dictarcs₁)
    # ──── hash T₂'s arcs by (stateid, isymbol)
    nullarcs₂  = Vector{Arc{N₂,L,Lo,W₂}}()
    dictarcs₂  = Dict{Tuple{N₂,L}, Vector{Arc{N₂,L,Lo,W₂}}}()
    qi2arcsᵏᵉʸ = keys(dictarcs₂)
    # ──── hash filter in two directions
    qi2no = Dict{Tuple{Int,L}, Vector{Tuple{Int,L}}}()
    qo2ni = Dict{Tuple{Int,L}, Vector{Tuple{Int,L}}}()
    for (q, arcs) ∈ statesof(filterof(Φ)), e ∈ arcs
        qi = tuple(q, ilabel(e))
        qo = tuple(q, olabel(e))
        no = tuple(next(e), olabel(e))
        ni = tuple(next(e), ilabel(e))
        if !haskey(qi2no, qi) qi2no[qi] = Vector{Tuple{Int,L}}() end; push!(qi2no[qi], no)
        if !haskey(qo2ni, qo) qo2ni[qo] = Vector{Tuple{Int,L}}() end; push!(qo2ni[qo], ni)
    end
    count = 0              # state index of T
    idxof = Dict{N,Int}()  # Tuple{N₁,N₂,Int} => Int
    S = keys(idxof)        # States Set for checking existence
    Q = Vector{N}()        # Vector as a Queue
    M₁ = Set{N₁}()         # mark states have seen visited of T₁
    M₂ = Set{N₂}()         # mark states have seen visited of T₂
    ⊥ = blockid(Φ)        # block state of epsilon filter
    for (q₁, w₁) ∈ I₁, (q₂, w₂) ∈ I₂, (qᶠ, wᶠ) ∈ I
        for e₁ ∈ ArcsArcIter(E₁[q₁], epsloopT1(Φ, q₁, Li)), 
            e₂ ∈ ArcsArcIter(E₂[q₂], epsloopT2(Φ, q₂, Lo))
            o₁ = oepsT1(Φ, olabel(e₁))
            i₂ = iepsT2(Φ, ilabel(e₂))
            isequal(⊥, next(Φ, o₁, i₂, qᶠ)) && continue
            q₁q₂qᶠ = tuple(q₁, q₂, qᶠ)
            if q₁q₂qᶠ ∉ S
                push!(Q, q₁q₂qᶠ)
                idxof[q₁q₂qᶠ] = count
                count += 1
            end
            addstart(T, idxof[q₁q₂qᶠ], w₁ * w₂ * wᶠ)
        end
    end

    while !isempty(Q)
        q₁, q₂, qᶠ = q₁q₂qᶠ = popfirst!(Q)
        if (q₁ ∈ F₁ᴷᵉʸ) && (q₂ ∈ F₂ᴷᵉʸ) && (qᶠ ∈ Fᴷᵉʸ)
            addfinal(T, idxof[q₁q₂qᶠ], F₁[q₁] * F₂[q₂] * F[qᶠ])
        end
        # self-adaptive hashing, longer one is hashed
        if length(E₁[q₁]) < length(E₂[q₂])
            if q₂ ∉ M₂
                push!(M₂, q₂)
                # ── real arcs of q₂ ──
                for e₂ ∈ E₂[q₂]
                    qi = tuple(q₂, iepsT2(Φ, ilabel(e₂))) # (q, x/ε₁)
                    if qi ∉ qi2arcsᵏᵉʸ
                        dictarcs₂[qi] = Vector{Arc{N₂,L,Lo,W₂}}()
                    end
                    push!(dictarcs₂[qi], e₂)
                end
                # ── virtual self loop of q₂ ──
                e₂ = epsloopT2(Φ, q₂, Lo)
                qi = tuple(q₂, epsloopT2(Φ)) # (q, ε₂)
                dictarcs₂[qi] = Arc{N₂,L,Lo,W₂}[e₂]
            end
            for e₁ ∈ ArcsArcIter(E₁[q₁], epsloopT1(Φ, q₁, Li)) # with q─ε:ε₁─►q
                o₁ = oepsT1(Φ, olabel(e₁))
                for (nᶠ,o) ∈ get(qi2no, (qᶠ,o₁), Tuple{Int,L}[(0,o₁)]),
                    e₂ ∈ get(dictarcs₂, (q₂,o), nullarcs₂)
                    n₁n₂nᶠ = tuple(next(e₁), next(e₂), nᶠ)
                    if n₁n₂nᶠ ∉ S
                        push!(Q, n₁n₂nᶠ)
                        idxof[n₁n₂nᶠ] = count
                        count += 1
                    end
                    addarc(T, idxof[q₁q₂qᶠ], idxof[n₁n₂nᶠ], ilabel(e₁), olabel(e₂), weight(e₁) * weight(e₂))
                end
            end
        else
            if q₁ ∉ M₁
                push!(M₁, q₁)
                # ── real arcs of q₁ ──
                for e₁ ∈ E₁[q₁]
                    qo = tuple(q₁, oepsT1(Φ, olabel(e₁))) # (q₁, x/ε₂)
                    if qo ∉ qo2arcsᵏᵉʸ
                        dictarcs₁[qo] = Vector{Arc{N₁,Li,L,W₁}}()
                    end
                    push!(dictarcs₁[qo], e₁)
                end
                # ── virtual self loop of q₁ ──
                e₁ = epsloopT1(Φ, q₁, Li)
                qo = tuple(q₁, epsloopT1(Φ)) # (q₁, ε₁)
                dictarcs₁[qo] = Arc{N₁,Li,L,W₁}[e₁]
            end
            for e₂ ∈ ArcsArcIter(E₂[q₂], epsloopT2(Φ, q₂, Lo)) # with q─ε₂:ε─►q
                i₂ = iepsT2(Φ, ilabel(e₂))
                for (nᶠ,i) ∈ get(qo2ni, (qᶠ,i₂), Tuple{Int,L}[(0,i₂)]), 
                    e₁ ∈ get(dictarcs₁, (q₁,i), nullarcs₁)
                    n₁n₂nᶠ = tuple(next(e₁), next(e₂), nᶠ)
                    if n₁n₂nᶠ ∉ S
                        push!(Q, n₁n₂nᶠ)
                        idxof[n₁n₂nᶠ] = count
                        count += 1
                    end
                    addarc(T, idxof[q₁q₂qᶠ], idxof[n₁n₂nᶠ], ilabel(e₁), olabel(e₂), weight(e₁) * weight(e₂))
                end
            end
        end
    end
    return T
end


function (Φ::EpsilonFilter)(T₁::WFST{N₁, Li, L, W₁},
                            T₂::WFST{N₂, L, Lo, W₂}) where {N₁, N₂, Li, L, Lo, W₁, W₂}
    return compose(T₁, T₂, Φ)
end

