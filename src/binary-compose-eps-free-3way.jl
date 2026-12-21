# 原始实现
function _compose(T₁::WFST{N₁, A, B, W₁},
                  T₂::WFST{N₂, B, C, W₂},
                  T₃::WFST{N₃, C, D, W₃}) where {N₁, N₂, N₃, A, B, C, D, W₁, W₂, W₃}
    N = Tuple{N₁,N₂,N₃}
    W = promote_type(W₁, W₂, W₃)
    T = WFST{Int, A, D, W}()

    E₁ = statesof(T₁); I₁ = startsof(T₁); F₁ = finalsof(T₁);
    E₂ = statesof(T₂); I₂ = startsof(T₂); F₂ = finalsof(T₂);
    E₃ = statesof(T₃); I₃ = startsof(T₃); F₃ = finalsof(T₃);

    count = zero(Int)     # state index of T
    idxof = Dict{N,Int}() # Tuple{N₁,N₂,N₃} => Int
    S = keys(idxof)       # States Set for checking existence
    Q = Vector{N}()       # Vector as a Queue

    #= ONLY the initial states with composable arcs 
    are collected for the subsequent while loop =#
    for (q₁, w₁) ∈ I₁, (q₂, w₂) ∈ I₂, (q₃, w₃) ∈ I₃
        for e₁ ∈ E₁[q₁], e₂ ∈ E₂[q₂], e₃ ∈ E₃[q₃]
            if ismatched(e₁, e₂, e₃)
                q₁q₂q₃ = tuple(q₁, q₂, q₃)
                if q₁q₂q₃ ∉ S
                    push!(Q, q₁q₂q₃)
                    idxof[q₁q₂q₃] = count
                    count += 1
                end
                addstart(T, idxof[q₁q₂q₃], w₁ * w₂ * w₃)
            end
        end
    end

    while !isempty(Q)
        q₁, q₂, q₃ = q₁q₂q₃ = popfirst!(Q)

        if haskey(F₁, q₁) && haskey(F₂, q₂) && haskey(F₃, q₃)
            addfinal(T, idxof[q₁q₂q₃], F₁[q₁] * F₂[q₂] * F₃[q₃])
        end

        for e₁ ∈ E₁[q₁], e₃ ∈ E₃[q₃]
            # collect matched e₂ arcs
            G = Vector{Arc{N₂,B,C,W₂}}()
            for e₂ ∈ E₂[q₂]
                ismatched(e₁, e₂, e₃) && push!(G, e₂)
            end
            #= apply centre strategy, big edit 
            distance fst benifits from this =#
            for e₂ ∈ G
                n₁n₂n₃ = tuple(next(e₁), next(e₂), next(e₃))
                if n₁n₂n₃ ∉ S
                    push!(Q, n₁n₂n₃)
                    idxof[n₁n₂n₃] = count
                    count += 1
                end
                i = ilabel(e₁)
                o = olabel(e₃)
                w = weight(e₁) * weight(e₂) * weight(e₃)
                addarc(T, idxof[q₁q₂q₃], idxof[n₁n₂n₃], i, o, w)
            end
        end
    end
    return T
end


# 哈希化中间FST的边
"""
    compose(T₁::WFST{N₁, A, B, W₁},
            T₂::WFST{N₂, B, C, W₂},
            T₃::WFST{N₃, C, D, W₃}) -> T::WFST{Int, A, D, promote_type(W₁, W₂, W₃)} where {N₁, N₂, N₃, A, B, C, D, W₁, W₂, W₃}

Compose `T₁` `T₂` and `T₃` lazily. Thus `T == T₁ ∘ T₂ ∘ T₃`. This is also called 3-way-composition. 
`compose(T₁, T₂, T₃)` is faster than `compose(compose(T₁, T₂),T₃)`
!!! note 
    `T₁` `T₂` and `T₃` shall be all epsilon free WFSTs.
"""
function compose(T₁::WFST{N₁, A, B, W₁},
                 T₂::WFST{N₂, B, C, W₂},
                 T₃::WFST{N₃, C, D, W₃}) where {N₁, N₂, N₃, A, B, C, D, W₁, W₂, W₃}
    N = Tuple{N₁,N₂,N₃}
    W = promote_type(W₁, W₂, W₃)
    T = WFST{Int, A, D, W}()

    E₁ = statesof(T₁); I₁ = startsof(T₁); F₁ = finalsof(T₁);
    E₂ = statesof(T₂); I₂ = startsof(T₂); F₂ = finalsof(T₂);
    E₃ = statesof(T₃); I₃ = startsof(T₃); F₃ = finalsof(T₃);
    
    nullarcs    = Vector{Arc{N₂, B, C, W₂}}()
    dictarcs    = Dict{Tuple{N₂, B, C}, Vector{Arc{N₂, B, C, W₂}}}()
    qio2arcsᵏᵉʸ = keys(dictarcs)

    count = zero(Int)     # state index of T
    idxof = Dict{N,Int}() # Tuple{N₁,N₂,N₃} => Int
    S = keys(idxof)       # States Set for checking existence
    Q = Vector{N}()       # Vector as a Queue
    M = Set{N₂}()         # mark states have seen visited

    #= ONLY the initial states with composable arcs 
    are collected for the subsequent while loop =#
    for (q₁, w₁) ∈ I₁, (q₂, w₂) ∈ I₂, (q₃, w₃) ∈ I₃
        for e₁ ∈ E₁[q₁], e₂ ∈ E₂[q₂], e₃ ∈ E₃[q₃]
            if ismatched(e₁, e₂, e₃)
                q₁q₂q₃ = tuple(q₁, q₂, q₃)
                if q₁q₂q₃ ∉ S
                    push!(Q, q₁q₂q₃)
                    idxof[q₁q₂q₃] = count
                    count += 1
                end
                addstart(T, idxof[q₁q₂q₃], w₁ * w₂ * w₃)
            end
        end
    end

    while !isempty(Q)
        q₁, q₂, q₃ = q₁q₂q₃ = popfirst!(Q)

        if haskey(F₁, q₁) && haskey(F₂, q₂) && haskey(F₃, q₃)
            addfinal(T, idxof[q₁q₂q₃], F₁[q₁] * F₂[q₂] * F₃[q₃])
        end

        if q₂ ∉ M  # ─────── make dict on demand ──────────────╮
            for e₂ ∈ E₂[q₂]
                qio = tuple(q₂, ilabel(e₂), olabel(e₂))
                if qio ∉ qio2arcsᵏᵉʸ
                    dictarcs[qio] = Vector{Arc{N₂, B, C, W₂}}()
                end
                push!(dictarcs[qio], e₂)
            end
            push!(M, q₂)
        end  # ─────────────────────────────────────────────────╯

        for e₁ ∈ E₁[q₁], e₃ ∈ E₃[q₃]
            qio = tuple(q₂, olabel(e₁), ilabel(e₃))
            for e₂ ∈ get(dictarcs, qio, nullarcs)
                n₁n₂n₃ = tuple(next(e₁), next(e₂), next(e₃))
                if n₁n₂n₃ ∉ S
                    push!(Q, n₁n₂n₃)
                    idxof[n₁n₂n₃] = count
                    count += 1
                end
                i = ilabel(e₁)
                o = olabel(e₃)
                w = weight(e₁) * weight(e₂) * weight(e₃)
                addarc(T, idxof[q₁q₂q₃], idxof[n₁n₂n₃], i, o, w)
            end
        end
    end
    return T
end


function matchcompose3way(T₁::WFST{N₁, String, String, W₁},
                          T₂::WFST{N₂, String, String, W₂},
                          ε₁::String="ε₁",
                          ε₂::String="ε₂") where {N₁, N₂, W₁, W₂}  
    M = epsmatcher(T₁, T₂)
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
    return compose(T₁, M ,T₂)
end

