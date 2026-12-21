# char-level for debugging
function _iepsdists(T::WFST{N,I,O,W}, src::N;
                                    atol::Real=0, 
                                    rtol::Real= atol>0 ? 0 : 1e-2) where {N,I,O,W}
    δⁿᵉʷ = Dict{N, Dict{O,W}}()  # q=>y=>v
    δᵒˡᵈ = Dict{N, Dict{O,W}}()  # q=>y=>v
    δⁿᵉʷ[src] = Dict(one(O) => one(W))   # path's starting state has -
    δᵒˡᵈ[src] = Dict(one(O) => one(W))   # - unit starting label & weight src=>ϵ=>1
    E = statesof(T) # to access arcs
    M = Set{N}()    # Marked to keep
    S = Set{N}()    # State for iterating
    push!(S, src)
    while !isempty(S)
        q  = pop!(S)
        yv = δᵒˡᵈ[q]
        # q ──arc──► n
        for arc ∈ E[q]
            if !isieps(arc)  # store the end state of -
                push!(M, q)  # - every pure epsilon path
                continue
            end
            #=          (q) ──ϵ:o/w──► (n)
            ╭─────┬────────╮          ╭─────┬──────────╮
            │ q=> │ y₁=>v₁ │          │ n=> │ y₁o=>v₁w │
            │     │ y₂=>v₂ │──ϵ:o/w──►│     │ y₂o=>v₂w │
            │     │ y₃=>v₃ │          │     │ y₃o=>v₃w │
            ╰─────┴────────╯          ╰─────┴──────────╯=# 
            o = olabel(arc)
            w = weight(arc)
            n = next(arc)
            # generate δ[n] on demand
            if !haskey(δⁿᵉʷ, n)
                δⁿᵉʷ[n] = Dict{O,W}()
                δᵒˡᵈ[n] = Dict{O,W}()
            end
            # check if δ[n] is changed by new suffix or new weight
            ischanged = false
            for (y, v) ∈ yv
                yo = y * o
                vw = v * w
                # ╭──── yo is new for δ[n] ───╮
                if !haskey(δⁿᵉʷ[n], yo)
                    δⁿᵉʷ[n][yo] = vw
                    δᵒˡᵈ[n][yo] = vw
                    ischanged = true
                    continue
                end
                # ╭── yo is already inside δ[n] ──╮
                # ╰─── maybe a duplicate path ────╯
                nw    = δⁿᵉʷ[n][yo]  # n's w
                nw₊vw = nw + vw      # sum w
                if !isapprox(nw₊vw, nw; atol, rtol)
                    δⁿᵉʷ[n][yo] = nw₊vw
                    δᵒˡᵈ[n][yo] = nw₊vw
                    ischanged = true
                end   
            end
            (ischanged && (n ∉ S)) && push!(S, n)
            isfinal(T, n) && push!(M, n)
        end
        # ╭─ yv is referenced and used before here  ──────╮ 😂
        # │ so do NOT reset right after yv = δᵒˡᵈ[q] step │ 🚫
        # ╰─ only reset weight to zero(W) ────────────────╯ 😪
        for y ∈ keys(δᵒˡᵈ[q])
            δᵒˡᵈ[q][y] = zero(W)
        end
    end
    
    delete!(δⁿᵉʷ, src)
    for k ∈ keys(δⁿᵉʷ)
        (k ∉ M) && delete!(δⁿᵉʷ, k)
    end
    return δⁿᵉʷ
end


# symbol level for real usage
"""
    iepsdists(T::WFST{N,I,O,W}, src::N;
                               atol::Real=0,
                               rtol::Real= atol>0 ? 0 : 1e-2) -> qyw::Dict{N, Dict{O,W}} where {N,I,O,W}

Calculate state `src`'s input epsilon closure. The shortest distance is 
determined by stateid=>outputlabels, while in normal epsilon cloure, 
shortest distance is only determined by stateid.

!!! note
    ⚠️ The wfst `T` does **NOT** admit any input-epsilon-cycle, otherwise
    this algorithm will never stop in a loop appending new output labels 
    over and over again 😂 . Check chapter 5 in paper: Generic ε-Removal 
    and Input ε-Normalization Algorithms for Weighted Transducers
"""
function iepsdists(T::WFST{N,I,O,W}, src::N;
                                    atol::Real=0, 
                                    rtol::Real= atol>0 ? 0 : 1e-2) where {N,I,O,W}
    VO = Vector{O}
    δⁿᵉʷ = Dict{N, Dict{VO,W}}()  # q=>y=>v
    δᵒˡᵈ = Dict{N, Dict{VO,W}}()  # q=>y=>v
    δⁿᵉʷ[src] = Dict(O[] => one(W))   # path's starting state has -
    δᵒˡᵈ[src] = Dict(O[] => one(W))   # - unit starting label & weight src=>ϵ=>1
    E = statesof(T) # to access arcs
    M = Set{N}()    # Marked to keep
    S = Set{N}()    # State for iterating
    push!(S, src)
    while !isempty(S)
        q  = pop!(S)
        yv = δᵒˡᵈ[q]
        # q ──arc──► n
        for arc ∈ E[q]
            if !isieps(arc)  # store the end state of -
                push!(M, q)  # - every pure epsilon path
                continue
            end
            #=          (q) ──ϵ:o/w──► (n)
            ╭─────┬────────╮          ╭─────┬──────────╮
            │ q=> │ y₁=>v₁ │          │ n=> │ y₁o=>v₁w │
            │     │ y₂=>v₂ │──ϵ:o/w──►│     │ y₂o=>v₂w │
            │     │ y₃=>v₃ │          │     │ y₃o=>v₃w │
            ╰─────┴────────╯          ╰─────┴──────────╯=# 
            o = olabel(arc)
            w = weight(arc)
            n = next(arc)
            # generate δ[n] on demand
            if !haskey(δⁿᵉʷ, n)
                δⁿᵉʷ[n] = Dict{VO,W}()
                δᵒˡᵈ[n] = Dict{VO,W}()
            end
            # check if δ[n] is changed by new suffix or new weight
            ischanged = false
            for (y, v) ∈ yv
                yo = y ⊡ o
                vw = v * w
                # ╭──── yo is new for δ[n] ───╮
                if !haskey(δⁿᵉʷ[n], yo)
                    δⁿᵉʷ[n][yo] = vw
                    δᵒˡᵈ[n][yo] = vw
                    ischanged = true
                    continue
                end
                # ╭── yo is already inside δ[n] ──╮
                # ╰─── maybe a duplicate path ────╯
                nw    = δⁿᵉʷ[n][yo]  # n's w
                nw₊vw = nw + vw      # sum w
                if !isapprox(nw₊vw, nw; atol, rtol)
                    δⁿᵉʷ[n][yo] = nw₊vw
                    δᵒˡᵈ[n][yo] = nw₊vw
                    ischanged = true
                end   
            end
            (ischanged && (n ∉ S)) && push!(S, n)
            isfinal(T, n) && push!(M, n)
        end
        # ╭─ yv is referenced and used before here  ──────╮ 😂
        # │ so do NOT reset right after yv = δᵒˡᵈ[q] step │ 🚫
        # ╰─ only reset weight to zero(W) ────────────────╯ 😪
        for y ∈ keys(δᵒˡᵈ[q])
            δᵒˡᵈ[q][y] = zero(W)
        end
    end
    
    delete!(δⁿᵉʷ, src)
    for k ∈ keys(δⁿᵉʷ)
        (k ∉ M) && delete!(δⁿᵉʷ, k)
    end
    return δⁿᵉʷ
end


"""
Alias of `iepsdists`
"""
const iϵdists = iepsdists

