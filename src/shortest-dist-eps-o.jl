# char-level for debugging
function _oepsdists(T::WFST{N,I,O,W}, src::N;
                                     atol::Real=0, 
                                     rtol::Real= atol>0 ? 0 : 1e-2) where {N,I,O,W}
    δⁿᵉʷ = Dict{N, Dict{I,W}}()  # q=>x=>v
    δᵒˡᵈ = Dict{N, Dict{I,W}}()  # q=>x=>v
    δⁿᵉʷ[src] = Dict(one(I) => one(W))   # path's starting state has -
    δᵒˡᵈ[src] = Dict(one(I) => one(W))   # - unit starting label & weight src=>ϵ=>1
    E = statesof(T) # to access arcs
    M = Set{N}()    # Marked to keep
    S = Set{N}()    # State for iterating
    push!(S, src)
    while !isempty(S)
        q  = pop!(S)
        xv = δᵒˡᵈ[q]
        # q ──arc──► n
        for arc ∈ E[q]
            if !isoeps(arc)  # store the end state of -
                push!(M, q)  # - every pure epsilon path
                continue
            end
            #=          (q) ──i:ϵ/w──► (n)
            ╭─────┬────────╮          ╭─────┬──────────╮
            │ q=> │ x₁=>v₁ │          │ n=> │ x₁i=>v₁w │
            │     │ x₂=>v₂ │──i:ϵ/w──►│     │ x₂i=>v₂w │
            │     │ x₃=>v₃ │          │     │ x₃i=>v₃w │
            ╰─────┴────────╯          ╰─────┴──────────╯=# 
            i = ilabel(arc)
            w = weight(arc)
            n = next(arc)
            # generate δ[n] on demand
            if !haskey(δⁿᵉʷ, n)
                δⁿᵉʷ[n] = Dict{I,W}()
                δᵒˡᵈ[n] = Dict{I,W}()
            end
            # check if δ[n] is changed by new suffix or new weight
            ischanged = false
            for (x, v) ∈ xv
                xi = x * i
                vw = v * w
                # ╭──── xi is new for δ[n] ───╮
                if !haskey(δⁿᵉʷ[n], xi)
                    δⁿᵉʷ[n][xi] = vw
                    δᵒˡᵈ[n][xi] = vw
                    ischanged = true
                    continue
                end
                # ╭── xi is already inside δ[n] ──╮
                # ╰─── maybe a duplicate path ────╯
                nw    = δⁿᵉʷ[n][xi]  # n's w
                nw₊vw = nw + vw      # sum w
                if !isapprox(nw₊vw, nw; atol, rtol)
                    δⁿᵉʷ[n][xi] = nw₊vw
                    δᵒˡᵈ[n][xi] = nw₊vw
                    ischanged = true
                end   
            end
            (ischanged && (n ∉ S)) && push!(S, n)
            isfinal(T, n) && push!(M, n)
        end
        # ╭─ xv is referenced and used before here  ──────╮ 😂
        # │ so do NOT reset right after xv = δᵒˡᵈ[q] step │ 🚫
        # ╰─ only reset weight to zero(W) ────────────────╯ 😪
        for x ∈ keys(δᵒˡᵈ[q])
            δᵒˡᵈ[q][x] = zero(W)
        end
    end
    
    delete!(δⁿᵉʷ, src)
    for k ∈ keys(δⁿᵉʷ)
        (k ∉ M) && delete!(δⁿᵉʷ, k)
    end
    return δⁿᵉʷ
end


"""
    oepsdists(T::WFST{N,I,O,W}, src::N;
                               atol::Real=0,
                               rtol::Real= atol>0 ? 0 : 1e-2) -> qyw::Dict{N, Dict{I,W}} where {N,I,O,W}

Calculate state `src`'s output epsilon closure. The shortest distance is 
determined by stateid=>inputlabels, while in normal epsilon cloure, 
shortest distance is only determined by stateid.

!!! note
    ⚠️ The wfst `T` does **NOT** admit any output-epsilon-cycle, otherwise
    this algorithm will never stop in a loop appending new input labels 
    over and over again 😂 . Check chapter 5 in paper: Generic ε-Removal 
    and Input ε-Normalization Algorithms for Weighted Transducers. The logic
    of output ε-normalization is exactly the same as input ε-normalization.
"""
function oepsdists(T::WFST{N,I,O,W}, src::N;
                                    atol::Real=0, 
                                    rtol::Real= atol>0 ? 0 : 1e-2) where {N,I,O,W}
    
    VI = Vector{I}
    δⁿᵉʷ = Dict{N, Dict{VI,W}}()  # q=>x=>v
    δᵒˡᵈ = Dict{N, Dict{VI,W}}()  # q=>x=>v
    δⁿᵉʷ[src] = Dict(I[] => one(W))   # path's starting state has -
    δᵒˡᵈ[src] = Dict(I[] => one(W))   # - unit starting label & weight src=>ϵ=>1
    E = statesof(T) # to access arcs
    M = Set{N}()    # Marked to keep
    S = Set{N}()    # State for iterating
    push!(S, src)
    while !isempty(S)
        q  = pop!(S)
        xv = δᵒˡᵈ[q]
        # q ──arc──► n
        for arc ∈ E[q]
            if !isoeps(arc)  # store the end state of -
                push!(M, q)  # - every pure epsilon path
                continue
            end
            #=          (q) ──i:ϵ/w──► (n)
            ╭─────┬────────╮          ╭─────┬──────────╮
            │ q=> │ x₁=>v₁ │          │ n=> │ x₁i=>v₁w │
            │     │ x₂=>v₂ │──i:ϵ/w──►│     │ x₂i=>v₂w │
            │     │ x₃=>v₃ │          │     │ x₃i=>v₃w │
            ╰─────┴────────╯          ╰─────┴──────────╯=# 
            i = ilabel(arc)
            w = weight(arc)
            n = next(arc)
            # generate δ[n] on demand
            if !haskey(δⁿᵉʷ, n)
                δⁿᵉʷ[n] = Dict{VI,W}()
                δᵒˡᵈ[n] = Dict{VI,W}()
            end
            # check if δ[n] is changed by new suffix or new weight
            ischanged = false
            for (x, v) ∈ xv
                xi = x ⊡ i
                vw = v * w
                # ╭──── xi is new for δ[n] ───╮
                if !haskey(δⁿᵉʷ[n], xi)
                    δⁿᵉʷ[n][xi] = vw
                    δᵒˡᵈ[n][xi] = vw
                    ischanged = true
                    continue
                end
                # ╭── xi is already inside δ[n] ──╮
                # ╰─── maybe a duplicate path ────╯
                nw    = δⁿᵉʷ[n][xi]  # n's w
                nw₊vw = nw + vw      # sum w
                if !isapprox(nw₊vw, nw; atol, rtol)
                    δⁿᵉʷ[n][xi] = nw₊vw
                    δᵒˡᵈ[n][xi] = nw₊vw
                    ischanged = true
                end   
            end
            (ischanged && (n ∉ S)) && push!(S, n)
            isfinal(T, n) && push!(M, n)
        end
        # ╭─ xv is referenced and used before here  ──────╮ 😂
        # │ so do NOT reset right after xv = δᵒˡᵈ[q] step │ 🚫
        # ╰─ only reset weight to zero(W) ────────────────╯ 😪
        for x ∈ keys(δᵒˡᵈ[q])
            δᵒˡᵈ[q][x] = zero(W)
        end
    end
    
    delete!(δⁿᵉʷ, src)
    for k ∈ keys(δⁿᵉʷ)
        (k ∉ M) && delete!(δⁿᵉʷ, k)
    end
    return δⁿᵉʷ
end


"""
Alias of `oepsdists`
"""
const oϵdists = oepsdists

