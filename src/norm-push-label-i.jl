## ------------------------------------------------------------------ ##
## -------------------  push towards start states ------------------- ##
## ------------------------------------------------------------------ ##

"""
    ipotential2final(FST::WFST{N,I,O,W}) where {N,I <:AbstractString,O,W}

Potential of output label realized by considering 
each output label as a weight in a string semiring.
# Math
``V[s] = ⨁ₚ o[p]``, where ``p ∈ Path(s → F)``, it's the longest common prefix 
from the final states to all states of `FST`
"""
function ipotential2final(FST::WFST{N,I,O,W}) where {N,I <:AbstractString,O,W}
    # ∞ = Infstr()  # infty string ∞, like zero(String)
    # ϵ = one(I)    # empty string "", like one(String)
    T = promote_type(Infstr, I)
    Q = statesof(FST)
    V = Dict{N,T}()
    r = Dict{N,T}()
    for q ∈ keys(Q)
        V[q] = Infstr()  # longest common prefix between q and F
        r[q] = Infstr()  # str added to d[q] since last time q was extracted from S
    end

    S = Set{N}()
    for q ∈ keys(FST.finals)
        V[q] = one(I)
        r[q] = one(I)
        push!(S, q)
    end

    #= reverse arc and just save state and output info
    i.e.  A ───(i:o/w)───► B   ⇒   B ───(o)───► A  =#
    E = Dict{N, Vector{Tuple{T,N}}}()
    for (src, arcs) ∈ Q
        for e ∈ arcs
            dst = next(e)
            keyvecpush!(E, dst, (ilabel(e), src))
        end
        if !haskey(E, src)
            E[src] = Vector{Tuple{T,N}}()
        end
    end

    while !isempty(S)
        q = pop!(S)
        R = r[q]
        r[q] = Infstr()
        for (a, n) ∈ E[q]
            Vn = V[n]
            Ra = a * R # not R*a 𓆣
            LC = ˡᶜᵖʳᵉᶠⁱˣ(Vn, Ra)
            if !isequal(Vn, LC)
                V[n] = LC
                r[n] = LC
                n ∉ S && push!(S, n)
            end
        end
    end
    return V
end


"""
    pushi2start(T::WFST) -> T

Push input labels towards start states. This operation reduces searching time, 
since it can help to filter the path earlier and improve the pruning effect.
"""
function pushi2start(T::WFST)
    V = ipotential2final(T)
    E = statesof(T)
    # V[q] ─── ilabel(e) ───► V[next(e)]
    for (q, arcs) ∈ E, e ∈ arcs
        e.i = ilabel(e) * V[next(e)] / V[q]
    end
    # special treatment for starts
    for q ∈ keys(startsof(T)), e ∈ E[q]
        Vq = V[q]
        if !isone(Vq)
            e.i = V[q]
        end
    end
    return T
end



## ------------------------------------------------------------------ ##
## -------------------  push towards final states ------------------- ##
## ------------------------------------------------------------------ ##

"""
    ipotential2start(FST::WFST{N,I,O,W}) where {N,I <:AbstractString,O,W}

Potential of output label realized by considering 
each output label as a weight in a string semiring.
# Math
``V[s] = ⨁ₚ o[p]``, where ``p ∈ Path(I → s)``, it's the longest common suffix 
from the start states to all states of `FST`
"""
function ipotential2start(FST::WFST{N,I,O,W}) where {N,I <:AbstractString,O,W}
    # ∞ = Infstr()  # infty string ∞, like zero(String)
    # ϵ = one(I)    # empty string "", like one(String)
    T = promote_type(Infstr, I)
    V = Dict{N,T}()
    r = Dict{N,T}()
    E = statesof(FST)
    for q ∈ keys(E)
        V[q] = Infstr()  # longest common suffix between q and F
        r[q] = Infstr()  # str added to d[q] since last time q was extracted from S
    end

    S = Set{N}()
    for q ∈ keys(FST.starts)
        V[q] = one(I)
        r[q] = one(I)
        push!(S, q)
    end

    while !isempty(S)
        q = pop!(S)
        R = r[q]
        r[q] = Infstr()
        for arc ∈ E[q]
            a = ilabel(arc)
            n = next(arc)
            Vn = V[n]
            Ra = R * a # not a*R 𓆣
            LC = ˡᶜˢᵘᶠᶠⁱˣ(Vn, Ra)
            if !isequal(Vn, LC)
                V[n] = LC
                r[n] = LC
                n ∉ S && push!(S, n)
            end
        end
    end
    return V
end


"""
    pushi2final(T::WFST) -> T

Push input labels towards final states. This operation reduces searching time, 
since it can help to filter the path earlier and improve the pruning effect.
"""
function pushi2final(T::WFST)
    V = ipotential2start(T)
    E = statesof(T)
    # V[q] ─── ilabel(e) ───► V[next(e)]
    for (q, arcs) ∈ E, e ∈ arcs
        e.i = ᵈᵉˢᵘᶠᶠⁱˣ(V[q] * ilabel(e), V[next(e)])
    end
    # special treatment for finals
    for q ∈ keys(finalsof(T)), e ∈ E[q]
        Vq = V[q]
        if !isone(Vq)
            e.i = V[q]
        end
    end
    return T
end


"""
    pushi(T::WFST, direction::String="tostart") -> T

Push input label to **start** or **final** states. This operation reduces searching time, 
since by looking ahead the weight, unpromissing paths can be ignored in the 
early stage of the search. `atol` or `rtol` is used to control the accuracy 
for calculating the potential. The `direction` is either `\"tostart\"` or `\"tofinal\"`
"""
function pushi(T::WFST, direction::String="tostart")
    isequal(direction, "tostart") && return pushi2start(T)
    isequal(direction, "tofinal") && return pushi2final(T)
    @error "the direction is either \"tostart\" or \"tofinal\""
end

