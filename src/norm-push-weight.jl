## ------------------------------------------------------------------ ##
## ◄------------------  push towards start states ◄------------------ ##
## ------------------------------------------------------------------ ##

"""
    wpotential2final(FST::WFST{N,I,O,W}; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-2) where {N,I,O,W}

`W` shall be a k-closed semiring, since it is impossible to deal with infinite paths. 
The tropical semiring is 0-closed. The log semiring or prob semiring is k-closed if we 
disregard small differences between weights, in such cases `atol` or `rtol` is used to 
control the accuracy. In addition, the algorithm admits any queue discipline, a priority 
queue in which the state with the largest potential is popped first is often chosen, 
because potentials become larger and fixed earlier. 

# Math
``V[s] = ⨁ ₚ w[p]``, where ``p ∈ Path(ⓢ ➝ Ⓕ )``, it's the shortest 
distances from the final states to all states of `FST` with 
final weights included under semiring {min,+/*} semantics.

# Diagram of Concept
     potential2final
    │░░░░░░░░░░░░███│ s1 ➝  Ⓕ
    │░░░░░░░░░░░████│ s2 ➝  Ⓕ
    │███████████████│ s3 ➝  Ⓕ
    │░░░░░░░░░░█████│ s4 ➝  Ⓕ
    │░░░░░░░████████│ s5 ➝  Ⓕ
    │░░░░░░░░░░░░░░█│ s6 ➝  Ⓕ
    └►start   final◄┘
Just imagine the distances of paths are quantified as the number of solid bricks █.
For visual effect, the lengths are aligned with the longest path.
"""
function wpotential2final(FST::WFST{N,I,O,W}; atol::Real= 0,
                                             rtol::Real= atol>0 ? 0 : 1e-2) where {N,I,O,W}
    o = zero(W)
    V = Dict{N,W}()
    r = Dict{N,W}()
    for q ∈ keys(FST.states)
        V[q] = o  # shortest distance between p and q
        r[q] = o  # weights added to d[q] since last time q was extracted from S
    end

    S = Set{N}()
    for (q, w) ∈ finalsof(FST)
        V[q] = w
        r[q] = w
        push!(S, q)
    end

    #= reverse arc and just save state and weight info
    i.e.  A ───(i:o/w)───► B   ⇒   B ───(w)───► A  =#
    E = Dict{N, Vector{Tuple{W,N}}}()
    for (src, arcs) ∈ statesof(FST)
        for e ∈ arcs
            dst = next(e)
            keyvecpush!(E, dst, (weight(e), src))
        end
        if !haskey(E, src)
            E[src] = Vector{Tuple{W,N}}()
        end
    end

    while !isempty(S)
        q = pop!(S) 
        R = r[q]
        r[q] = o
        for (w, n) ∈ E[q]
            Vn = V[n]
            Rw = w * R
            if !isapprox(Rw + Vn, Vn; atol, rtol)
                V[n] += Rw
                r[n] += Rw
                n ∉ S && push!(S, n)
            end
        end
    end
    return V
end



"""
    pushw2start(T::WFST; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-2) -> T

Push weights towards **start** states. This operation reduces searching time, 
since by looking ahead the weight, unpromissing paths can be ignored in the 
early stage of the search. `atol` or `rtol` is used to control the accuracy 
for calculating the potential.

In addition, the algorithm assumes that WFST `T` is trimmed and the weight 
semiring is weakly left-divisible and zero-sum free such as tropical and 
log semirings.

# Diagram of Concept
    pushw2start     potential2final
    │█░░░░░░░│           │░░░░░░░█│
    │██░░░░░░│           │░░░░░░██│
    │████████│     ◄◄    │████████│
    │███░░░░░│           │░░░░░███│
    │████░░░░│           │░░░░████│
    │█░░░░░░░│           │░░░░░░░█│
    └►start                 final◄┘
Just imagine the distances of paths are quantified as the number of solid bricks █
"""
function pushw2start(T::WFST; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-2)
    V = wpotential2final(T; atol, rtol)
    I = startsof(T)
    F = finalsof(T)

    for (q, λ) ∈ I
        I[q] = λ * V[q]
    end

    for (q, w) ∈ F
        F[q] = w / V[q]
    end

    # V[q] ─── weight(e) ───► V[next(e)]
    for (q, arcs) ∈ statesof(T), e ∈ arcs
        e.w = weight(e) * V[next(e)] / V[q]
    end
    return T
end




## ------------------------------------------------------------------ ##
## ------------------►  push towards final states ------------------► ##
## ------------------------------------------------------------------ ##

"""
    wpotential2start(FST::WFST{N,I,O,W}; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-2) where {N,I,O,W}

`W` shall be a k-closed semiring, since it is impossible to deal with infinite paths. 
The tropical semiring is 0-closed. The log semiring or prob semiring is k-closed if we 
disregard small differences between weights, in such cases `atol` or `rtol` is used to 
control the accuracy. In addition, the algorithm admits any queue discipline, a priority 
queue in which the state with the largest potential is popped first is often chosen, 
because potentials become larger and fixed earlier. 
   
# Math
``V[s] = ⨁ₚ w[p]``, where ``p ∈ Path(Ⓘ ➝ ⓢ )``, it's the shortest 
distances from the start states to all states of `FST` with 
start weights included under semiring {min,+/*} semantics.

# Diagram of Concept
     potential2start
    │███░░░░░░░░░░░░│ ⓢ ➝ s1 
    │████░░░░░░░░░░░│ ⓢ ➝ s2
    │███████████████│ ⓢ ➝ s3
    │█████░░░░░░░░░░│ ⓢ ➝ s4
    │██████░░░░░░░░░│ ⓢ ➝ s5
    │███░░░░░░░░░░░░│ ⓢ ➝ s6
    └►start   final◄┘
Just imagine the distances of paths are quantified as the number of solid bricks █
"""
function wpotential2start(FST::WFST{N,I,O,W}; atol::Real=0,
                                             rtol::Real= atol>0 ? 0 : 1e-2) where {N,I,O,W}
    o = zero(W)
    V = Dict{N,W}()
    r = Dict{N,W}()
    E = statesof(FST)
    for q ∈ keys(E)
        V[q] = o  # shortest distance between p and q
        r[q] = o  # weights added to d[q] since last time q was extracted from S
    end

    S = Set{N}()
    for (q, w) ∈ startsof(FST)
        V[q] = w
        r[q] = w
        push!(S, q)
    end

    while !isempty(S)
        q = pop!(S) 
        R = r[q]
        r[q] = o
        for arc ∈ E[q]
            n = next(arc)
            w = weight(arc)
            Vn = V[n]
            Rw = w * R
            if !isapprox(Rw + Vn, Vn; atol, rtol)
                V[n] += Rw
                r[n] += Rw
                n ∉ S && push!(S, n)
            end
        end
    end
    return V
end


"""
    pushw2final(T::WFST; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-2) -> T

Push weights towards **start** states. This operation reduces searching time, 
since by looking ahead the weight, unpromissing paths can be ignored in the 
early stage of the search. `atol` or `rtol` is used to control the accuracy 
for calculating the potential.

In addition, the algorithm assumes that WFST `T` is trimmed and the weight 
semiring is weakly left-divisible and zero-sum free such as tropical and 
log semirings.

# Diagram of Concept
    potential2start     pushw2final
    │█░░░░░░░│           │░░░░░░░█│
    │██░░░░░░│           │░░░░░░██│
    │████████│     ►►    │████████│
    │███░░░░░│           │░░░░░███│
    │████░░░░│           │░░░░████│
    │█░░░░░░░│           │░░░░░░░█│
    └►start                 final◄┘
Just imagine the distances of paths are quantified as the number of solid bricks █
"""
function pushw2final(T::WFST; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-2)
    V = wpotential2start(T; atol, rtol)
    I = startsof(T)
    F = finalsof(T)

    for (q, λ) ∈ I
        I[q] = λ / V[q]
    end

    for (q, w) ∈ F
        F[q] = w * V[q]
    end

    # V[q] ─── weight(e) ───► V[next(e)]
    for (q, arcs) ∈ statesof(T), e ∈ arcs
        e.w = V[q] * weight(e) / V[next(e)]
    end
    return T
end



"""
    pushw(T::WFST, direction::String="tostart"; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-2) -> T

Push weights to **start** or **final** states. This operation reduces searching time, 
since by looking ahead the weight, unpromissing paths can be ignored in the 
early stage of the search. `atol` or `rtol` is used to control the accuracy 
for calculating the potential. The `direction` is either `\"tostart\"` or `\"tofinal\"`

In addition, the algorithm assumes that WFST `T` is trimmed and the weight 
semiring is weakly left-divisible and zero-sum free such as tropical and 
log semirings.
"""
function pushw(T::WFST, direction="tostart"; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-2)
    isequal(direction, "tostart") && return pushw2start(T; atol, rtol)
    isequal(direction, "tofinal") && return pushw2final(T; atol, rtol)
    @error "the direction is either \"tostart\" or \"tofinal\""
end
