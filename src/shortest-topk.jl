"""
A linked list tracer for storing state and its previous state's arc index
    [tail₁] ◄─ [head₁]
               [tail₂] ◄─ [head₂]
                          [tail₃] ◄─ [head₃]    where headₙ₋₁ = tailₙ . 
    If state q's j-th arc is ── i:o/w ──►(n), Then
                 (q)── i:o/w ──►(n)
    Then          ↓              ↓
        (tail.state)── i:o/w ──►(head.state)
    And                          head.arcid = j
"""
mutable struct Tracer{N}
    arcid :: Int  # previous state's arc idx
    state :: N    # state
    previous :: Union{Tracer, Nothing}
    function Tracer(idx::Int, q::N) where N
        new{N}(idx, q, nothing)
    end
end

@inline arcidof(t::Tracer)  = t.arcid
@inline stateof(t::Tracer)  = t.state
@inline previous(t::Tracer) = t.previous

@inline function addprev(head::Tracer{N}, tail::Tracer{N}) where N
    head.previous = tail
end

function Base.show(io::IO, t::Tracer)
    j = arcidof(t)
    n = stateof(t)
    print(io, "[$j] ─►$n")
end


#= If state q's j-th arc is ──i:o/w──►(n), Then
            (q)──i:o/w──►(n)
   (tail.state)──i:o/w──►(head.state)
                          head.arcid = j
=#
function printpath(T::WFST, head::Tracer)
    olabels = Vector{String}()
    E = statesof(T)
    #       tail   head
    # nil◄─(q,j)◄─(q,j)
    tail = previous(head)     # 🥚
    while !isnothing(tail)    # 🐣
        q = stateof(tail)     # 🐥
        j = arcidof(head)     # 🐤
        head = tail           # 🐔
        tail = previous(tail) # 🍗
        push!(olabels, olabel(E[q][j]))
    end
    str = ""
    for s ∈ reverse(olabels)
        str *= string(s)
        str *= "→"
    end
    println(str, "◎")
end


"""
    trail(head::Tracer{N})::Pair{Tuple{N,N}, Vector{Int}} where N
Suppose the reverse path is 
`Ⓢ◄──jₙ──〇◄─···─〇◄──j₂──〇◄──j₁──Ⓔ`
Then return `(Ⓔ, Ⓢ)=>[j₁, j₂, ··· , jₙ]`
"""
function trail(head::Tracer)
    reversedidxs = Vector{Int}()
    #       tail   head
    # nil◄─(q,j)◄─(q,j)
    FINAL = stateof(head)
    tail = previous(head)     # 🥚
    while !isnothing(tail)    # 🐣
        j = arcidof(head)     # 🐤
        head = tail           # 🐔
        tail = previous(tail) # 🍗
        push!(reversedidxs, j)
    end
    START = stateof(head)
    return (FINAL,START)=>reversedidxs
end


"""
priority queue for k-best-path problem.
"""
mutable struct PathQueue{N,W}
    cmper :: Function
    dists :: Dict{N,W}
    queue :: Vector{Tuple{Tracer{N},W}}
    function PathQueue(T::WFST{N,I,O,W}, cmpf::Function = <,
                                         atol::Real = 0, 
                                         rtol::Real = atol>0 ? 0 : 1e-3) where {N,I,O,W}
        δists = wpotential2final(T; atol, rtol)
        queue = Vector{Tuple{Tracer{N},W}}()
        for (start, w) ∈ startsof(T)
            #=😂 0 idx for init, but `nothing`
            would stop iters, don't worry 😊
            [start/w] equals to [☼]──ϵ:ϵ/w──►(start)=#
            tracer = Tracer(0, start)
            push!(queue, (tracer, w))
        end
        new{N,W}(cmpf, δists, queue)
    end
end

@inline Base.length(P::PathQueue) = length(P.queue)
@inline Base.isempty(P::PathQueue) = isempty(P.queue)

function Base.push!(P::PathQueue{N,W}, nw::Tuple{Tracer{N},W}) where {N,W}
    return push!(P.queue, nw)
end

#= TODO: a faster priority method for large k is needed
maybe i should move c * V[q] outside, so i can used sth
like sort algorithm to accelerate pop and push
=# 
function Base.pop!(PQ::PathQueue{N,W}) where {N,W}
    f = PQ.cmper
    V = PQ.dists
    Q = PQ.queue
    INDX = zero(Int)
    LAST = length(Q)     #   worst -∞ : ∞  best
    BEST = isequal(f, >) ? typemin(W) : typemax(W)
    for (i, (tracer,c)) ∈ enumerate(Q)
        q = stateof(tracer)
        score = c * V[q]
        if f(score, BEST) # f(x,y)==true ⇒ x is better than y
            BEST = score
            INDX = i
        end
    end
    Q[LAST], Q[INDX] = 
    Q[INDX], Q[LAST];    
    return pop!(Q)
end


"""
    topk(T::WFST{N,I,O,W}, k::Int; iskept::Function = <,
                                     atol::Real = 0,
                                     rtol::Real = atol>0 ? 0 : 1e-3) -> wtracers::Vector{ Tuple{Tracer{N}, W} }

Return the weighted `k` best strings. 
If `iskept` is `>`, then  bigger is better and kept (e.g. probabilistic Semiring), 
if `iskept` is `<`, then smaller is better and kept (e.g. min-plus Semiring)
# Example
```julia
julia> am  = amfst(3, 6);
julia> wtr = topk(am, 3, iskept = >);
julia> for (tr,w) ∈ wtr
            print("weight=", w, " path:")
            printpath(am, tr)
       end
weight=0.020112742 path:s₁→s₂→s₂→s₃→s₁→s₃→◎
weight=0.018641077 path:s₁→s₂→s₂→s₃→s₃→s₃→◎
weight=0.016244909 path:s₁→s₂→s₃→s₃→s₁→s₃→◎
```
# Reference
An efficient algorithm for the n-best-strings problem, Mehryar Mohri and Michael Riley
"""
function topk(T::WFST{N,I,O,W}, k::Int; iskept::Function = <,
                                          atol::Real = 0,
                                          rtol::Real = atol>0 ? 0 : 1e-3) where {N,I,O,W}
    #= r[q] is counts since last time q was extracted from S.
    Q is a priority queue that pops best (tracer,c) out every time =#
    E = statesof(T)
    F = finalsof(T)
    r = Dict{N,Int}(q=>0 for q ∈ keys(E))
    Q = PathQueue(T, iskept, atol, rtol)
    wtracers = Vector{ Tuple{Tracer{N}, W} }()
    ftouched = 0  # count of touched final states
    while !isempty(Q)
        tail, c = pop!(Q)
        q = stateof(tail)
        #= every state shall only be went throught at most k times,
        i.e. each path of the k-best-paths goes throught it at most once. so, 
        [1] terminate if any final state is extended k times and
        [2] don't extend if any state is extended more than k times =#
        r[q] = r[q] + 1
        r[q] > k && continue
        if isfinal(T, q)
            ftouched += 1
            push!(wtracers, (tail, c * F[q]))
            isequal(ftouched, k) && break;
        end
        # extend if r[q] ≤ k
        for (idx, e) ∈ enumerate(E[q])
            n = next(e)
            c̄ = c * weight(e)     #     (tail.state)─i:o/w─►(head.state)
            head = Tracer(idx, n) # E[q][idx] is (q)─i:o/w─►(n)
            addprev(head, tail) # remember its ancestor 👴👶
            push!(Q, (head, c̄))
        end
    end
    return wtracers
end

