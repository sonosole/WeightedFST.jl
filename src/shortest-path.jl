"""
A linked list tracer for state and output label
"""
mutable struct NOTracer{N,O}
    state :: N  # state
    label :: O  # olabel
    previous :: Union{NOTracer, Nothing}
    function NOTracer(p::N, o::O) where {N,O}
        new{N,O}(p, o, nothing)
    end
end

@inline stateof(t::NOTracer)  = t.state
@inline labelof(t::NOTracer)  = t.label
@inline previous(t::NOTracer) = t.previous

@inline function addprev(t::NOTracer{N,O}, prev::NOTracer{N,O}) where {N,O}
    t.previous = prev
end

function Base.show(io::IO, t::NOTracer)
    p = stateof(t)
    o = labelof(t)
    print(io, "NOTracer($p, $o)")
end

function printpath(t::NOTracer)
    olabels = Vector{String}()
    push!(olabels, labelof(t))
    p = previous(t)
    while !isnothing(p)
        push!(olabels, labelof(p))
        p = previous(p)
    end
    str = ""
    for s ∈ reverse(olabels)
        str *= s
        str *= "→"
    end
    println(str)
end


"""
priority queue for k-best-strings problem.
"""
mutable struct NOPathQueue{N,O,W}
    cmper :: Function
    dists :: Dict{N,W}
    queue :: Vector{Tuple{NOTracer{N,O},W}}
    function NOPathQueue(T::WFST{N,I,O,W}, cmpf::Function = <,
                                           atol::Real = 0, 
                                           rtol::Real = atol>0 ? 0 : 1e-3) where {N,I,O,W}
        δists = wpotential2final(T; atol, rtol)
        queue = Vector{Tuple{NOTracer{N,O},W}}()
        for (start, w) ∈ T.starts
            tracer = NOTracer(start, one(O))
            push!(queue, (tracer, w))
        end
        new{N,O,W}(cmpf, δists, queue)
    end
end

@inline Base.length(P::NOPathQueue)  = length(P.queue)
@inline Base.isempty(P::NOPathQueue) = isempty(P.queue)

function Base.push!(P::NOPathQueue{N,O,W}, no_w::Tuple{NOTracer{N,O},W}) where {N,O,W}
    return push!(P.queue, no_w)
end

# TODO: a faster priority method for large k is needed
function Base.pop!(P::NOPathQueue{N,O,W}) where {N,O,W}
    f = P.cmper
    V = P.dists
    Q = P.queue
    INDX = zero(Int)
    LAST = length(Q)     #   worst -∞ : ∞  best
    BEST = isequal(f, >) ? typemin(W) : typemax(W)
    for (i, (tracer,c)) ∈ enumerate(Q)
        p = stateof(tracer)
        score = c * V[p]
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
    paths(T::WFST{N,I,O,W},
          k::Int;
          cmpf::Function = <,
          atol::Real = 0,
          rtol::Real = atol>0 ? 0 : 1e-3) -> wtracers::Vector{ Tuple{NOTracer{N,O}, W} }

Return the weighted `k` best strings. 
If `cmpf` is `>`, then  bigger is better (e.g. prob Semiring), 
if `cmpf` is `<`, then smaller is better (e.g. min-plus Semiring)
# Example
```julia
julia> am  = amfst(3, 6);
julia> wtr = paths(am, 3, cmpf= >);
julia> for (tr,w) ∈ wtr
            print("weight=", w, " path:")
            printpath(tr)
       end
weight=0.023901694, path: s₂ s₃ s₁ s₂ s₃ s₁
weight=0.020913983, path: s₂ s₃ s₃ s₂ s₃ s₁
weight=0.019121354, path: s₂ s₃ s₁ s₂ s₃ s₂
```
"""
function paths(T::WFST{N,I,O,W}, k::Int; cmpf::Function = <,
                                         atol::Real = 0, 
                                         rtol::Real = atol>0 ? 0 : 1e-3) where {N,I,O,W}
    #= r[q] is counts since last time q was extracted from S
    Q is a priority queue that pops best (po,c) out every time =#
    E = statesof(T)
    F = finalsof(T)
    r = Dict{N,Int}(q=>0 for q ∈ keys(E))
    Q = NOPathQueue(T, cmpf, atol, rtol)
    wtracers = Vector{ Tuple{NOTracer{N,O}, W} }()
    ftouched = 0  # count of touched final states
    while !isempty(Q)
        tracer, c = pop!(Q)
        p = stateof(tracer)
        #= every state shall only be went throught at most k times,
        i.e. each path of the k-best-paths goes throught it at most once. so, 
        [1] terminate if any final state is extended k times and
        [2] don't extend if any state is extended more than k times =#
        r[p] = r[p] + 1
        r[p] > k && continue
        if isfinal(T, p)
            ftouched += 1
            push!(wtracers, (tracer, c * F[p]))
            isequal(ftouched, k) && break;
        end
        # extend if r[p] ≤ k
        for e ∈ E[p]
            n = next(e)
            c̄ = c * weight(e)
            head = NOTracer(n, olabel(e))
            addprev(head, tracer)
            push!(Q, (head, c̄))
        end
    end
    return wtracers
end

