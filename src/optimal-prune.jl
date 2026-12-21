"""
    wprune(T::WFST{N,I,O,W}, θ::Real; iskept::Function = ≤;
                                        atol::Real = 0,
                                        rtol::Real = atol>0 ? 0 : 1e-3) where {N,I,O,W}

Deletes states and arcs in `T` that do not belong to a **successful** 😍  path. 
An arc is removed if its score `S` is worse than `t = Sᵇ ⊗  W(θ)` where `Sᵇ` is 
the score of the best path. So the arc whose score is better than `Sᵇ ⊗  W(θ)` 
is kept. In the semantic of cost, `iskept` usually means `≤ t`, as for probabilities 
or likelyhood, `iskept` usually means `> t`, e.g.
+ when score is cost 💳 , if `S` ≤ `Sᵇ ⊗  W(θ)`, then kept. 
+ when score is probability 🎲 , if `S` > `Sᵇ ⊗  W(θ)`, then kept. 

`atol` and `rtol` are used to control the tolerance of error when calculating the potentials.

Interestingly, if you only want to keep the worse paths for demonstration purpose, 
then just switch the `iskept` from `≤` to `>` or from `>` to `≤`. 🤡
"""
function wprune(T::WFST{N,I,O,W}, θ::Real; iskept::Function=(≤),
                                             atol::Real=0,
                                             rtol::Real=atol>0 ? 0 : 1e-3) where {N,I,O,W}
    E = statesof(T)
    α = wpotential2start(T; atol, rtol) # like forward  prob of HMM em algorithm ↦
    β = wpotential2final(T; atol, rtol) # like backward prob of HMM em algorithm ↤

    best = zero(W)
    for (q, v) ∈ finalsof(T)
        best += v * α[q]
    end

    threshold = best * W(θ)           # relative threshold in semiring semantic
    q2indices = Dict{N,Vector{Int}}() # mark to delete ❌
    for (q, arcs) ∈ E, (k, e) ∈ enumerate(arcs)
        w = weight(e)
        n = next(e)
        arcscore = α[q] * w * β[n] # q ── w ──► n
        iskept(arcscore, threshold) && continue
        #= k is naturally sorted and unique 
        integer indices when use enumerate =#
        keyvecpush!(q2indices, q, k)
    end

    for (q, arcindices) ∈ q2indices
        deleteat!(E[q], arcindices)
    end

    return connect(T)
end



"""
    kprune(T::WFST{N,I,O,W}, k::Int; iskept::Function=(<),
                                       atol::Real=0,
                                       rtol::Real=atol>0 ? 0 : 1e-3) where {N,I,O,W}

Deletes states and arcs in `T` that do not belong to top-`k` paths. 
+ when score is cost / loss 💳 , then smaller is better, `iskept` is `<` or `≤`. 
+ when score is probability 🎲 , then bigger is better, `iskept` is `>` or `≥`. 
`atol` and `rtol` are used to control the tolerance of error when calculating the potentials.
"""
function kprune(T::WFST{N,I,O,W}, k::Int; iskept::Function=(<),
                                            atol::Real=0,
                                            rtol::Real=atol>0 ? 0 : 1e-3) where {N,I,O,W}
    wtracers = topk(T, k; iskept, atol, rtol)
    q2indices = Dict{N,Vector{Int}}() # mark to keep ✔️
    for (head, w) ∈ wtracers
        # ╭─ do't forget endpoints─╮
        # ├── nil←ⓢ←〇←〇←〇←◎ ───
        # ╰── nil←ⓢ←〇←〇←◎ ──────╯
        FINAL = stateof(head)
        q2indices[FINAL] = Int[]

        tail = previous(head)
        while !isnothing(tail)
            q = stateof(tail)
            j = arcidof(head)
            head = tail
            tail = previous(tail)
            keyvecpush!(q2indices, q, j)
        end
    end
    # must keep sorted and unique to use keepat! (Julia ≥ 1.7)
    for indices ∈ values(q2indices)
        unique!(sort!(indices, rev=false))
    end
    E = statesof(T)
    for (q, arcs) ∈  E
        if haskey(q2indices, q)
            keepat!(arcs, q2indices[q])
        else
            rmstate(T, q)
            isstart(T, q) && rmstart(T, q)
            isfinal(T, q) && rmfinal(T, q)
        end
    end
    return connect(T)
end
