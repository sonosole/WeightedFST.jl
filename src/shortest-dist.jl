"""
    dists(T::WFST{N,I,O,W}, p::N; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-3) -> d::Dict{N,W}

Return `d` as the shortest distance`s` from state `p` to all states of `T`. `atol` or `rtol` is 
used to control the accuracy. Note that the distances from `p` to unreachable states are zero(`W`).

# Paper Ref
*Semiring Frameworks and Algorithms for Shortest-Distance Problems, Mehryar Mohri*

# Code Explanation
Just like the viterbi decoding process, this algo terminates when all its 
reachable states have been processed. There are two main steps.
1. Initialize: p is the starting state, so `δ₀[p] = one(W)`, and `δ₀[¬p] = zero(W)`
2. Iteration: `δ[t][n] = ⨁ₑ δ[τ][q] ⨀ w[e]`, where `q ──w[e]──► n`, `τ < t`. 
Well the lattice (expand through dimention timestep and dimention state) of `δ` is not actually built, in fact\n
+ `δ[τ]` is repalced by `r` to record the old shortest-distance at time τ < t, and\n 
+ `δ[t]` is repalced by `d` to record the newest updated shortest-distance at time t.\n 
This is the classic dynamic planning technique for reducing space complexity from O(|𝐓|·|𝐐|) to O(|𝐐|) where |𝐓| is 
the number of timesteps and |𝐐| is the number of states in WFST. Different state may have different times to be upadated, 
so the time-vs-state lattice is likely a broken matrix, maybe like 
                    
    ░█░██░░░█░░░█░█ │
    ██░░░█░█░██░░░█ │
    ░░██████████░░░ │
    █░░░█░░██░░░███ state       
    ░██░░██░░██░░██ │       ░ means not updated, 
    █░█░░██░█░░░█░░ │       
    ░░░░█░█░░░█░░░░ │       █ means updated
    ──────time──────►

The accumulative semiring ⨁ over different arcs `e` going into state `n` is like: 

    q₁─w[e₁]─►n, so δ[t][n] = δ[t][n] ⨁  (δ[τ₁][q₁] ⨀  w[e₁])\n
    q₂─w[e₂]─►n, so δ[t][n] = δ[t][n] ⨁  (δ[τ₂][q₂] ⨀  w[e₂])\n
    q₃─w[e₃]─►n, so δ[t][n] = δ[t][n] ⨁  (δ[τ₃][q₃] ⨀  w[e₃])\n

!!! note
    For cyclic WFST, this algorithm is effective if the weight of WFST is guaranteed to be k-closed, so 
    small difference between weights shall be ignored to speed up the convergence, i.e. we assume 
        ``x = y`` if ``|x - y| < δ``  
    where ``δ`` is a small value that can be ignored.
"""
function dists(T::WFST{N,I,O,W}, p::N; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-3) where {N,I,O,W}
    @assert haskey(T.states, p) begin
        error("state $p is not in the given WFST")
    end
    d = Dict{N,W}()
    r = Dict{N,W}()
    E = statesof(T)
    for q ∈ keys(E)
        d[q] = zero(W)  # shortest distance between p and q
        r[q] = zero(W)  # weights added to d[q] since last time q was extracted from S
    end
    d[p] = one(W)      # path's starting state has -
    r[p] = one(W)      # - unit starting weight

    S = Set{N}()
    push!(S, p)
    while !isempty(S)
        #= Generic-Single-Source-Shortest-Distance algorithm works with any queue discipline. 
        Some are better than others. With a good choice, the maximum number of times a state 
        is inserted in S can be limited. In the worst case, since the number of simple paths 
        from s to q may be exponential in the size of the graph (|Q| + |E|),then the complexity 
        of the algorithm is exponential. Some common queue disciplines: 
        topological order, shortest-first order, first-in-first-out order. =# 
        q = pop!(S)
        R = r[q]
        r[q] = zero(W)
        # q ──(e)──► n
        for arc ∈ E[q]
            n = next(arc)
            w = weight(arc)
            dn = d[n]
            Rw = R * w
            if !isapprox(Rw + dn, dn; atol, rtol) 
                #= k-closed semirings on the convergence after k iterations is a 
                must for the computation of the weight in the presence of loops =#
                d[n] += Rw
                r[n] += Rw
                (n ∉ S) && push!(S, n)
            end
        end
    end
    return d
end


"""
    dist(T::WFST{N}, p::N, q::N; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-3)

Distance between state `p` and state `q`. `atol` or `rtol` is used to control the accuracy. We can assert that 
`dist(T, p, q)` equals `dist(reverse(T), q, p)`. 

!!! note
    For cyclic WFST, this algorithm is effective if the weight of WFST is guaranteed to be k-closed, so 
    small difference between weights shall be ignored to speed up the convergence, i.e. we assume 
        ``x = y`` if ``|x - y| < δ`` 
    where ``δ`` is a small value that can be ignored.
"""
function dist(T::WFST{N}, p::N, q::N; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-3) where N
    @assert haskey(T.states, p) && haskey(T.states, q) begin
        error("state $p or $q is not in the given WFST")
    end
    distp = dists(T, p; atol, rtol)
    return distp[q]
end


"""
    mindist(T::WFST{N,I,O,W}, p::N; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-3) -> d::Tuple{N,W}

Return `d` as the shortest distance from state `p` to all final states of `T`. `atol` or `rtol` is used to control the accuracy. 
"""
function mindist(T::WFST{N,I,O,W}, p::N; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-3) where {N,I,O,W}
    state2dist = dists(T, p; atol, rtol)
    return sum(values(state2dist))
end



"""
    dists(T::WFST{N,I,O,W}; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-3) -> d::Dict{N,W}

Return `d` as the shortest distance`s` from **start** states to all states of `T`. `atol` or `rtol` is used 
to control the accuracy. The distances from **start** states to unreachable states are zero(`W`).

!!! note
    For cyclic WFST, this algorithm is effective if the weight of WFST is guaranteed to be k-closed, so 
    small difference between weights shall be ignored to speed up the convergence, i.e. we assume 
        ``x = y`` if ``|x - y| < δ``  
    where ``δ`` is a small value that can be ignored.
"""
function dists(T::WFST{N,I,O,W}; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-3) where {N,I,O,W}
    d = Dict{N,W}()
    r = Dict{N,W}()
    E = statesof(T)
    for q ∈ keys(E)
        d[q] = zero(W)  # shortest distance between p and q
        r[q] = zero(W)  # weights added to d[q] since last time q was extracted from S
    end

    S = Set{N}()
    for start ∈ keys(T.starts)
        d[start] = one(W)  # path's starting state has -
        r[start] = one(W)  # - unit starting weight
        push!(S, start)
    end

    while !isempty(S)
        q = pop!(S) 
        R = r[q]
        r[q] = zero(W)
        # q ──(e)──► n
        for arc ∈ E[q]
            n = next(arc)
            w = weight(arc)
            dn = d[n]
            Rw = R * w
            if !isapprox(Rw + dn, dn; atol, rtol)
                d[n] += Rw
                r[n] += Rw
                (n ∉ S) && push!(S, n)
            end
        end
    end
    return d
end



"""
    mindist(T::WFST{N,I,O,W}; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-3) -> d::Tuple{N,W}

Return `d` as the shortest distance from **start** state to all final states of `T`. `atol` or `rtol` is used to control the accuracy. 
"""
function mindist(T::WFST{N,I,O,W}; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-3) where {N,I,O,W}
    state2dist = dists(T; atol, rtol)
    return sum(values(state2dist))
end

