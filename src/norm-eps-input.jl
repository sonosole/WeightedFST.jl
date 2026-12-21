"""
    iepsnorm(T::WFST{N,I,O,W}; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-2) where {N <:Integer,I,O,W}

Returns an equivalent WFST that is input ϵ-normalized, so as to ensure 
on each path all non-ϵ input labels is ahead of any ϵ input label. 
Output ϵ-normalized WFST is defined similarly. The input WFST needs to be functional.
Keyword argument `atol` or `rtol` is used to control the accuracy, this is 
especially useful when dealing with cyclic WFST. 

!!! note
    For cyclic WFST, this algorithm is effective if the weight of WFST is guaranteed to be k-closed, so 
    small difference between weights shall be ignored to speed up the convergence, i.e. we assume 
        ``x = y`` if ``|x - y| < δ`` 
    where ``δ`` is a small value that can be ignored. A too big ``δ`` may miss some states of the ϵ-closure.
    
"""
function iepsnorm(T::WFST{N,I,O,W}; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-2) where {N <:Integer,I,O,W}
    VO = Vector{O}
    NO = Tuple{N,VO}
    
    idxof = Dict{NO, Int}()
    Sᵏᵉʸ  = keys(idxof)
    count = zero(Int)

    R = WFST{Int,I,O,W}()  # Returned WFST
    Q = Vector{NO}()       # Queue for states iteration
    for (start, w) ∈ startsof(T)
        py = tuple(start, O[])
        idxof[py] = count
        count += 1
        push!(Q, py)
        addstart(R, idxof[py], w)
    end
    # ╭─ add an virtual final state ─╮
    f =  typemax(N)  # ──────────────╯
    F = finalsof(T)
    E = statesof(T)
    TFinalᵏᵉʸ = keys(F)
    RFinalᵏᵉʸ = keys(finalsof(R))
    while !isempty(Q)
        p, y = py = pop!(Q)
        pisf = isequal(p, f)
        pisfinal = (p ∈ TFinalᵏᵉʸ) || pisf
        # ╭──────────────────《p》is final itself ─────────────────────────╮
        if pisfinal
            wf = pisf ? one(W) : F[p]
            if isempty(y) # ── no residual anymore
                if idxof[py] ∉ RFinalᵏᵉʸ
                    addfinal(R, idxof[py], wf)
                end
            else # ── still has residuals to expand
                fy = tuple(f, two2end(y))
                if fy ∉ Sᵏᵉʸ
                    push!(Q, fy)
                    idxof[fy] = count
                    count += 1
                end
                addarc(R, idxof[py], idxof[fy], one(I), oneornil(y), wf)
            end
        end # ─────────────────────────────────────────────────────────────╯

        pisf && continue # f is virtual, so it has no arcs to iterate

        # 🌵 处理正常边 from non ϵ:y arcs (p)──i:o/w──►(q), 
        # add (p,y)──i:one2one(yo)/w──►(q,two2end(yo))
        for e ∈ E[p]
            isieps(e) && continue
            # ╭── a * a⁻¹yo = yo ─────╮
            yo    = y ⊡ olabel(e)   #|
            a     = oneornil(yo)     #|
            a⁻¹yo = two2end(yo) #─────╯
            qy = tuple(next(e), a⁻¹yo)
            if qy ∉ Sᵏᵉʸ
                idxof[qy] = count
                count += 1
                push!(Q, qy)
            end
            addarc(R, idxof[py], idxof[qy], ilabel(e), a, weight(e))
        end
        # 🌵 deal with ϵ:y closure 
        for (q, ỹw̌) ∈ iepsdists(T, p; atol, rtol)
            qisfinal = (q ∈ TFinalᵏᵉʸ)
            for (ỹ, w̌) ∈ ỹw̌
                iszero(w̌) && continue     # discard useless path
                for e ∈ E[q]
                    isieps(e) && continue # exclude ϵ:y arcs
                    yo = y ⊡ ỹ ⊡ olabel(e)
                    ry = tuple(next(e), two2end(yo))
                    if ry ∉ Sᵏᵉʸ
                        idxof[ry] = count
                        count += 1
                        push!(Q, ry)
                    end  # 闭包权重与闭包态 q 的出边权重结合
                    addarc(R, idxof[py], idxof[ry], ilabel(e), oneornil(yo), w̌ * weight(e))
                end
                # 🦩 (p)──⋯──►《q》, q is final, 闭包态为终态,闭包权重与终态权重结合
                if qisfinal
                    yỹ = y ⊡ ỹ
                    if isempty(yỹ)
                        idxof[py] ∉ RFinalᵏᵉʸ && addfinal(R, idxof[py], w̌ * F[q])
                        continue
                    end
                    fy = tuple(f, two2end(yỹ))
                    if fy ∉ Sᵏᵉʸ
                        push!(Q, fy)
                        idxof[fy] = count
                        count += 1
                    end
                    addarc(R, idxof[py], idxof[fy], one(I), oneornil(yỹ), w̌ * F[q])
                end
            end
        end
    end
    return R
end

