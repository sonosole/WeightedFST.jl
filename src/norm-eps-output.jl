"""
    oepsnorm(T::WFST{N,I,O,W}; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-2) where {N <:Integer,I,O,W}

Returns an equivalent WFST that is output ϵ-normalized, so as to ensure 
on each path all non-ϵ output labels is ahead of any ϵ output label. 
Input ϵ-normalized WFST is defined similarly. The input WFST needs to be functional.
Keyword argument `atol` or `rtol` is used to control the accuracy, this is 
especially useful when dealing with cyclic WFST. 

!!! note
    For cyclic WFST, this algorithm is effective if the weight of WFST is guaranteed to be k-closed, so 
    small difference between weights shall be ignored to speed up the convergence, i.e. we assume 
        ``x = y`` if ``|x - y| < δ`` 
    where ``δ`` is a small value that can be ignored. A too big ``δ`` may miss some states of the ϵ-closure.
    
"""
function oepsnorm(T::WFST{N,I,O,W}; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-2) where {N <:Integer,I,O,W}
    VI = Vector{I}
    NI = Tuple{N,VI}
    
    idxof = Dict{NI, Int}()
    Sᵏᵉʸ  = keys(idxof)
    count = zero(Int)

    R = WFST{Int,I,O,W}()  # Returned WFST
    Q = Vector{NI}()       # Queue for states iteration
    for (start, w) ∈ startsof(T)
        px = tuple(start, I[])
        idxof[px] = count
        count += 1
        push!(Q, px)
        addstart(R, idxof[px], w)
    end
    # ╭─ add an virtual final state ─╮
    f =  typemax(N)  # ──────────────╯
    F = finalsof(T)
    E = statesof(T)
    TFinalᵏᵉʸ = keys(F)
    RFinalᵏᵉʸ = keys(finalsof(R))
    while !isempty(Q)
        p, x = px = pop!(Q)
        pisf = isequal(p, f)
        pisfinal = (p ∈ TFinalᵏᵉʸ) || pisf
        # ╭──────────────────《p》is final itself ─────────────────────────╮
        if pisfinal
            wf = pisf ? one(W) : F[p]
            if isempty(x) # ── no residual anymore
                if idxof[px] ∉ RFinalᵏᵉʸ
                    addfinal(R, idxof[px], wf)
                end
            else # ── still has residuals to expand
                fx = tuple(f, two2end(x))
                if fx ∉ Sᵏᵉʸ
                    push!(Q, fx)
                    idxof[fx] = count
                    count += 1
                end
                addarc(R, idxof[px], idxof[fx], oneornil(x), one(O), wf)
            end
        end # ─────────────────────────────────────────────────────────────╯
        
        pisf && continue # f is virtual, so it has no arcs to iterate

        # 🌵 处理正常边 from non x:ϵ arcs (p)──i:o/w──►(q), 
        # add (p,x)──one2one(xi):o/w──►(q,two2end(xi))
        for e ∈ E[p]
            isoeps(e) && continue
            # ╭── a * a⁻¹xi = xi ─────╮
            xi    = x ⊡ ilabel(e)   #|
            a     = oneornil(xi)     #|
            a⁻¹xi = two2end(xi) #─────╯
            qx = tuple(next(e), a⁻¹xi)
            if qx ∉ Sᵏᵉʸ
                idxof[qx] = count
                count += 1
                push!(Q, qx)
            end
            addarc(R, idxof[px], idxof[qx], a, olabel(e), weight(e))
        end
        # 🌵 deal with x:ϵ closure 
        for (q, x̃w̌) ∈ oepsdists(T, p; atol, rtol)
            qisfinal = (q ∈ TFinalᵏᵉʸ)
            for (x̃, w̌) ∈ x̃w̌
                iszero(w̌) && continue     # discard useless path
                for e ∈ E[q]
                    isoeps(e) && continue # exclude ϵ:x arcs
                    xi = x ⊡ x̃ ⊡ ilabel(e)
                    rx = tuple(next(e), two2end(xi))
                    if rx ∉ Sᵏᵉʸ
                        idxof[rx] = count
                        count += 1
                        push!(Q, rx)
                    end  # 闭包权重与闭包态 q 的出边权重结合
                    addarc(R, idxof[px], idxof[rx], oneornil(xi), olabel(e), w̌ * weight(e))
                end
                # 🦩 (p)──⋯──►《q》, q is final, 闭包态为终态,闭包权重与终态权重结合
                if qisfinal
                    xx̃ = x ⊡ x̃
                    if isempty(xx̃)
                        idxof[px] ∉ RFinalᵏᵉʸ && addfinal(R, idxof[px], w̌ * F[q])
                        continue
                    end
                    fx = tuple(f, two2end(xx̃))
                    if fx ∉ Sᵏᵉʸ
                        push!(Q, fx)
                        idxof[fx] = count
                        count += 1
                    end
                    addarc(R, idxof[px], idxof[fx], oneornil(xx̃), one(O), w̌ * F[q])
                end
            end
        end
    end
    return R
end
