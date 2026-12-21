"""
    ideti(T::WFST, inorder::Bool=true) -> R::WFST

where `R == invert(detwfst(invert(T)))`, if `inorder` 
is true then states of `R` are re-mapped to integers.
This operation ensures T is functional.
"""
function ideti(T::WFST, inorder::Bool=true)
    R = invert(detwfst(invert(T)))
    inorder && return reorder(R)
    return R
end

@inline function redprintln(str::AbstractString)
    return println("\e[31m" * str * "\e[0m")
end


"""
    detailedequals(f₁::WFST{N₁, I, O, W₁},
                   f₂::WFST{N₂, I, O, W₂};
                 atol::Real=1e-3,
                 rtol::Real=1e-3) -> maybesame::Bool where {N₁, N₂, I, O, W₁, W₂}
Easy and fast mode to judge if `f₁` equals to `f₂` without determination and minimization. 
If `f₁` is NOT equivalent to `f₂`, then the detail of the first difference is printed out, 
kwargs `atol` and `rtol` is used to compare the weights. If anyone of `f₁` and `f₂` has more 
then one start state, then the initial weights are not compared, so better to use preprocessed 
`f₁` and `f₂` with `onestart!` if you don't mind to change `f₁` and `f₂` inplace.
!!! warning
    + if `maybesame` is `true` then `f₁` == `f₂` must be true
    + if `maybesame` is `false`, then `f₁` and `f₂` still maybe the same.
"""
function detailedequals(f₁::WFST{N₁, I, O, W₁},
                        f₂::WFST{N₂, I, O, W₂};
                      atol::Real=1e-3,
                      rtol::Real=1e-3) where {N₁, N₂, I, O, W₁, W₂}
    # lazy methods through numbers of ...
    if nstarts(f₁) ≠ nstarts(f₂)
        redprintln("● number of starts are different, $(nstarts(f₁)) ≠ $(nstarts(f₂))")
        return false
    end
    if nfinals(f₁) ≠ nfinals(f₂)
        redprintln("● number of finals are different, $(nfinals(f₁)) ≠ $(nfinals(f₂))")
        return false
    end
    if nstates(f₁) ≠ nstates(f₂)
        redprintln("● number of states are different, $(nstates(f₁)) ≠ $(nstates(f₂))")
        return false
    end

    S = Set{Tuple{N₁,N₂}}()
    Q = Vector{Tuple{N₁,N₂}}()
    cmpinit = isone(nstarts(f₁)) && isone(nstarts(f₂))
    for (q₁,w₁) ∈ startsof(f₁), (q₂,w₂) ∈ startsof(f₂)
        if cmpinit
            if !isapprox(w₁, w₂; atol, rtol)
                redprintln("● start weights of $q₁ and $q₂ are different, $w₁ ≠ $w₂")
                return false
            end
        end
        push!(S, (q₁,q₂))
        push!(Q, (q₁,q₂))
    end

    E₁ = statesof(f₁); F₁ = finalsof(f₁); F₁ᵏᵉʸ = keys(F₁);
    E₂ = statesof(f₂); F₂ = finalsof(f₂); F₂ᵏᵉʸ = keys(F₂);
    while !isempty(Q)
        q₁,q₂ = pop!(Q)
        arcs₁ = E₁[q₁]
        arcs₂ = E₂[q₂]
        L = length(arcs₁)
        M = length(arcs₂)
        if L ≠ M
            redprintln("""
            ● number of arcs are different
            state $q₁ has $L arcs, while
            state $q₂ has $M arcs""")
            return false
        end
        # hash to avoid O(n²) complexity
        io₁2edges₁ = Dict{Tuple{I,O},Vector{Arc{N₁, I, O, W₁}}}() # (i1,o1)=>[e1,e2,...]
        io₂2edges₂ = Dict{Tuple{I,O},Vector{Arc{N₂, I, O, W₂}}}() # (i2,o2)=>[e1,e2,...]
        for (e₁, e₂) ∈ zip(arcs₁, arcs₂)
            io₁ = tuple(ilabel(e₁), olabel(e₁))
            io₂ = tuple(ilabel(e₂), olabel(e₂))
            !haskey(io₁2edges₁, io₁) && (io₁2edges₁[io₁] = Arc{N₁, I, O, W₁}[])
            !haskey(io₂2edges₂, io₂) && (io₂2edges₂[io₂] = Arc{N₂, I, O, W₂}[])
            push!(io₁2edges₁[io₁], e₁)
            push!(io₂2edges₂[io₂], e₂)
        end
        L = length(io₁2edges₁)
        M = length(io₂2edges₂)
        if L ≠ M
            redprintln("""
            ● number of (i,o) keys are different
            state $q₁ has $L, while
            state $q₂ has $M""")
            return false
        end
        for io₁ ∈ keys(io₁2edges₁)
            if !haskey(io₂2edges₂, io₁)
                redprintln("state $q₂ has no (i,o) key $io₁ but state $q₁ has")
                return false
            end
            edges₁ = io₁2edges₁[io₁]
            edges₂ = io₂2edges₂[io₁]
            for (e₁, e₂) ∈ zip(sort!(edges₁, by=weight), sort!(edges₂, by=weight))
                w₁ = weight(e₁)
                w₂ = weight(e₂)
                if !isapprox(w₁, w₂; atol, rtol)
                    redprintln("""
                    ● arc weights of
                    $e₁ and 
                    $e₂ are different""")
                    return false
                end
                n₁ = next(e₁)
                n₂ = next(e₂)
                if xor(n₁ ∈ F₁ᵏᵉʸ, n₂ ∈ F₂ᵏᵉʸ)
                    redprintln("● $n₁ and $n₂ shall be both finals or non-finals")
                    return false
                end
                if (n₁ ∈ F₁ᵏᵉʸ && n₂ ∈ F₂ᵏᵉʸ)
                    w₁ = F₁[n₁]
                    w₂ = F₂[n₂]
                    if !isapprox(w₁, w₂; atol, rtol)
                        redprintln("● final weights of $q₁ and $q₂ are different, $w₁ ≠ $w₂")
                        return false
                    end
                end
                n₁n₂ = tuple(n₁,n₂)
                if n₁n₂ ∉ S
                    push!(S, n₁n₂)
                    push!(Q, n₁n₂)
                end
            end
        end
    end
    return true
end


"""
    equals(f₁::WFST{N₁, I, O, W₁},
           f₂::WFST{N₂, I, O, W₂};
         atol::Real=1e-3,
         rtol::Real=1e-3) -> maybesame::Bool where {N₁, N₂, I, O, W₁, W₂} 
Easy and fast mode to judge if `f₁` equals to `f₂` without determination and minimization. 
kwargs `atol` and `rtol` is used to compare the weights. If anyone of `f₁` and `f₂` has more 
then one start state, then the initial weights are not compared, so better to use preprocessed 
`f₁` and `f₂` with `onestart!` if you don't mind to change `f₁` and `f₂` inplace.
!!! warning
    + if `maybesame` is `true` then `f₁` == `f₂` must be true
    + if `maybesame` is `false`, then `f₁` and `f₂` still maybe the same.
"""
function equals(f₁::WFST{N₁, I, O, W₁},
                f₂::WFST{N₂, I, O, W₂};
                atol::Real=1e-3,
                rtol::Real=1e-3) where {N₁, N₂, I, O, W₁, W₂}
    # lazy methods through numbers of ...
    nstarts(f₁) ≠ nstarts(f₂) && return false
    nfinals(f₁) ≠ nfinals(f₂) && return false
    nstates(f₁) ≠ nstates(f₂) && return false

    S = Set{Tuple{N₁,N₂}}()
    Q = Vector{Tuple{N₁,N₂}}()
    cmpinit = isone(nstarts(f₁)) && isone(nstarts(f₂))
    for (q₁,w₁) ∈ startsof(f₁), (q₂,w₂) ∈ startsof(f₂)
        if cmpinit
            !isapprox(w₁, w₂; atol, rtol) && return false
        end
        push!(S, (q₁,q₂))
        push!(Q, (q₁,q₂))
    end

    E₁ = statesof(f₁); F₁ = finalsof(f₁); F₁ᵏᵉʸ = keys(F₁);
    E₂ = statesof(f₂); F₂ = finalsof(f₂); F₂ᵏᵉʸ = keys(F₂);
    while !isempty(Q)
        q₁,q₂ = pop!(Q)
        arcs₁ = E₁[q₁]
        arcs₂ = E₂[q₂]
        L = length(arcs₁)
        M = length(arcs₂)
        L ≠ M && return false
        # ────── hash to avoid O(n²) complexity ──────
        io₁2edges₁ = Dict{Tuple{I,O},Vector{Arc{N₁, I, O, W₁}}}() # (i1,o1)=>[e1,e2,...]
        io₂2edges₂ = Dict{Tuple{I,O},Vector{Arc{N₂, I, O, W₂}}}() # (i2,o2)=>[e1,e2,...]
        for (e₁, e₂) ∈ zip(arcs₁, arcs₂)
            io₁ = tuple(ilabel(e₁), olabel(e₁))
            io₂ = tuple(ilabel(e₂), olabel(e₂))
            !haskey(io₁2edges₁, io₁) && (io₁2edges₁[io₁] = Arc{N₁, I, O, W₁}[])
            !haskey(io₂2edges₂, io₂) && (io₂2edges₂[io₂] = Arc{N₂, I, O, W₂}[])
            push!(io₁2edges₁[io₁], e₁)
            push!(io₂2edges₂[io₂], e₂)
        end
        length(io₁2edges₁) ≠ length(io₂2edges₂) && return false

        for io₁ ∈ keys(io₁2edges₁)
            !haskey(io₂2edges₂, io₁) && return false
            edges₁ = io₁2edges₁[io₁]
            edges₂ = io₂2edges₂[io₁]
            for (e₁, e₂) ∈ zip(sort!(edges₁, by=weight), sort!(edges₂, by=weight))
                w₁ = weight(e₁)
                w₂ = weight(e₂)
                !isapprox(w₁, w₂; atol, rtol) && return false
                n₁ = next(e₁)
                n₂ = next(e₂)
                xor(n₁ ∈ F₁ᵏᵉʸ,   n₂ ∈ F₂ᵏᵉʸ) && return false
                if (n₁ ∈ F₁ᵏᵉʸ && n₂ ∈ F₂ᵏᵉʸ)
                    w₁ = F₁[n₁]
                    w₂ = F₂[n₂]
                    !isapprox(w₁, w₂; atol, rtol) && return false
                end
                n₁n₂ = tuple(n₁,n₂)
                if n₁n₂ ∉ S
                    push!(S, n₁n₂)
                    push!(Q, n₁n₂)
                end
            end
        end
    end
    return true
end



"""
    isequal(T₁::WFST{N₁, I, O, W₁},
            T₂::WFST{N₂, I, O, W₂},
            preprocess::Function=x -> min( pushw( tdet( noeps(x) ) ) );
            atol::Real=1e-3,
            rtol::Real=1e-3) :: Bool where {N₁, N₂, I, O, W₁, W₂}

Return `true` if `T₁` == `T₂`. By default both `T₁` and `T₂` are preprocessed by:
+ `rmeps`, empty transitions may lead to infinite numbers of equivalent paths
+ `pushweight`, to eliminate structural differences in weight distribution
+ `detwfst`
+ `min`
kwargs `atol` and `rtol` is used to compare the weights.
!!! note 
    Equivalence determination algorithms are available only for commutative, additive idempotent, 
    cancellative, invertible and complete semirings (Tropical/Boolean/Probability). 

        ┌────────────────┬───────────────┬──────────────┬──────────────┬────────────┬────────────────┐
        │ Requirements   │ + Commutative │ + Idempotent │ × Invertible │ + Complete │ + Cancellative │
        ├────────────────┼───────────────┼──────────────┼──────────────┼────────────┼────────────────┤
        │ pushweight     │    yes        │              │      yes     │    yes     │                │
        │ rmeps          │    yes        │              │              │    yes     │                │
        │ detwfst        │    yes        │     yes      │              │    yes     │                │
        │ min            │    yes        │     yes      │              │    yes     │      yes       │
        └────────────────┴───────────────┴──────────────┴──────────────┴────────────┴────────────────┘

"""
function Base.isequal(T₁::WFST{N₁, I, O, W₁},
                      T₂::WFST{N₂, I, O, W₂},
                      preprocess::Function=x->min( pushw( tdet( rmeps(x) ) ) );
                      atol::Real=1e-3,
                      rtol::Real=1e-3) where {N₁, N₂, I, O, W₁, W₂}
    return equals(preprocess(T₁), preprocess(T₂);atol,rtol)
end


@inline function Base.:≠(T₁::WFST{N₁, I, O, W₁},
                         T₂::WFST{N₂, I, O, W₂}) where {N₁, N₂, I, O, W₁, W₂}
    return !isequal(T₁, T₂)
end


@inline function Base.:(==)(T₁::WFST{N₁, I, O, W₁},
                            T₂::WFST{N₂, I, O, W₂},) where {N₁, N₂, I, O, W₁, W₂}
    return isequal(T₁, T₂)
end


"""
    rmambiguity(T::WFST) -> Q::WFST
    
Remove ambiguity by `min( push( tdet( rmeps(T) ) ) )`
"""
@inline function rmambiguity(T::WFST)
    return min( pushw( tdet( rmϵ(T) ) ) )
end

