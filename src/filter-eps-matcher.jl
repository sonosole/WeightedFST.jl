abstract type EpsilonFilter end

"""
It's a 3-state epsilon-matching filter 
for composition of two WFSTs `T₁ ∘ T₂`.
# References
+ *3-Way Composition of Weighted Finite-State Transducers* by Cyril Allauzen and Mehryar Mohri
+ *Speech Recognition Algorithms Using Weighted Finite-State Transducers* by Takaaki Hori and Atsushi Nakamura
"""
struct EpsMatcher{L,W} <: EpsilonFilter
    filter :: WFST{Int,L,L,W}
    ε₁     :: L
    ε₂     :: L
    block  :: Int
    function EpsMatcher(ε₁::L, ε₂::L, ::Type{W}) where {L,W}
        εmatcher = WFST{Int,L,L,W}()
        addstart(εmatcher, 0)
        addarc(εmatcher, 0, 0, ε₂, ε₁) # 0─ε₂:ε₁─►0
        addarc(εmatcher, 0, 1, ε₁, ε₁) # 0─ε₁:ε₁─►​1
        addarc(εmatcher, 1, 1, ε₁, ε₁) # ​1─ε₁:ε₁─►1
        addarc(εmatcher, 0, 2, ε₂, ε₂) # 0─ε₂:ε₂─►2
        addarc(εmatcher, 2, 2, ε₂, ε₂) # 2─ε₂:ε₂─►2
        addfinal(εmatcher, 0)
        addfinal(εmatcher, 1)
        addfinal(εmatcher, 2)
        new{L,W}(εmatcher, ε₁, ε₂, 3)
    end
end


@inline function geteps(m::EpsMatcher{L,W}) where {L,W}
    εs = Set{L}()
    push!(εs, m.ε₁)
    push!(εs, m.ε₂)
    return εs
end

@inline function filterof(m::EpsMatcher)
    return m.filter
end


@inline function blockid(m::EpsMatcher)
    return m.block
end

function Base.show(io::IO, ::MIME"text/plain", f::EpsMatcher{L,W}) where {L,W}
    ε₁ = f.ε₁
    ε₂ = f.ε₂
    b  = f.block
    println("EpsMatcher(ε₁=$ε₁, ε₂=$ε₂, block=$b)")
    show(io, MIME("text/plain"), f.filter)
end



startsof(m::EpsMatcher) = startsof(m.filter)
finalsof(m::EpsMatcher) = finalsof(m.filter)
statesof(m::EpsMatcher) = statesof(m.filter)


"""
    isblocked(m::EpsMatcher, q::Int)::Bool
Return `true` if `q` is the blocking state of `m`
"""
@inline function isblocked(m::EpsMatcher, q::Int)
    return isequal(m.block, q)
end



"""
    epsloopT1(Φ::EpsMatcher{L,W}, q::N, ::Type{I}) where {L,W,N,I}

Virtual epsilon loop of every state of T₁::WFST{N,I,L,W}, q── ε:ε₁ ──►q
"""
@inline function epsloopT1(Φ::EpsMatcher{L,W}, q::N, ::Type{I}) where {L,W,N,I}
    return Arc(q, one(I), Φ.ε₁, one(W))
end
@inline function epsloopT1(Φ::EpsMatcher)
    return Φ.ε₁
end

"""
    epsloopT2(Φ::EpsMatcher{L,W}, q::N, ::Type{O}) where {L,W,N,O}
Virtual epsilon loop of every state of T₂::WFST{N,L,O,W}, q── ε₂:ε ──►q 
"""
@inline function epsloopT2(Φ::EpsMatcher{L,W}, q::N, ::Type{O}) where {L,W,N,O}
    return Arc(q, Φ.ε₂, one(O), one(W))
end
@inline function epsloopT2(Φ::EpsMatcher)
    return Φ.ε₂
end

"""
    oepsT1(Φ::EpsMatcher{L,W}, o₁::L) where {W, L}
Change output ε of T₁ to ε₂, i.e. from p── x:ε​ ──►n to p── x:ε₂​ ──►n
"""
@inline function oepsT1(Φ::EpsMatcher{L,W}, o₁::L) where {W, L}
    return !isone(o₁) ? o₁ : Φ.ε₂
end


"""
    iepsT2(Φ::EpsMatcher{L,W}, i₂::L) where {W, L}
Change input ε of T₂ to ε₁, i,e, from u── ε:x ──►v to u── ε₁:x ──►v
"""
@inline function iepsT2(Φ::EpsMatcher{L,W}, i₂::L) where {W, L}
    return !isone(i₂) ? i₂ : Φ.ε₁
end


"""
    next(Φ::EpsMatcher{L,W},
        o₁::L,
        i₂::L,
        qf::Int) where {L,W} -> next_state_of_Φ :: Int

Return the next state of the epsilon-matching-filter `Φ` 
according to the current state `qf` of `Φ` and the output
of transition `e₁` of the first WFST `T₁` and the input 
of transition `e₂` of the second WFST `T₂`.
"""
function next(Φ::EpsMatcher{L,W},
             o₁::L, # output of T₁
             i₂::L, #  input of T₂
             qf::Int) where {W,L}

    E = Φ.filter.states
    #= 0─x:x─►0 and 1─x:x─►0 and 2─x:x─►0 =#
    if o₁ ≠ Φ.ε₂ && i₂ ≠ Φ.ε₁
        isequal(o₁, i₂) && return 0
    end

    # ──∗:o₁──► × ──ilabel(e):olabel(e)──► × ──i₂:∗──►
    for e ∈ get(E, qf, Arc{Int,L,L,W}[])
        if o₁ == ilabel(e) && olabel(e) == i₂
            return next(e)
        end
    end

    # all other cases not allowed
    return Φ.block
end

