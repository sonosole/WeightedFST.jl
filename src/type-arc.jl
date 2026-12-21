mutable struct Arc{D,I,O,W}
    next :: D  # state where this arc goes to
    i    :: I  # input label
    o    :: O  # output label
    w    :: W  # weight
    function Arc(d::D, i::I, o::O, w::W) where {D,I,O,W}
        new{D,I,O,W}(d, i, o, w)
    end
end


Base.one(::Type{Char}) = 'ε'
Base.isone(c::Char) = isequal(c, 'ε')

function Base.show(io::IO, e::Arc)
    s,i,o,w = e.next, e.i, e.o, e.w
    IL = isone(i) ? "ε" : i
    OL = isone(o) ? "ε" : o
    return print(io, "→$s $IL:$OL/$w")
end


function isiowequal(e₁::Arc{D,I,O,W}, 
                    e₂::Arc{D,I,O,V};
                    atol::Real=1e-3,
                    rtol::Real=1e-3) where {D,I,O,W,V}
    i₁,o₁,w₁ = e₁.i, e₁.o, e₁.w
    i₂,o₂,w₂ = e₂.i, e₂.o, e₂.w
    !isapprox(w₁,w₂;atol,rtol) && return false
    !isequal(o₁,o₂) && return false
    !isequal(i₁,i₂) && return false
    return true
end


function Base.isequal(e₁::Arc{D₁,I,O,W},
                      e₂::Arc{D₂,I,O,V};
                      atol::Real=1e-3,
                      rtol::Real=1e-3) where {D₁,D₂,I,O,W,V}
    i₁,o₁,w₁ = e₁.i, e₁.o, e₁.w
    i₂,o₂,w₂ = e₂.i, e₂.o, e₂.w
    !isapprox(w₁,w₂;atol,rtol) && return false
    !isequal(o₁,o₂) && return false
    !isequal(i₁,i₂) && return false
    return true
end

@inline function Base.:(==)(e₁::Arc{D,I,O,W},
                            e₂::Arc{D,I,O,V}) where {D,I,O,W,V}
    return isequal(e₁, e₂)
end

@inline function Base.:≠(e₁::Arc{D,I,O,W},
                         e₂::Arc{D,I,O,V}) where {D,I,O,W,V}
    return !isequal(e₁, e₂)
end


@inline function swapio!(e::Arc{D,L,L,W}) where {D,L,W}
    e.i, e.o = e.o, e.i
    return nothing
end


"""
    iseps(arc::Arc)
Return `true` if the input and output labels of `arc` are all epsilion.
"""
@inline function iseps(arc::Arc)
    return isone(ilabel(arc)) && isone(olabel(arc))
end


"""
    isieps(arc::Arc)
Return `true` if the input label of `arc` is epsilion.
"""
@inline isieps(arc::Arc) = isone(ilabel(arc))


"""
    isoeps(arc::Arc)
Return `true` if the output label of `arc` is epsilion.
"""
@inline isoeps(arc::Arc) = isone(olabel(arc))


@inline iown(arc::Arc)   = arc.i, arc.o, arc.w, arc.next
@inline ilabel(arc::Arc) = arc.i
@inline olabel(arc::Arc) = arc.o
@inline weight(arc::Arc) = arc.w
@inline next(arc::Arc)   = arc.next


"""
    ismatched(e₁::Arc{N₁,I,L}, e₂::Arc{N₂,L,O})
Return `true` if `olabel(e₁) == ilabel(e₂)`. This definition is intend for labels of 
common types e.g. `Integer` or `String`. But if `L` is a weird type, let's say a `Tuple` 
or a `Vector`, then import `ismatched` and override it with your own label type, then 
the composition operation may create some thing cool, see the example below.

# Example
```julia
import WeightedFST.ismatched
@inline function ismatched(e₁::Arc{D, I, Vector{Float32}},
                           e₂::Arc{D, Vector{Float32}, O}) where {D,I,O}
    similarity = cosine_similarity_metric(olabel(e₁), ilabel(e₂))
    return similarity > 0.95 ? true : false
end
```

!!! note
    The order of `e₁` and `e₂` is important, `ismatched(e₁,e₂)` does not mean `ismatched(e₂,e₁)`
"""
@inline function ismatched(e₁::Arc{N₁,I,L},
                           e₂::Arc{N₂,L,O}) where {N₁,N₂,I,L,O}
    return isequal(e₁.o, e₂.i)
end


"""
Return `true` if `olabel(e₁) == ilabel(e₂)` && olabel(e₂) == ilabel(e₃).
"""
@inline function ismatched(e₁::Arc{N₁,A,B},
                           e₂::Arc{N₂,B,C},
                           e₃::Arc{N₃,C,D}) where {N₁,N₂,N₃,A,B,C,D}
    return isequal(e₁.o, e₂.i) && isequal(e₂.o, e₃.i)
end


function ilabelsof(edges::Vector{Arc{N,I,O,W}}) where {N,I,O,W}
    isyms = Set{I}()
    for arc ∈ edges
        push!(isyms, ilabel(arc))
    end
    return isyms
end




# ╭─────────────────── don't need to construct a new vec ────────────────────╮🥕
struct ArcsArcIter{N,I,O,W}
    edges :: Vector{Arc{N,I,O,W}}
    extra :: Arc{N,I,O,W}
    count :: Int
    function ArcsArcIter(arcsvec :: Vector{Arc{N,I,O,W}},
                         onemore :: Arc{N,I,O,W}) where {N,I,O,W}
        new{N,I,O,W}(arcsvec, onemore, length(arcsvec))
    end
end

function Base.iterate(iter::ArcsArcIter{N,I,O,W}) where {N,I,O,W}
    return iterate(iter, 1)
end

function Base.iterate(iter::ArcsArcIter{N,I,O,W}, state::Int) where {N,I,O,W}
    L = iter.count
    if state ≤ L
        return (iter.edges[state], state + 1)
    elseif state == L + 1
        return (iter.extra, state + 1)
    else
        return nothing
    end
end
#╰───────────────────────────────────────────────────────────────────────────╯🥕
