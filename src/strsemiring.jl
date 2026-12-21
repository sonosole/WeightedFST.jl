"""
``Infstr`` is an **`infinite-possible-string`** having **`infinite`** kinds of variants, so we use 
symbol `∞` when printing. `Infstr` can be seen as such a string that any string `s ∈ ∞`, so that:
+ if `+` is `longest-common-prefix/suffix`, then `∞` + `s` = `s`
+ if `*` is concatenation, then `∞` * `s` = `∞`, i.e. still a `infinite-possible-string`
"""
struct Infstr <: AbstractString end


const ☍ = Infstr()
Base.ncodeunits(::Infstr) = 3
Base.codeunit(::Infstr) = UInt8
Base.iterate(::Infstr) = ("☍", 1)
Base.iterate(::Infstr, ::Integer) = nothing
Base.show(io::IO, ::Infstr) = print(io, "☍")
Base.isvalid(::Infstr, i::Integer) = isequal(i,1) ? true : false

promote_rule(::Type{Infstr}, ::Type{T}) where T <: AbstractString = T
promote_rule(::Type{T}, ::Type{Infstr}) where T <: AbstractString = T

# corner cases of "add"
ˡᶜᵖʳᵉᶠⁱˣ(::Infstr, y::S) where S <:AbstractString = y
ˡᶜᵖʳᵉᶠⁱˣ(x::S, ::Infstr) where S <:AbstractString = x
ˡᶜᵖʳᵉᶠⁱˣ(::Infstr, ::Infstr) = ☍

ˡᶜˢᵘᶠᶠⁱˣ(::Infstr, y::S) where S <:AbstractString = y
ˡᶜˢᵘᶠᶠⁱˣ(x::S, ::Infstr) where S <:AbstractString = x
ˡᶜˢᵘᶠᶠⁱˣ(::Infstr, ::Infstr) = ☍


# corner cases of "mul"
Base.:*(::Infstr, ::S) where S <:AbstractString = ☍
Base.:*(::S, ::Infstr) where S <:AbstractString = ☍
Base.:*(::Infstr, ::Infstr) = ☍



Base.isequal(::Infstr, ::S) where S <:AbstractString = false
Base.isequal(::S, ::Infstr) where S <:AbstractString = false
Base.isequal(::Infstr, ::Infstr) = true

Base.:(==)(::Infstr, ::S) where S <:AbstractString = false
Base.:(==)(::S, ::Infstr) where S <:AbstractString = false
Base.:(==)(::Infstr, ::Infstr) = true

Base.:(!=)(::Infstr, ::S) where S <:AbstractString = true
Base.:(!=)(::S, ::Infstr) where S <:AbstractString = true
Base.:(!=)(::Infstr, ::Infstr) = false


"""
    ˡᶜᵖʳᵉᶠⁱˣ(x::S, y::S) where S <: Union{AbstractString, AbstractVector}

Return the longest common prefix between `x` and `y`.
"""
function ˡᶜᵖʳᵉᶠⁱˣ(x::S, y::S) where S <: Union{AbstractString, AbstractVector}
    offset = 0  # offset from 1st index
    n = min(length(x), length(y))
    for i = 1:n
        !isequal(x[i], y[i]) && break
        offset = i
    end
    return x[1 : offset]
end



"""
    ˡᶜˢᵘᶠᶠⁱˣ(x::S, y::S) where S <: Union{AbstractString, AbstractVector}

Return the longest common suffix between `x` and `y`.
"""
function ˡᶜˢᵘᶠᶠⁱˣ(x::S, y::S) where S <: Union{AbstractString, AbstractVector}
    offset = 0   # offset from last index
    lx = length(x)
    ly = length(y)
    n  = min(lx, ly)
    while offset < n
        !isequal(x[lx-offset], y[ly-offset]) && break
        offset += 1
    end
    return x[lx-offset+1 : lx]
end



"""
    ᵈᵉᵖʳᵉᶠⁱˣ(x::S, y::S) where S <: Union{AbstractString, AbstractVector}
Remove the common prefix from `x`

# Example
```julia
julia> ᵈᵉᵖʳᵉᶠⁱˣ("abcd","ab")
"cd"
julia> ᵈᵉᵖʳᵉᶠⁱˣ("abc","abcd")
ERROR: length of "abc" is less than length of "abcd"
...
```
"""
function ᵈᵉᵖʳᵉᶠⁱˣ(x::S, y::S) where S <: Union{AbstractString, AbstractVector}
    lx = length(x)
    ly = length(y)
    if lx < ly
        error("length of \"$x\" is less than length of \"$y\"")
    end

    offset = 0  # offset from 1st index
    for i = 1:ly
        !isequal(x[i], y[i]) && break
        offset = i
    end
    return x[offset+1:lx]
end


"""
    ᵈᵉˢᵘᶠᶠⁱˣ(x::S, y::S) where S <: Union{AbstractString, AbstractVector}
Remove the common suffix from `x`

# Example
```julia
julia> ᵈᵉˢᵘᶠᶠⁱˣ("abcd","cd")
"ab"
julia> ᵈᵉˢᵘᶠᶠⁱˣ("abc","abcdc")
ERROR: length of "abc" is less than length of "abcdc"
...
```
"""
function ᵈᵉˢᵘᶠᶠⁱˣ(x::S, y::S) where S <: Union{AbstractString, AbstractVector}
    lx = length(x)
    ly = length(y)
    if lx < ly
        error("length of \"$x\" is less than length of \"$y\"")
    end
    n = min(lx, ly)
    offset = 0          # offset from last index
    while offset < n
        !isequal(x[lx-offset], y[ly-offset]) && break
        offset += 1
    end
    return x[1 : lx-offset]
end

