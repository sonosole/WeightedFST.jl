# demo usage
function sumnorm(x::Array)
    return x .* inv(sum(x))
end


"""
    amfst(N::Int, T::Int; digits::Int=2) -> A::WFST{Int,String,String,Float32}
Create a acoustic model with `N` output probabilities, lasting `T` timesteps. 
It's like a `N` × `T` lattice. `digits` are used to control the probabilistic 
truncated accuracy.

# Example
```julia
julia> amfst(3,4)
WFST{Float32}
 ● starts
   0/1.0 
 ● finals
   4/1.0 
 ⤷ transitions
   0→1 X₁:S₁/0.31
   0→1 X₁:S₂/0.35
   0→1 X₁:S₃/0.32
   2→3 X₃:S₁/0.47
   2→3 X₃:S₂/0.24
   2→3 X₃:S₃/0.28
   3→4 X₄:S₁/0.25
   3→4 X₄:S₂/0.25
   3→4 X₄:S₃/0.49
   1→2 X₂:S₁/0.5
   1→2 X₂:S₂/0.38
   1→2 X₂:S₃/0.11
```
"""
function amfst(N::Int, T::Int; digits::Int=2)
    A = WFST{Int,String,String,Float32}()
    addstart(A, 0)
    addfinal(A, T)
    for t = 1:T
        i = "x" * subdigits(t)
        v = sumnorm(rand(Float32, N))
        for n = 1:N
            o = "s" * subdigits(n)
            w = floor(v[n]; digits)
            addarc(A, t-1, t, i, o, w)
        end
    end
    return A
end


"""
    hmmfst(N::Int; digits::Int=2) -> H::WFST{Int,String,String,Float32}
Create a `N` states HMM model, probabilities are randomly sampled. `digits` 
are used to control the probabilistic truncated accuracy.
# Example
```julia
julia> hmmfst(3)
WFST{Float32}
 ● starts
   2/1.0 
   3/1.0 
   1/1.0 
 ● finals
   2/1.0 
   3/1.0 
   1/1.0 
 ⤷ transitions
   2→1 S₂:S₁/0.53
   2→2 S₂:S₂/0.16
   2→3 S₂:S₃/0.3
   3→1 S₃:S₁/0.55
   3→2 S₃:S₂/0.39
   3→3 S₃:S₃/0.05
   1→1 S₁:S₁/0.11
   1→2 S₁:S₂/0.46
   1→3 S₁:S₃/0.41
```
"""
function hmmfst(N::Int; digits::Int=2)
    H = WFST{Int,String,String,Float32}()
    for n = 1:N
        i = "s" * subdigits(n)
        v = sumnorm(rand(Float32, N))
        for m = 1:N
            o = "s" * subdigits(m)
            w = floor(v[m]; digits)
            addarc(H, n, m, i, o, w)
        end
        addstart(H, n)
        addfinal(H, n)
    end
    return H
end


"""
    demofst(N::Int, T::Int; digits::Int=2) -> lattice :: WFST{Int,String,String,Float32}
Create a decoding lattice with `N` output probabilities, lasting `T` timesteps. 
It's made by `compose(amfst(N,T), hmmfst(N))`. `digits` are used to control the 
probabilistic truncated accuracy.
"""
function demofst(N::Int, T::Int; digits::Int=2)
    return compose(amfst(N,T;digits), hmmfst(N;digits))
end



## --------------------------------------------------------

"""
julia> one2one("")
ERROR: BoundsError: attempt to access empty String at index [1:1]

julia> one2one("1")
"1"
"""
@inline function one2one(symbols::L) where L <: Union{AbstractString, AbstractVector}
    return symbols[1:1]
end


"""
julia> two2end("") # 😂 this works
""
julia> two2end("1") # 😂 this works too, yeah ""^n == ""
""
julia> two2end("12")
"2"
julia> two2end("123")
"23"
"""
@inline function two2end(symbols::L) where L <: Union{AbstractString, AbstractVector}
    return symbols[2:end]
end


"""
julia> oneornil("")
""
julia> oneornil("1")
"1"
"""
@inline function oneornil(symbols::L) where L <: AbstractString
    # string[1:1]::String, but string[1]::Char
    return !isempty(symbols) ? symbols[1:1] : one(L)
end


"""
    oneornil(symbols::L) where L <: AbstractVector
Get the first element, if symbols is empty then return one(L)

julia> oneornil(String[])
 ""
julia> oneornil(["1"])
 "1"
julia> oneornil(["1", "2"])
 "1"
"""
@inline function oneornil(symbols::Vector{L}) where L
    return !isempty(symbols) ? first(symbols) : one(L)
end

@inline function ⊡(symbols::Vector{L}, s::L) where L
    newsyms = deepcopy(symbols) # must create a new
    return !isempty(s) ? push!(newsyms, s) : newsyms
end

@inline function ⊡(symbols1::Vector{L}, symbols2::Vector{L}) where L
    newsyms = deepcopy(symbols1) # must create a new
    return append!(newsyms, symbols2)
end



"""
    randlinearifst(src::String, z::Int=5)
Split `src` into `x` by dlm=" ", then make a linear FST with `length(x)+z` ϵ:ϵ/1 arcs, 
then randomly insert elements from `x` into FST's arcs as input. It's designed for testing 
epsilon normalization algorithm.
"""
function randlinearifst(src::String, z::Int=5)
    x = string.(split(src))
    N = length(x)        
    T = WFST()
    c = 1
    w = 0.1 : 0.1 : 0.9
    for doit ∈ shuffle!(append!(ones(Bool, N), zeros(Bool,z)))
        if doit
            a = !isempty(x) ? popfirst!(x) : ""
            addarc(T, c-1, c, a, "", rand(w))
        else
            addeps(T, c-1, c, rand(w))
        end
        c += 1
    end
    addstart(T, 0)
    addfinal(T, c-1, rand(w))
    addfinal(T, rand(0:c-2), rand(w))
    return T
end


"""
    randlinearofst(src::String, z::Int=5)
Split `src` into `x` by dlm=" ", then make a linear FST with `length(x)+z` ϵ:ϵ/1 arcs, 
then randomly insert elements from `x` into FST's arcs as output. It's designed for testing 
epsilon normalization algorithm.
"""
function randlinearofst(src::String, z::Int=5)
    x = string.(split(src))
    N = length(x)        
    T = WFST()
    c = 1
    w = 0.1 : 0.1 : 0.9
    for doit ∈ shuffle!(append!(ones(Bool, N), zeros(Bool,z)))
        if doit
            a = !isempty(x) ? popfirst!(x) : ""
            addarc(T, c-1, c, "", a, rand(w))
        else
            addeps(T, c-1, c, rand(w))
        end
        c += 1
    end
    addstart(T, 0)
    addfinal(T, c-1, rand(w))
    addfinal(T, rand(0:c-2), rand(w))
    return T
end


"""
    randlinearfst(src::String, z::Int=5)
Split `src` into `x` by dlm=" ", then make a linear FST with `length(x)+z` ϵ:ϵ/1 arcs, 
then randomly insert elements from `x` into FST's arcs as input(lowercased) and output(uppercased). 
It's designed for testing epsilon synchronization algorithm.
"""
function randlinearfst(src::String, z::Int=5)
    s = string.(split(src))
    N = length(s)
    B = append!(ones(Bool, N), zeros(Bool,z))
    x = lowercase.(deepcopy(s))
    y = uppercase.(deepcopy(s))
    T = WFST()
    c = 1
    w = 0.1 : 0.1 : 0.9
    #  ───── input labels ──────
    for doit ∈ shuffle!(B)
        addeps(T, c-1, c, rand(w))
        if doit
            T[c-1][1].i = !isempty(x) ? popfirst!(x) : ""
        end
        c += 1
    end
    addstart(T, 0)
    addfinal(T, c-1, rand(w))
    addfinal(T, rand(0:c-2), rand(w))
    #  ───── output labels ──────
    c = 1
    for doit ∈ shuffle!(B)
        if doit
            T[c-1][1].o = !isempty(y) ? popfirst!(y) : ""
        end
        c += 1
    end
    return T
end



"""
    rmselfloops(T::WFST{N,I,O,W}) where {N,I,O,W} -> R :: WFST{N,I,O,W}
Remove each state's self loop.
"""
function rmselfloops(T::WFST{N,I,O,W}) where {N,I,O,W}
    R = WFST{N,I,O,W}()
    for (start, w) ∈ startsof(T) addstart(R, start, w) end
    for (final, w) ∈ finalsof(T) addfinal(R, final, w) end
    for (src, arcs) ∈ statesof(T), e ∈ arcs
        dst = next(e)
        isequal(src, dst) && continue
        addarc(R, src, dst, ilabel(e), olabel(e), weight(e))
    end
    return R
end


"""
    ckws() :: WFST{Int64, String, String, Float64}
Return C language's keywords as a WFST for demonstration purpose.
"""
function ckws()
    char_ = dictwfst("char c h a r")
    const_ = dictwfst("const c o n s t")
    case_ = dictwfst("case c a s e")
    if_ = dictwfst("if i f")
    int_ = dictwfst("int i n t")
    else_ = dictwfst("else e l s e")
    enum_ = dictwfst("enum e n u m")
    short_ = dictwfst("short s h o r t")
    sign_ = dictwfst("signed s i g n e d")
    sizeof_ = dictwfst("sizeof s i z e o f")
    return xeps(char_ + const_ + case_ + if_ + int_ + else_ + enum_ + short_ + sign_ + sizeof_)
end

