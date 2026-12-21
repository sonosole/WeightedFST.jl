struct WFST{N,I,O,W}
    states :: Dict{N, Vector{Arc{N,I,O,W}}}
    starts :: Dict{N, W}
    finals :: Dict{N, W}
    function WFST{N,I,O,W}(states::Dict{N, Vector{Arc{N,I,O,W}}},
                           starts::Dict{N, W},
                           finals::Dict{N, W}) where {N, I, O, W}
        return new{N,I,O,W}(states, starts, finals)
    end
end


"""
    WFST{N,I,O,W}()
Make an `empty` WFST object, where \n
+ `N` is the type of states, e.g. `Int`
+ `I` is the type of input label on arc, e.g. `String`
+ `O` is the type of output label on arc, e.g. `String`
+ `W` is the type of weight on arc, e.g. `Float64`, `Semiring`
# Example
```julia
julia> WFST{Int,String,String,Float16}()
WFST{Float16}
 starts:
 finals:
 transitions:
```
"""
function WFST{N,I,O,W}() where {N,I,O,W}
    states = Dict{N,Vector{Arc{N,I,O,W}}}()
    startsw = Dict{N,W}()
    finalsw = Dict{N,W}()
    return WFST{N,I,O,W}(states, startsw, finalsw)
end



"""
    WFST(src::N, dst::N, i::I, o::O, w::W)
Make an `empty` WFST object via argument examples, where \n
+ `N` is the type of states, e.g. `Int`
+ `I` is the type of input label on arc, e.g. `String`
+ `O` is the type of output label on arc, e.g. `String`
+ `W` is the type of weight on arc, e.g. `Float64`, `Semiring`
!!! note
    all the input arguments are not used, they are just a type hint for convenience.
# Example
```julia
julia> WFST(0,1, "hello", "kitty", Float16(3.14))
WFST{Float16}
 starts:
 finals:
 transitions:
```
"""
function WFST(::N, ::N, ::I, ::O, ::W) where {N, I, O, W}
    states  = Dict{N, Vector{Arc{N,I,O,W}}}()
    startsw = Dict{N, W}()
    finalsw = Dict{N, W}()
    return WFST{N,I,O,W}(states, startsw, finalsw)
end


"""
    WFST()
Make an empty `WFST{Int,String,String,Float64}` object. This constructor is mainly used for fast prototyping.
"""
function WFST()
    states  = Dict{Int, Vector{Arc{Int,String,String,Float64}}}()
    startsw = Dict{Int, Float64}()
    finalsw = Dict{Int, Float64}()
    return WFST{Int,String,String,Float64}(states, startsw, finalsw)
end


"""
    WFST(states::Dict{N, Vector{Arc{N,I,O,W}}},
         starts::Dict{N, W},
         finals::Dict{N, W})

Make a fst object by passing all the field values. This constructor is mainly for `copy` and `deepcopy` use.

+ `N` is the type of states, e.g. `Int`
+ `I` is the type of input label on arc, e.g. `String`
+ `O` is the type of output label on arc, e.g. `String`
+ `W` is the type of weight on arc, e.g. `Float64`, `Semiring`
"""
function WFST(states::Dict{N, Vector{Arc{N,I,O,W}}},
              starts::Dict{N, W},
              finals::Dict{N, W}) where {N, I, O, W}
    return WFST{N,I,O,W}(states, starts, finals)
end



global MAXSHOWN = 10
function set_max_shown(count::Int)
    global MAXSHOWN
    MAXSHOWN = count
    return nothing
end


@inline green(str::AbstractString) = "\e[38;2;54;206;30m$str\e[0m"
@inline gold(str::AbstractString)  = "\e[38;2;255;166;1m$str\e[0m"
@inline pink(str::AbstractString)  = "\e[38;2;255;86;118m$str\e[0m"

function Base.show(io::IO, ::MIME"text/plain", f::WFST{N, I, O, W}) where {N, I, O, W}
    println(io, "WFST{$W}")
    println(io, gold(" ● starts"));i=1;
    for (state, weight) ∈ f.starts
        println(io, "   $state/$weight ")
        i += 1
        i > MAXSHOWN && break
    end;i > MAXSHOWN && println(io, "   ...")

    println(io, pink(" ● finals"));i=1;
    for (state, weight) ∈ f.finals
        println(io, "   $state/$weight ")
        i += 1
        i > MAXSHOWN && break
    end;i > MAXSHOWN && println(io, "   ...")

    println(io, green(" ⤷ transitions"));i=1;
    for (state, arcs) ∈ f.states
        j = 1
        for arc ∈ arcs
            println(io, "   $state", arc)
            j += 1
            j > MAXSHOWN && break
        end;j > MAXSHOWN && println(io, "   ...")
        i += 1
        i > MAXSHOWN && break
    end;i > MAXSHOWN && println(io, "   ...")
end


@inline function Base.getindex(T::WFST{N}, node::N) where N
    return T.states[node]
end

@inline function Base.getindex(T::WFST{N}, node::N, arcidx::Union{Int, UnitRange{Int}, StepRange{Int, Int}}) where N
    return T.states[node][arcidx]
end


    Base.copy(x::WFST) = WFST(    copy(x.states),     copy(x.starts),     copy(x.finals))
Base.deepcopy(x::WFST) = WFST(deepcopy(x.states), deepcopy(x.starts), deepcopy(x.finals))


# judgements
@inline isstart(fsa::WFST{N}, s::N) where N = haskey(fsa.starts, s)
@inline isfinal(fsa::WFST{N}, f::N) where N = haskey(fsa.finals, f)

function haseps(T::WFST)
    for arcs ∈ values(T.states), arc ∈ arcs
        if isone(ilabel(arc)) || isone(olabel(arc))
            return true
        end
    end
    return false
end

function hasieps(T::WFST)
    for arcs ∈ values(T.states), arc ∈ arcs
        isone(ilabel(arc)) && return true
    end
    return false
end


function hasoeps(T::WFST)
    for arcs ∈ values(T.states), arc ∈ arcs
        isone(olabel(arc)) && return true
    end
    return false
end

function hasioeps(T::WFST)
    for arcs ∈ values(T.states), arc ∈ arcs
        if isone(ilabel(arc)) && isone(olabel(arc))
            return true
        end
    end
    return false
end


function iswfsa(T::WFST) 
    for arcs ∈ values(T.states), arc ∈ arcs
        if ilabel(arc) ≠ olabel(arc)
            return false
        end
    end
    return true
end

# access
@inline startsof(fsa::WFST) = fsa.starts
@inline finalsof(fsa::WFST) = fsa.finals
@inline statesof(fsa::WFST) = fsa.states

function ilabelsof(T::WFST{N, I, O, W}, keepeps::Bool=false) where {N, I, O, W}
    isyms = Set{I}()
    for arcs ∈ values(T.states)
        for arc ∈ arcs
            push!(isyms, ilabel(arc))
        end
    end
    !keepeps && setdiff!(isyms, [one(I)])
    return isyms
end


function olabelsof(T::WFST{N, I, O, W}, keepeps::Bool=false) where {N, I, O, W}
    osyms = Set{O}()
    for arcs ∈ values(T.states)
        for arc ∈ arcs
            push!(osyms, olabel(arc))
        end
    end
    !keepeps && setdiff!(osyms, [one(O)])
    return osyms
end


function iolabelsof(T::WFST{N, I, O, W}, keepeps::Bool=false) where {N, I, O, W}
    isyms = ilabelsof(T, keepeps)
    osyms = olabelsof(T, keepeps)
    return isyms, osyms
end


# numbers
@inline nstates(T::WFST) = length(T.states)
@inline nstarts(T::WFST) = length(T.starts)
@inline nfinals(T::WFST) = length(T.finals)
function narcs(T::WFST)
    n = 0
    for arcs ∈ values(T.states)
        n += length(arcs)
    end
    return n
end


"""
    avgoutdegrees(T::WFST)::Float64

Return the average out-degrees of `T`
"""
function avgoutdegrees(T::WFST)
    return narcs(T) / nstates(T)
end


"""
    length(T::WFST) -> nstates_plus_narcs :: Int
The sum of the number of states and arcs
"""
Base.length(T::WFST) = nstates(T) + narcs(T)


"""
    size(fst::WFST{N}) -> (nstates, narcs)
Number of state and the number of arcs
"""
Base.size(T::WFST) = (nstates(T), narcs(T))


"""
    size(fst::WFST{N}, s::N)
Number of arcs of state `s`
"""
Base.size(T::WFST{N}, s::N) where N = length(T.states[s])


function neps(T::WFST)
    c = 0
    for arcs ∈ values(T.states), arc ∈ arcs
        if isone(ilabel(arc)) || isone(olabel(arc))
            c += 1
        end
    end
    return c
end


function nieps(T::WFST)
    c = 0
    for arcs ∈ values(T.states), arc ∈ arcs
        if isone(ilabel(arc))
            c += 1
        end
    end
    return c
end

function noeps(T::WFST)
    c = 0
    for arcs ∈ values(T.states), arc ∈ arcs
        if isone(olabel(arc))
            c += 1
        end
    end
    return c
end


function nioeps(T::WFST)
    c = 0
    for arcs ∈ values(T.states), arc ∈ arcs
        if isone(ilabel(arc)) && isone(olabel(arc))
            c += 1
        end
    end
    return c
end


# only Weight Semiring type convert
function Base.convert(::Type{WFST{N,I,O,W}}, T::WFST{N,I,O,V}) where {N,I,O,W,V}
    R = WFST{N,I,O,W}()
    Q = statesof(R)
    for (start, v) ∈ startsof(T) addstart(R, start, convert(W, v)) end
    for (final, v) ∈ finalsof(T) addfinal(R, final, convert(W, v)) end
    for (q, arcs) ∈ statesof(T)
        edges = Vector{Arc{N,I,O,W}}(undef, length(arcs))
        for (k, arc) ∈ enumerate(arcs)
            n = next(arc)
            i = ilabel(arc)
            o = olabel(arc)
            v = weight(arc)
            edges[k] = Arc(n, i, o, convert(W, v))
        end
        Q[q] = edges
    end
    return R
end


# only Input label Semiring type convert
function Base.convert(::Type{WFST{N,I,O,W}}, T::WFST{N,Iₛ,O,W}) where {N,I,O,W,Iₛ}
    R = WFST{N,I,O,W}()
    Q = statesof(R)
    for (start, v) ∈ startsof(T) addstart(R, start, v) end
    for (final, v) ∈ finalsof(T) addfinal(R, final, v) end
    for (q, arcs) ∈ statesof(T)
        edges = Vector{Arc{N,I,O,W}}(undef, length(arcs))
        for (k, arc) ∈ enumerate(arcs)
            n = next(arc)
            i = ilabel(arc)
            o = olabel(arc)
            v = weight(arc)
            edges[k] = Arc(n, convert(I,i), o, v)
        end
        Q[q] = edges
    end
    return R
end


# only Output label Semiring type convert
function Base.convert(::Type{WFST{N,I,O,W}}, T::WFST{N,I,Oₛ,W}) where {N,I,O,W,Oₛ}
    R = WFST{N,I,O,W}()
    Q = statesof(R)
    for (start, v) ∈ startsof(T) addstart(R, start, v) end
    for (final, v) ∈ finalsof(T) addfinal(R, final, v) end
    for (q, arcs) ∈ statesof(T)
        edges = Vector{Arc{N,I,O,W}}(undef, length(arcs))
        for (k, arc) ∈ enumerate(arcs)
            n = next(arc)
            i = ilabel(arc)
            o = olabel(arc)
            v = weight(arc)
            edges[k] = Arc(n, i, convert(O,o), v)
        end
        Q[q] = edges
    end
    return R
end


# I/O/W Semiring type converts together
function Base.convert(::Type{WFST{N,I,O,W}}, T::WFST{N,Iₛ,Oₛ,V}) where {N,I,O,W, Iₛ,Oₛ,V}
    R = WFST{N,I,O,W}()
    Q = statesof(R)
    for (start, v) ∈ startsof(T) addstart(R, start, convert(W, v)) end
    for (final, v) ∈ finalsof(T) addfinal(R, final, convert(W, v)) end
    for (q, arcs) ∈ statesof(T)
        edges = Vector{Arc{N,I,O,W}}(undef, length(arcs))
        for (k, arc) ∈ enumerate(arcs)
            n = next(arc)
            i = ilabel(arc)
            o = olabel(arc)
            v = weight(arc)
            edges[k] = Arc(n, convert(I,i), convert(O,o), convert(W, v))
        end
        Q[q] = edges
    end
    return R
end



"""
    occursin(inputs::Vector{Union{I,O}}, T::WFST{N,I,O,W}, getlable::Function = ilabel) where {N,I,O,W}
Return whether a **continuous** path of `T` contains inputs. The `getlable` is used to extract the arc labels.
# Example
```julia
let
    using Test

    # contains dirty phrases
    G = WFST()
    addpath(G, "0 FUCK/0.5 1 You/0.3 2")
    addpath(G, "0 Hello/0.1 1 Asshole/0.3 2")
    addstart(G, 0)
    addfinal(G, 2, 0.7)

    # the forbidden phrase
    T = WFST()
    addpath(T, "0 FUCK 1 You 2")
    addstart(T, 0)
    addfinal(T, 0)
    addfinal(T, 2)

    # erase the forbidden phrase
    D = connect(G-T)

    @test occursin(["Hello", "You"], D)
    @test occursin(["Hello", "Asshole"], D)
    @test !occursin(["FUCK", "You"], D)
end
```
"""
function Base.occursin(inputs::Vector{Union{I,O}}, T::WFST{N,I,O,W}, getlable::Function = ilabel) where {N,I,O,W}
    isempty(inputs) && return true
    L = length(inputs)
    E = statesof(T)
    frontier = Set{Tuple{N,Int}}() # use tuple (state, num_of_continuous_matched) to
    visited  = Set{Tuple{N,Int}}() # maintain how many inputs have been matched continuously
    for start ∈ keys(startsof(T))
        push!(frontier, (start, 0))
        push!(visited, (start, 0))
    end
    while !isempty(frontier)
        tmp = Set{Tuple{N,Int}}()
        for (q, c) ∈ frontier
            c == L && return true
            for e ∈ E[q]
                qc = (next(e), isequal(getlable(e), inputs[c+1]) ? c + 1 : 0)
                if qc ∉ visited
                    push!(visited, qc)
                    push!(tmp, qc)
                end
            end
        end
        frontier = tmp
    end
    return false
end


"""
    contains(inputs::Vector{Union{I,O}}, T::WFST{N,I,O,W}, getlable::Function = ilabel) where {N,I,O,W}
Return whether a path of `T` contains inputs continuous or discontinuously. The `getlable` is used to extract the arc labels. 
# Example
```julia
let
    using Test

    KWS = ckws()
    @test contains(KWS, ["o", "f"], ilabel)
    @test contains(["o", "f"], swapio(KWS), olabel)
    @test contains(KWS, ["s", "h", "o", "r", "t"], ilabel)
    @test contains(KWS, ["s",      "o", "r", "t"], ilabel)
end
```
"""
function Base.contains(T::WFST{N,I,O,W}, inputs::Vector{Union{I,O}}, getlable::Function = ilabel) where {N,I,O,W}
    isempty(inputs) && return true
    L = length(inputs)
    E = statesof(T)
    frontier = Set{Tuple{N, Int}}()  # use tuple (state, pos), pos is the position going to match of inputs
    visited  = Set{Tuple{N, Int}}()  # pos = 1 means looking for inputs[1]，pos = m+1 means all matched
    for start ∈ keys(startsof(T))
        push!(frontier, (start, 1))
        push!(visited, (start, 1))
    end
    while !isempty(frontier)
        tmp = Set{Tuple{N, Int}}()
        for (q, c) ∈ frontier
            c > L && return true
            for e ∈ E[q]
                if isequal(inputs[c], getlable(e))
                    c += 1
                end
                qc = (next(e), c)
                if qc ∉ visited
                    push!(visited, qc)
                    push!(tmp, qc)
                end
            end
        end
        frontier = tmp
    end
    return false
end

