"""
    linearwfsa(text::String; dlm::String=" ", wtype::DataType=Float64)

Return a linear **WFSA** by the labels in `text`, like

    Ⓢ ──t₁/1──►○──t₂/1──►○─···─►○──tₙ₋₁/1──►○──tₙ/1──►Ⓔ

where tᵢ ∈ `text`, i = 1...n

# Example
```julia
julia> linearwfsa("hello world")
WFST{Float64}
 ● starts
   0/1.0
 ● finals
   2/1.0
 ⤷ transitions
   0→1 hello:hello/1.0
   1→2 world:world/1.0
```
"""
function linearwfsa(text::String; dlm::String=" ", wtype::DataType=Float64)
    A = WFST{Int, String, String, wtype}()
    t = string.(split(text, dlm))
    for (i, x) ∈ enumerate(t)
        addarc(A, i-1, i, x, x)
    end
    addstart(A, 0)
    addfinal(A, length(t))
    return A
end


"""
    lines2wfsa(src::String; wtype::DataType=Float64)

Return a **WFSA** described in each line of `src`, where `src` could 
be a file in txt format or a mutiple line string. The returned WFSA 
is like \n
    〇──I/1──►○──have/1──►○──many/1──►○──dreams/1──►◉
    ├───How/1──►○──are/1──►○──you─►○──doing/1──►◉
    ╰───Can/1──►○──AI/1──►○──dream─►○──digital/1──►○──sheep/1──►◉
# Example with File
Suppose we have a txt file with context:\n
    ni hao
    hi there
then we have the example 
```julia
julia> lines2wfsa("/path/to/dict.txt")
WFST{Float64}
 ● starts
   0/1.0
 ● finals
   4/1.0
   2/1.0
 ⤷ transitions
   0→1 ni:ni/1.0
   1→2 hao:hao/1.0
   0→3 hi:hi/1.0
   3→4 there:there/1.0
```
# Example with Mutiple Line string
```julia
julia> lines2wfsa(\"""
              ni hao
              hi there
              how are you
              \""")
WFST{Float64}
 ● starts
   0/1.0
 ● finals
   4/1.0
   7/1.0
   2/1.0
 ⤷ transitions
   0→1 ni:ni/1.0
   0→3 hi:hi/1.0
   0→5 how:how/1.0
   5→6 are:are/1.0
   6→7 you:you/1.0
   3→4 there:there/1.0
   1→2 hao:hao/1.0
```
"""
function lines2wfsa(src::String; wtype::DataType=Float64)
    T = WFST{Int, String, String, wtype}()
    b = 0
    for line ∈ (isfile(src) ? eachline(src) : eachline(IOBuffer(src)))
        words = string.(split(line, " "))
        count = length(words)

        addarc(T, 0, b+1, first(words), first(words))
        for i = 2 : count
            j = i + b
            addarc(T, j-1, j, words[i], words[i])
        end
        b += count
        addfinal(T, b)
    end
    addstart(T, 0)
    return T
end


"""
    dictwfst(text; wtype::DataType=Float64)

Create a WFST for a dict of one word, where `wtype` is the data type of WFST's weight. 
The returned WFSA is like `〇──it:it/1──►○──t:ϵ/1──►◉`
# Example
```julia
julia> dictwfst("it ih t")
WFST{Float64}
 ● starts
   0/1.0
 ● finals
   2/1.0
 ⤷ transitions
   0→1 ih:it/1.0
   1→2 t:ϵ/1.0
```
"""
function dictwfst(text::String; wtype::DataType=Float64)
    wordspells = string.(split(text, " "))
    n = length(wordspells)
    word = wordspells[1]
    spells = wordspells[2:n]
    nspells = n - 1

    T = WFST{Int, String, String, wtype}()
    ε = ""
    
    addarc(T, 0, 1, first(spells), word)
    for i = 2:nspells
        addarc(T, i-1, i, spells[i], ε)
    end

    addstart(T, 0)
    addfinal(T, nspells)
    return T
end


"""
    dictswfst(src::String; wtype::DataType=Float64)

Create a dict WFST from `src` recording mutiple words and corresponding pronunciations. where 
`src` could be a file in txt format or a mutiple line string. The returned WFSA is like\n
    〇──it:it/1──►○──t:ϵ/1──►◉
    ╰───s:stop/1──►○──t:ϵ/1──►○──aa:ϵ/1─►○──p:ϵ/1──►◉

# Example with File
suppose we have a dict `txtfile` with:\n
    it ih t
    stop s t aa p
then we have the example code snippet 

```julia
julia> dictswfst("./dict.txt")
WFST{Float64}
 ● starts
   0/1.0
 ● finals
   6/1.0
   2/1.0
 ⤷ transitions
   0→1 ih:it/1.0
   1→2 t:ϵ/1.0
   0→3 s:stop/1.0
   3→4 t:ϵ/1.0
   4→5 aa:ϵ/1.0
   5→6 p:ϵ/1.0
```

# Example with Mutiple Line string
```julia
julia> dictswfst(\"""
                 it ih t
                 stop s t aa p
                 \""")
WFST{Float64}
 ● starts
   0/1.0
 ● finals
   6/1.0
   2/1.0
 ⤷ transitions
   0→1 ih:it/1.0
   1→2 t:ϵ/1.0
   0→3 s:stop/1.0
   3→4 t:ϵ/1.0
   4→5 aa:ϵ/1.0
   5→6 p:ϵ/1.0
```
"""
function dictswfst(src::String; wtype::DataType=Float64)
    T = WFST{Int, String, String, wtype}()
    ε = ""
    b = 0
    for line ∈ (isfile(src) ? eachline(src) : eachline(IOBuffer(src)))
        wordspells = string.(split(line, " "))
        n = length(wordspells)
        word = wordspells[1]
        spells = wordspells[2:n]
        nspells = n - 1

        addarc(T, 0, b+1, first(spells), word)
        for i = 2:nspells
            j = i + b
            addarc(T, j-1, j, spells[i], ε)
        end

        b += nspells
        addfinal(T, b)
    end
    addstart(T, 0)
    return T
end

