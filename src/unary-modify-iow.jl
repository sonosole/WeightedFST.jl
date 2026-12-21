"""
    fweight(f::Function, T::WFST) -> T
Change all weights w in `T` into `f`(w)

# Example
```julia
julia> am = amfst(3,1)
WFST{Float32}
 ● starts
   0/1.0
 ● finals
   1/1.0
 ⤷ transitions
   0→1 x₁:s₁/0.34
   0→1 x₁:s₂/0.29
   0→1 x₁:s₃/0.36

julia> fweight(x -> -log(x), am)
WFST{Float32}
 ● starts
   0/-0.0
 ● finals
   1/-0.0
 ⤷ transitions
   0→1 x₁:s₁/1.0788096
   0→1 x₁:s₂/1.2378744
   0→1 x₁:s₃/1.0216511
```
"""
function fweight(f::Function, T::WFST)
    I = startsof(T)
    F = finalsof(T)
    for (q, x) ∈ I I[q] = f(x) end
    for (q, x) ∈ F F[q] = f(x) end
    for arcs ∈ values(statesof(T)), e ∈ arcs
        e.w = f(e.w)
    end
    return T
end


"""
    folabel(f::Function, T::WFST) -> T
Change all output labels o in `T` into `f`(o)

# Example
```julia
julia> am = amfst(2,1)
WFST{Float32}
 ● starts
   0/1.0
 ● finals
   1/1.0
 ⤷ transitions
   0→1 x₁:s₁/0.94
   0→1 x₁:s₂/0.05

julia> folabel(uppercase, am)
WFST{Float32}
 ● starts
   0/1.0
 ● finals
   1/1.0
 ⤷ transitions
   0→1 x₁:S₁/0.94
   0→1 x₁:S₂/0.05
```
"""
function folabel(f::Function, T::WFST)
    for arcs ∈ values(statesof(T)), e ∈ arcs
        e.o = f(e.o)
    end
    return T
end


"""
    filabel(f::Function, T::WFST) -> T
Change all input labels i in `T` into `f`(i)

# Example
```julia
julia> am = amfst(2,1)
WFST{Float32}
 ● starts
   0/1.0
 ● finals
   1/1.0
 ⤷ transitions
   0→1 x₁:s₁/0.65
   0→1 x₁:s₂/0.34

julia> filabel(uppercase, am)
WFST{Float32}
 ● starts
   0/1.0
 ● finals
   1/1.0
 ⤷ transitions
   0→1 X₁:s₁/0.65
   0→1 X₁:s₂/0.34
```
"""
function filabel(f::Function, T::WFST)
    for arcs ∈ values(statesof(T)), e ∈ arcs
        e.i = f(e.i)
    end
    return T
end

