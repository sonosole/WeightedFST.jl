"""
    maxid(T::WFST)

Return the maximum index of states of `T`.
"""
function maxid(T::WFST{N,I,O,W}) where {N,I,O,W}
    MAX = typemin(N)
    for k ∈ keys(statesof(T))
        (MAX < k) && (MAX = k)
    end
    return MAX
end


function maxid(T::WFST{Tuple{Int,Int},I,O,W}) where {I,O,W}
    MAX = typemin(Int)
    for (k,j) ∈ keys(statesof(T))
        (MAX < k) && (MAX = k)
        (MAX < j) && (MAX = j)
    end
    return MAX
end


function maxid(T::WFST{Vector{Tuple{N,W}},I,O,W}) where {N,I,O,W}
    MAX = typemin(N)
    for state ∈ keys(statesof(T)), (k,v) ∈ state
        (MAX < k) && (MAX = k)
    end
    return MAX
end


function maxid(T::WFST{Vector{Tuple{N,O,W}},I,O,W}) where {N,I,O,W}
    MAX = typemin(N)
    for state ∈ keys(statesof(T)), (k,o,v) ∈ state
        (MAX < k) && (MAX = k)
    end
    return MAX
end


function maxid(T::WFST{N,I,O,W}) where {N <: Tuple, I,O,W}
    MAX = typemin(Int)
    for tuplestate ∈ keys(statesof(T))
        k = first(tuplestate) 
        (MAX < k) && (MAX = k)
    end
    return MAX
end


"""
    uniqueid(T::WFST{N}) where N -> id::N

Return a unique `id` different from any state in `T`.
If `N <: Integer` then return a negative integer, 
otherwise return `maxid(T) + 1`.
"""
function uniqueid(T::WFST{N}) where N
    Q = keys(statesof(T))
    if N <: Integer
        l = one(N)
        i = - l
        while i ∈ Q
            i -= l
        end
        return i
    end
    m = maxid(T)
    return m + one(m)
end 


"""
    onestart!(T::WFST) -> T

Make `T` having **only** one initial state.

# Example
```julia
T = WFST()
addarc(T, "0 3 A:A/1")
addarc(T, "1 3 B:B/2")
addarc(T, "2 3 C:C/3")
addstart(T, 0, 2.0)
addstart(T, 1, 3.0)
addstart(T, 2, 4.0)
addfinal(T, 3)

Q = onestart!(deepcopy(T))
```
"""
function onestart!(T::WFST{N,I,O,W}) where {N,I,O,W}
    if nstarts(T) == 1
        return T
    end
    newstart = uniqueid(T)
    for (oldstart, v) ∈ startsof(T)
        addarc(T, newstart, oldstart, one(I), one(O), v)
        rmstart(T, oldstart)
    end
    addstart(T, newstart)
    return T
end


function onestart!(T::WFST{Vector{Tuple{N,W}},I,I,W}) where {N,I,W}
    if nstarts(T) == 1
        return T
    end
    newstart = [(uniqueid(T), one(W))]
    for (oldstart, v) ∈ startsof(T)
        addarc(T, newstart, oldstart, one(I), one(O), v)
        rmstart(T, oldstart)
    end
    addstart(T, newstart)
    return T
end


function onestart!(T::WFST{Vector{Tuple{N,O,W}},I,O,W}) where {N,I,O,W}
    if nstarts(T) == 1
        return T
    end
    newstart = [(uniqueid(T), one(O), one(W))]
    for (oldstart, v) ∈ startsof(T)
        addarc(T, newstart, oldstart, one(I), one(O), v)
        rmstart(T, oldstart)
    end
    addstart(T, newstart)
    return T
end




"""
    onefinal!(T::WFST) -> T

Make `T` having **only** one final state.

# Example
```julia
T = WFST()
addarc(T, "0 1 A/1")
addarc(T, "0 2 B/2")
addarc(T, "0 3 C/3")
addstart(T, 0)
addfinal(T, 1, 2.0)
addfinal(T, 2, 3.0)
addfinal(T, 3, 4.0)

Q = onefinal!(deepcopy(T))
```
"""
function onefinal!(T::WFST{N,I,O,W}) where {N,I,O,W}
    if nfinals(T) == 1
        return T
    end
    newfinal = uniqueid(T)
    for (oldfinal, v) ∈ finalsof(T)
        addarc(T, oldfinal, newfinal, one(I), one(O), v)
        rmfinal(T, oldfinal)
    end
    addfinal(T, newfinal)
    return T
end


function onefinal!(T::WFST{Vector{Tuple{N,W}},I,I,W}) where {N,I,W}
    if nfinals(T) == 1
        return T
    end
    newfinal = [(uniqueid(T), one(W))]
    for (oldfinal, v) ∈ finalsof(T)
        addarc(T, oldfinal, newfinal, one(I), one(O), v)
        rmfinal(T, oldfinal)
    end
    addfinal(T, newfinal)
    return T
end


function onefinal!(T::WFST{Vector{Tuple{N,O,W}},I,O,W}) where {N,I,O,W}
    if nfinals(T) == 1
        return T
    end
    newfinal = [(uniqueid(T), one(O), one(W))]
    for (oldfinal, v) ∈ finalsof(T)
        addarc(T, oldfinal, newfinal, one(I), one(O), v)
        rmfinal(T, oldfinal)
    end
    addfinal(T, newfinal)
    return T
end


