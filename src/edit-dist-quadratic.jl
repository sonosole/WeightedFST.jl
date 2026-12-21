"""
    linear0fsa(symsrc::String; dlm::String=" ")

Make a linear wfsa that has zero weights of semiring `wtype`\n
    symsrc = [s₁,s₂, … ,sₙ]
    for i ∈ 1:n
        make (i-1) ── sᵢ : sᵢ / 0 ──► (i)
"""
function linear0fsa(symsrc::String; dlm::String=" ", wtype::DataType)
    A = WFST{Int, String, String, wtype}()
    S = string.(split(symsrc, dlm, keepempty=false))
    N = length(S)
    for (i, x) ∈ enumerate(S)
        addarc(A, i-1, i, x, x, wtype(0))
    end
    addstart(A, 0, wtype(0))
    addfinal(A, N, wtype(0))
    return A
end


"""
    linear0fsa(symsrc::Vector{L}; wtype::DataType) where L

Make a linear wfsa that has zero weights of semiring `wtype`\n
    symsrc = [s₁,s₂, … ,sₙ]
    for i ∈ 1:n
        make (i-1) ── sᵢ : sᵢ / 0 ──► (i)
"""
function linear0fsa(symsrc::Vector{L}; wtype::DataType) where L
    A = WFST{Int, L, L, wtype}()
    N = length(symsrc)
    for (i, x) ∈ enumerate(symsrc)
        addarc(A, i-1, i, x, x, wtype(0))
    end
    addstart(A, 0, wtype(0))
    addfinal(A, N, wtype(0))
    return A
end


"""
    quadeditwfst(S::Set{L}; wtype::DataType) where L
A plain edit WFST with arcs:

    0──a:a/0──►0  # 0 cost
    0──a:ε/1──►0  # 1 deletion cost
    0──ϵ:a/1──►0  # 1 insertion cost
    0──a:b/1──►0  # 1 substitution cost

    0──b:b/1──►0  # 0 cost
    0──b:ε/1──►0  # 1 deletion
    0──ϵ:b/1──►0  # 1 insertion
    0──b:a/1──►0  # 1 substitution
    ...

∀ a,b ∈ S s.t. a ≠ b, so basically it has **quadratic** space complexity.
"""
function quadeditwfst(symbolset::Set{L}; wtype::DataType) where L
    ε = one(L)
    E = WFST{Int, L, L, wtype}()
    for a ∈ symbolset
        addarc(E, 0, 0, a, a, wtype(0)) # 0 cost
        addarc(E, 0, 0, a, ε, wtype(1)) # 1 deletion cost
        addarc(E, 0, 0, ε, a, wtype(1)) # 1 insertion cost
        for b ∈ symbolset
            if !isequal(a, b)
                addarc(E, 0, 0, a, b, wtype(1)) # 1 substitution cost
            end
        end
    end
    addstart(E, 0, wtype(0))
    addfinal(E, 0, wtype(0))
    return E
end


"""
    quadedops(src::Vector{L}, 
              dst::Vector{L}, 
               ε₁::L, 
               ε₂::L;
            wtype::DataType) -> op::WFST{Int, L, L, Int}

Return `op::WFST{Int, L, L, Int}`, where `op` records 
all the possible alignments to edit `src` into `dst`.

!!! note
    + `ε₁` ∉ {`src`, `dst`} to make a distinguish
    + `ε₂` ∉ {`src`, `dst`} to make a distinguish
    + `ε₁` ≠ `ε₂`, they are all unique emptys
"""
function quadedops(srcobj::Vector{L}, dstobj::Vector{L}, ε₁::L, ε₂::L; wtype::DataType) where L
    src = linear0fsa(srcobj; wtype)
    dst = linear0fsa(dstobj; wtype)
    srcsyms = ilabelsof(src)
    dstsyms = olabelsof(dst)
    T = quadeditwfst(union(srcsyms, dstsyms); wtype) # with epsilons
    Φ = EpsMatcher(ε₁, ε₂, wtype)
    srcT = compose(src, T, Φ)
    return compose(srcT, dst, Φ)
end


"""
    quadedops(src2dst::Pair{String,String}, 
                   ε₁::String="ε₁", 
                   ε₂::String="ε₂"; 
                  dlm::String=" ", 
                wtype::DataType)

Return `op::WFST{Int, String, String, Int}` where `op` records 
all the possible alignments to edit `src` into `dst`.

!!! note
    + `ε₁` ∉ {`src`, `dst`} to make a distinguish
    + `ε₂` ∉ {`src`, `dst`} to make a distinguish
    + `ε₁` ≠ `ε₂`, they are all unique emptys
"""
function quadedops(src2dst::Pair{String,String}, ε₁::String="ε₁", ε₂::String="ε₂"; dlm::String=" ", wtype::DataType)
    srcobj, dstobj = src2dst
    src = string.(split(srcobj, dlm, keepempty=false))
    dst = string.(split(dstobj, dlm, keepempty=false))
    return quadedops(src, dst, ε₁, ε₂; wtype)
end


"""
    quadedops(src::String, 
              dst::String, 
               ε₁::String="ε₁", 
               ε₂::String="ε₂"; 
              dlm::String=" ", 
            wtype::DataType)

Return `op::WFST{Int, String, String, Int}` where `op` records 
all the possible alignments to edit `src` into `dst`.

!!! note
    + `ε₁` ∉ {`src`, `dst`} to make a distinguish
    + `ε₂` ∉ {`src`, `dst`} to make a distinguish
    + `ε₁` ≠ `ε₂`, they are all unique emptys
"""
function quadedops(srcobj::String, dstobj::String, ε₁::String="ε₁", ε₂::String="ε₂"; dlm::String=" ", wtype::DataType)
    src = string.(split(srcobj, dlm, keepempty=false))
    dst = string.(split(dstobj, dlm, keepempty=false))
    return quadedops(src, dst, ε₁, ε₂; wtype)
end


function quadedops2(src2dst::Pair{String,String}; dlm::String=" ", wtype::DataType)
    srcobj, dstobj = src2dst
    src = linear0fsa(srcobj; dlm, wtype)
    dst = linear0fsa(dstobj; dlm, wtype)
    srcsyms = ilabelsof(src)
    dstsyms = olabelsof(dst)
    T = quadeditwfst(union(srcsyms, dstsyms); wtype)
    srcT = matchcompose(src, T)
    return matchcompose(srcT, dst)
end

function quadedops3(src2dst::Pair{String,String}; dlm::String=" ", wtype::DataType)
    srcobj, dstobj = src2dst
    src = linear0fsa(srcobj; dlm, wtype)
    dst = linear0fsa(dstobj; dlm, wtype)
    srcsyms = ilabelsof(src)
    dstsyms = olabelsof(dst)
    T = quadeditwfst(union(srcsyms, dstsyms); wtype)
    srcT = matchcompose3way(src, T)
    return matchcompose3way(srcT, dst)
end


