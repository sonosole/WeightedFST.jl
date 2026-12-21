"""
    intersect(T₁::WFST{N₁, L, L}, T₂::WFST{N₂, L, L}; isfsa::Bool=true) -> T :: WFST{{N₁,N₂}, L, L}
Compose two WFSAs. You can alse use `T₁ ∩ T₂` in short if `isfsa` is `true`
"""
function Base.intersect(T₁::WFST{N₁, L, L}, T₂::WFST{N₂, L, L}; isfsa::Bool=true) where {N₁, N₂, L}
    isfsa && return compose(T₁, T₂)
    return compose(ooproj(T₁), iiproj(T₂))
end
