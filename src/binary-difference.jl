"""
    -(A::WFST{N,I,O,W}, 
      B::WFST{N,I,O,W}) where {N,I,O,W} -> C::WFST{N,I,O,W}

Compute `C = A - B` by `A ∩ B̄`, where `B̄` is the complement set of `B`. So `C` accpets all symbol 
sequences that do not belong to `B` but belong to `A`. 

!!! note 
    Input `B` must be deterministic, unweighted, ε-free DFA.
    + Weighted WFST cannot be complemented uniquely, because semirings have no natural “Inverse/subtraction” operations
    + Nondeterministic automata produces incorrect complement language. For example a symbol sequence is accpeted by one path while rejected by another, so it makes logical error. 
    + If `B` has ε transitions, then a symbol sequence can be inserted by any number of ε, so it's not easy to judge if it belongs to `B`.

# Engineering Application
Filter out black list. Let `A` be the legal word sequences WFST and `B` be the blacklisted 
DFA (the set of forbidden swear words precompiled to determined unweighted DFA). Then `A-B`
equals to all legal and none-swear-words sentences.
"""
function Base.:-(A::WFST{N,I,O,W}, 
                 B::WFST{N,I,O,W}) where {N,I,O,W}
    B̄ = complement(B, ilabelsof(A))
    return A ∩ B̄
end


"""
    difference(A::WFST{N,I,O,W}, 
               B::WFST{N,I,O,W}) where {N,I,O,W}

Compute `A - B` by `A ∩ B̄`, where `B̄` is the complement set of `B`.

!!! note 
    Input `B` must be deterministic, unweighted, ε-free DFA.
    + Weighted WFST cannot be complemented uniquely, because semirings have no natural “Inverse/subtraction” operations
    + Nondeterministic automata produces incorrect complement language. For example a symbol sequence is accpeted by one path while rejected by another, so it makes logical error. 
    + If `B` has ε transitions, then a symbol sequence can be inserted by any number of ε, so it's not easy to judge if it belongs to `B`.

# Engineering Application
Filter out black list. Let `A` be the legal word sequences WFST and `B` be the blacklisted 
DFA (the set of forbidden swear words precompiled to determined unweighted DFA). Then `A-B`
equals to all legal and none-swear-words sentences.
"""
function difference(A::WFST{N,I,O,W}, 
                    B::WFST{N,I,O,W}) where {N,I,O,W}
    B̄ = complement(B, ilabelsof(A))
    return A ∩ B̄
end


"""
    difference!(A::WFST{N,I,O,W}, 
                B::WFST{N,I,O,W}) where {N,I,O,W}

Compute `A - B` by `A ∩ B̄`, where `B̄` is the complement set of `B`. `B` is in-place changed to `B̄`

!!! note 
    Input `B` must be deterministic, unweighted, ε-free DFA.
    + Weighted WFST cannot be complemented uniquely, because semirings have no natural “Inverse/subtraction” operations
    + Nondeterministic automata produces incorrect complement language. For example a symbol sequence is accpeted by one path while rejected by another, so it makes logical error. 
    + If `B` has ε transitions, then a symbol sequence can be inserted by any number of ε, so it's not easy to judge if it belongs to `B`.

# Engineering Application
Filter out black list. Let `A` be the legal word sequences WFST and `B` be the blacklisted 
DFA (the set of forbidden swear words precompiled to determined unweighted DFA). Then `A-B`
equals to all legal and none-swear-words sentences.
"""
function difference!(A::WFST{N,I,O,W}, 
                     B::WFST{N,I,O,W}) where {N,I,O,W}
    B̄ = complement!(B, ilabelsof(A))
    return A ∩ B̄
end

