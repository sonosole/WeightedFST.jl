"""
    complement!(B::WFST{N,I,O,W}, Aᵢ::Set{I}=Set{I}()) where {N <:Integer,I,O,W}

Construct the complement automaton of a **deterministic/unweighted/ε-free** DFA `B` in-place. 
It's required preprocessing step for WFST difference operation `A - B = A ∩ B̄`. The symbols 
of `A` is usually provided as `Aᵢ` to make a full symbol set.

!!! note 
    Input `B` must be deterministic, unweighted, ε-free DFA.
    + Weighted WFST cannot be complemented uniquely, because semirings have no natural “Inverse/subtraction” operations
    + Nondeterministic automata produces incorrect complement language. For example a symbol sequence is accpeted by one path while rejected by another, so it makes logical error. 
    + If `B` has ε transitions, then a symbol sequence can be inserted by any number of ε, so it's not easy to judge if it belongs to `B`.

# Algorithm Steps
One DFA is defined as 
B = (Σᴮ, Qᴮ, δᴮ, q₀ᴮ, Fᴮ), and
A = (Σᴬ, Qᴬ, δᴬ, q₀ᴬ, Fᴬ), ignore the superscripts ᴬ and ᴮ, we define
+ `Q` is the state set of automaton
+ `δ` is the transition function Q×Σ→Q 
+ `Σ ⊆ Q` is the input symbol of automaton
+ `F ⊆ Q` is the final states of automaton
+ `q₀∈ Q` is the only start state of automaton

Similarly let B̄ = (Σ, Q, δ, q₀, F)

## Pseudocode of Main Part
```julia
Q = Qᴮ ∪ {💔}                # ◅ Extend state space
Σ = Σᴮ ∪ Σᴬ                  # ◅ Complete symbols set
for s ∈ Σ 
│    δ(💔, s) = 💔           # ◅ Sink's self-loops
└─
for q ∈ Qᴮ, s ∈ Σ 
│   if δᴮ(q, s) ∈ Qᴮ 
│   │   δ(q, s) = δᴮ(q, s)   # ◅ Copy all original transitions of B
│   else:
│   │   δ(q, s) = 💔         # ◅ δᴮ(q, s) is undefined in B
│   └─
└─
for q ∈ {Qᴮ - Fᴮ}              
│   setfinal(B̄, q)           # ◅ Flip final states set to get F
└─
setstart(B̄, q₀ᴮ)             # ◅ Initial state q₀ᴮ unchanged for B̄, i.e. q₀ = q₀ᴮ
setfinal(B̄, 💔)              # ◅ Set died state 💔 as final state for B̄
```
"""
function complement!(B::WFST{N,I,O,W}, Aᵢ::Set{I}=Set{I}()) where {N <:Integer,I,O,W}
    # 🌵 mark as old finals ◎
    oldfinals = Vector{N}()
    for f ∈ keys(finalsof(B))
        push!(oldfinals, f)
    end

    # 💀 add died state as final
    died = -1
    addfinal(B, died)

    # ⟳ add self loop arc for every ilabel
    Bᵢ = ilabelsof(B)
    Σᵢ = union(Bᵢ, Aᵢ)
    for i ∈ Σᵢ
        addarc(B, died, died, i, i)
    end

    # link each state's all missing ilabels to died state
    for q ∈ keys(statesof(B))
        qarcs = B[q]
        for i ∈ Σᵢ - ilabelsof(qarcs)
            addarc(B, q, died, i, i)
        end
        addfinal(B, q) # for efficiency don't check isfinal
    end

    # 🌵 remove old finals ✗
    for f ∈ oldfinals
        rmfinal(B, f)
    end
    return B
end


"""
    complement(B::WFST{N,I,O,W}, Aᵢ::Set{I}=Set{I}()) where {N <:Integer,I,O,W}
Lazy version of `complement!` to construct `A - B`, see details in `complement!`
"""
function complement(B::WFST{N,I,O,W}, Aᵢ::Set{I}=Set{I}()) where {N <:Integer,I,O,W}
    return complement!(deepcopy(B), Aᵢ)
end

