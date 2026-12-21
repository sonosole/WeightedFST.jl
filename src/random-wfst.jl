"""
    randwfst(Σ::Set{I},
             Δ::Set{O},
              ::Type{W};
              wrange=0.0 : 1e-2 : 1.0,
              outdegrees::Int=3,
              NI::Int=1,
              NF::Int=1,
              NS::Int=20) where{I,O,W} -> T::WFST{Int, I, O, W}

Generate a rand WFST object. `T` probably has many unsuccessful paths 😂
+ `Σ` is input symbol set
+ `Δ` is output symbol set
+ `W` is the semiring type
+ `wrange` is the sampling range of weights
+ `outdegrees` is the average out degrees of each node
+ `NI` is the number of inital states
+ `NF` is the number of final states
+ `NS` is the number of states
"""
function randwfst(Σ::Set{I},
                  Δ::Set{O},
                   ::Type{W};
                   wrange::StepRangeLen=0.0 : 1e-2 : 1.0,
                   NI::Int=1,
                   NF::Int=1,
                   NS::Int=20,
                   outdegrees::Int=3) where{I,O,W}
    T = WFST{Int, I, O, W}()
    IDS = 0 : NS-1
    WTS = W.(wrange)
    for start ∈ rand(IDS, NI) addstart(T, start, rand(WTS)) end
    for final ∈ rand(IDS, NF) addfinal(T, final, rand(WTS)) end
    for q ∈ IDS
        for n ∈ rand(IDS, rand(1:outdegrees))
            i = rand(Σ)
            o = rand(Δ)
            w = rand(WTS)
            addarc(T, q, n, i, o, w)
        end
    end
    return T
end



"""
    treewfst(Σ::Set{I},
             Δ::Set{O},
              ::Type{W};
        wrange::StepRangeLen=0.0 : 1e-2 : 1.0,
            NS::Int=20) where{I,O,W} -> T::WFST{Int, I, O, W}

Generate tree like WFST randomly.
+ `Σ` is input symbol set
+ `Δ` is output symbol set
+ `W` is the semiring type
+ `wrange` is the sampling range of weights
+ `NS` is the number of states
# Example
                     ┌───●
              ┌───●──┼───●
        ┌──●──┤      └───●   ┌───●
     ●──┤     └───●  ┌───●   │   ┌───●
        └───●────────●───────┼───┼───●
            └───●    └───●   │   └───●
                             └───●
"""
function treewfst(Σ::Set{I},
                  Δ::Set{O},
                   ::Type{W};
             wrange::StepRangeLen=0.0 : 1e-2 : 1.0,
                 NS::Int=20) where{I,O,W}
    T = WFST{Int, I, O, W}()
    V = W.(wrange)
    addstart(T, 0, rand(V))
    AddedStates = Set{Int}([0])
    MaybeFinals = Set{Int}()

    dst = 1
    while NS > dst
        src = rand(AddedStates)
        i = rand(Σ)
        o = rand(Δ)
        w = rand(V)
        addarc(T, src, dst, i, o, w)
        setdiff!(MaybeFinals, src) # src becomes non leaf
        push!(MaybeFinals, dst)    # dst is new leaf node
        push!(AddedStates, dst)
        dst += 1
    end
    for f ∈ MaybeFinals
        addfinal(T, f, rand(V))
    end
    return T
end


