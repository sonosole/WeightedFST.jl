"""
    mermaid(T::WFST{N,IL,OL,W}; 
            rankdir::String="LR",
            keepone ::Bool=true,
            keepsame::Bool=true,
            digits::Int=2) where {N,IL,OL,W}

Convert a WFST into mermaid flow graph string code, which could 
be embedded in Markdown file.

# Keyword Arguments
`rankdir` :
+ `"LR"` is left to right layout → \n
+ `"RL"` is right to left layout ← \n
+ `"TB"` is top to down layout ↓ \n
+ `"BT"` is down to top layout ↑ \n
`keepsame` : if `false`, then only show one symbol on arc when i o labels are the same.\n
`digits` : number of digits kept for the weights afer decimal point, e.g. if digits=2, then 3.141 would be shown as 3.14.

# Example Output
```mermaid
graph TB
 style 0 fill:#F5F5F5,stroke:#8A2BE2,stroke-width:2px
   0([0/0.2ᵧ]) -- "a:X/0.5ᵧ" --> 1([1])
   0([0/0.2ᵧ]) -- "a:Y/1.2ᵧ" --> 2([2])
 style 4 fill:#F5F5F5,stroke:#CD3333,stroke-width:2px
 style 5 fill:#F5F5F5,stroke:#CD3333,stroke-width:2px
 style 6 fill:#F5F5F5,stroke:#CD3333,stroke-width:2px
 style 2 fill:#F5F5F5,stroke:#000000
   2([2]) -- "b:ε/1.0ᵧ" --> 6([6])
   2([2]) -- "d:Z/0.0ᵧ" --> 6([6])
   2([2]) -- "d:ε/0.0ᵧ" --> 6([6])
   2([2]) -- "b:ε/0.0ᵧ" --> 7([7])
 style 7 fill:#F5F5F5,stroke:#000000
   7([7]) -- "f:ε/0.0ᵧ" --> 8([8])
 style 8 fill:#F5F5F5,stroke:#CD3333,stroke-width:2px
 style 1 fill:#F5F5F5,stroke:#000000
   1([1]) -- "b:ε/0.0ᵧ" --> 4([4])
   1([1]) -- "c:Z/0.0ᵧ" --> 5([5])
%%{init:{'flowchart':{'curve':'basis'}}}%%
```

# Show WFST inside Pluto notebook
```julia
begin
    using Kroki
    float_ = linearwfsa("f l o a t")
    if_ = linearwfsa("i f")
    int_ = linearwfsa("i n t")
    else_ = linearwfsa("e l s e")
    end_ = linearwfsa("e n d")
    T = float_ + if_ + int_ + else_ + end_
    M = rmambiguity(T)
    Diagram(:mermaid, mermaid(M))
end
```
"""
function mermaid(T::WFST{N,IL,OL,W}; 
                 rankdir::String="LR",
                 keepone ::Bool=true,
                 keepsame::Bool=true,
                 digits::Int=2) where {N,IL,OL,W}
    I = startsof(T)
    F = finalsof(T)
    body = "graph $rankdir\n"

    # dealing with arcs leaving src
    for (src, arcs) ∈ statesof(T)
        # handle starts and finals
        bestart = isstart(T, src)
        befinal = isfinal(T, src)
        label   = one(String)
        ID = string(src)
        body *= " style $(ID) "
        if bestart && befinal
            wi = round(I[src]; digits)
            wf = round(F[src]; digits)
            vi = ifelse(isone(wi) && !keepone, "" , "$wi")
            vf = ifelse(isone(wf) && !keepone, "" , "$wf")
            label *= "$ID/$vi,$vf"
            body *= "fill:#F5F5F5,stroke:#FF7F00,stroke-width:4px\n" # 255 165 0, orange1
        elseif bestart
            w = trunc(I[src]; digits)
            v = ifelse(isone(w) && !keepone, "" , "/$w")
            label *= "$ID$v"
            body *= "fill:#F5F5F5,stroke:#8A2BE2,stroke-width:2px\n" # 232 232 232, gray91
        elseif befinal
            w = trunc(F[src]; digits)
            v = ifelse(isone(w) && !keepone, "" , "/$w")
            label *= "$ID$v"
            body *= "fill:#F5F5F5,stroke:#CD3333,stroke-width:2px\n" # 105 105 105, grey41
        else
            label *= "$ID"
            body *= "fill:#F5F5F5,stroke:#000000\n"
        end

        for arc ∈ arcs
            dst = string(next(arc))
            i = ilabel(arc)
            o = olabel(arc)
            w = weight(arc)
            w = trunc(w; digits)
            is = ifelse(isone(i), "ε", string(i))
            os = ifelse(isone(o), "ε", string(o))
            ws = ifelse(isone(w) && !keepone, "" , "$w")
            e = ifelse(is==os && !keepsame, "$is$ws", "$is:$os/$ws")
            body *= "   $ID([$label]) -- \"$e\" --> $dst([$dst])\n"
        end
    end
    return body * "%%{init:{'flowchart':{'curve':'basis'}}}%%\n"
end


"""
    printmermaid(T::WFST; kws...)
Print Mermaid formated strings
"""
printmermaid = ComposedFunction(print, mermaid)

