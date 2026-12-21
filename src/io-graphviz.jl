SUB = Dict{Char, String}(
    '0'=>"₀",
    '1'=>"₁",
    '2'=>"₂",
    '3'=>"₃",
    '4'=>"₄",
    '5'=>"₅",
    '6'=>"₆",
    '7'=>"₇",
    '8'=>"₈",
    '9'=>"₉"
);


"""
    subdigits(n::Int)::String
    
Convert the decimal number to lower right corner digits in the form of string

# Example
    julia> "X" * subdigits(321)
    "X₃₂₁"
"""
function subdigits(n::Integer)
    s = ""
    for c ∈ string(n)
        s *= SUB[c]
    end
    return s
end



function tupletxt(etc::T) where T <:Tuple
    t = "("
    n = length(etc)
    for e ∈ etc[1:n-1]
        t *= "$e,"
    end;t *= "$(etc[n]))"
    return t
end

@inline ᵖ(state::Char) = !isone(state) ? state : 'ε'
@inline ᵖ(state::String) = !isone(state) ? state : "ε"
@inline ᵖ(state::Int) = "$state"
@inline ᵖ(state::Tuple) = tupletxt(state)
@inline ᵖ(state::Vector{Int}) = "$state"

# for showing input ϵ-normalization 😅
@inline function ᵖ(state::Tuple{Int,String})
    i, s = state
    return isone(s) ? "($i,ϵ)" : "($i,$s)"
end

# for showing synchronization 😅
@inline function ᵖ(state::Tuple{Int,String,String})
    k, i, o = state
    i = !isone(i) ? i : "ϵ"
    o = !isone(o) ? o : "ϵ"
    return "($k,$i,$o)"
end


function ᵖ(state::Vector{T}) where T <:Tuple
    s = "["
    n = length(state)
    for e ∈ state[1:n-1]
        s *= "$(tupletxt(e)),"
    end;s *= "$(tupletxt(state[n]))]"
    return s
end


"""
    tryround(x::T; digits::Int) -> y::T

Try to excute `round(x; digits)`, if `round` is not 
defined for type `T` then just return `x` itself back.
"""
function tryround(x::T; digits::Int) where T
    try
        return round(x; digits)
    catch
        # warning is too annoying 😅
    end
    return x
end


@inline function digraph(rankdir::String, bgcolor::String, label::String, splines::String)
    """
        digraph
        {
            //ordering = out;
            layout   = dot;
            splines  = $splines;
            rankdir  = $rankdir;
            ranksep  = 0.5;
            nodesep  = 0.3;
            bgcolor  = \"$bgcolor\";
            label    = \"$label\";\n
        """
end


function subgraph_or_digraph(head::String,
                             rankdir::String,
                             bgcolor::String,
                             boxcolor::String,
                             label::String,
                             splines::String,
                             offset::Int)
    body = if isequal(head, "subgraph")
        """
            subgraph cluster_$offset 
            {
            label    = \"$label\";
            pencolor = \"$boxcolor\";\n
        """
    else isequal(head, "digraph")
        """
        digraph
        {
            //ordering = out;
            layout   = dot;
            splines  = $splines;
            rankdir  = $rankdir;
            ranksep  = 0.5;
            nodesep  = 0.3;
            bgcolor  = \"$bgcolor\";
            label    = \"$label\";\n
        """
    end
    return body
end



function node2arcs(T::WFST{N},
                   src::N,
                   bias::String,
                   digits::Int,
                   keepone::Bool,
                   keepsame::Bool,
                   startcolor::String,
                   finalcolor::String) where N
    # handle starts and finals
    bestart = isstart(T, src)
    befinal = isfinal(T, src)
    psrc = ᵖ(src)
    ID   = psrc * "$bias"
    body = "    \"$ID\" "
    if bestart && befinal
        I = startsof(T)
        F = finalsof(T)
        wi = tryround(I[src]; digits)
        wf = tryround(F[src]; digits)
        body *= if !isone(wi) || !isone(wf)
            "[style=filled,fillcolor=orangered,shape=doublecircle, penwidth=2.5, label=\"$psrc/$wi,$wf\"];\n"
        else # wi & wf are all one, then don't show weights
            "[style=filled,fillcolor=orangered,shape=doublecircle, penwidth=2.5, label=\"$psrc\"];\n"
        end
    elseif bestart
        I = startsof(T)
        w = tryround(I[src]; digits)
        v = ifelse(isone(w) && !keepone, "" , "/$w")
        body *= "[style=filled,fillcolor=$startcolor,shape=circle, penwidth=2.5, label=\"$psrc$v\"];\n"
    elseif befinal
        F = finalsof(T)
        w = tryround(F[src]; digits)
        v = ifelse(isone(w) && !keepone, "" , "/$w")
        body *= "[style=filled,fillcolor=$finalcolor,shape=doublecircle, label=\"$psrc$v\"];\n"
    else
        if length(psrc) < 20
            body *= "[shape=circle, label=\"$psrc\"];\n"
        else
            body *= "[shape=box; style=rounded; label=\"$psrc\"];\n"
        end
    end

    for arc ∈ T[src]
        dst = ᵖ(next(arc)) * "$bias"
        i = ilabel(arc)
        o = olabel(arc)
        w = tryround(weight(arc); digits)
        is = ifelse(isone(i), "ε", i)
        os = ifelse(isone(o), "ε", o)
        ws = ifelse(isone(w) && !keepone, "" , "/$w")
        e  = ifelse(is==os && !keepsame, "$is$ws", "$is:$os$ws")
        body *= "    \t\"$ID\" -> \"$dst\" [label=\"$e\"];\n"
    end
    return body, ID
end


"""
    dot(wfst::WFST;
        label::String="WFST",
        keepone::Bool=true,
        keepsame::Bool=true,
        digits::Int=2,
        bgcolor::String="white",
        boxcolor::String="transparent",
        startcolor::String="gold",
        finalcolor::String="pink",
        edgefont::String="Georgia",
        nodefont::String="Georgia",
        splines::String="spline") -> dotstr::String

Convert a WFST into dot format string

# Arguments
`rankdir`:
+ `"LR"` is left to right layout → \n
+ `"RL"` is right to left layout ← \n
+ `"TB"` is top to down layout ↓ \n
+ `"BT"` is down to top layout ↑ \n
`label`: label for this graph\n
`keepone`: ignore unit semiring when `false`\n
`keepsame` : if `false`, then only show one symbol on arc when i o labels are the same.\n
`digits`: number of digits to keep for semiring numbers, default 2\n
`bgcolor`: background color\n
`boxcolor`: set box color, only valid if use `subgraph`\n
`startcolor`: color of start states\n
`finalcolor`: color of final states\n
`edgefont`: font of edge, like Arial/Georgia/微软雅黑/宋体/楷体/仿宋/Aldhabi etc \n
`nodefont`: font of node, see `edgefont`, just use the one you like \n
`splines`: edge shape, four options spline/polyline/line/ortho

# Online visualization with Graphviz
there are some websides providing free online preview service:
+ `https://edotor.net/` (highly recommended)
+ `https://dreampuf.github.io/GraphvizOnline/` (normal)
+ `https://obren.io/tools/graphviz/` (normal)
+ `https://www.devtoolsdaily.com/graphviz/`  (enhanced coloring with AI)
+ `http://magjac.com/graphviz-visual-editor/` (interactive and editable)
+ `https://sketchviz.com/new` (sketch style)

# Show WFST inside Pluto notebook or terminal
```julia
begin
    using ShowDOT
    float_ = linearwfsa("f l o a t")
    if_ = linearwfsa("i f")
    int_ = linearwfsa("i n t")
    else_ = linearwfsa("e l s e")
    end_ = linearwfsa("e n d")
    T = float_ + if_ + int_ + else_ + end_
    M = rmambiguity(T)
    autoshow(dot(M))
end
```
"""
function dot(T::WFST{N,IL,OL,W};
             rankdir::String="LR",
             head::String="digraph", # internal use only
             label::String="",
             keepone::Bool=true,
             keepsame::Bool=true,
             offset::Int=0,
             digits::Int=2,
             bgcolor::String="white",
             boxcolor::String="transparent",
             startcolor::String="gold",
             finalcolor::String="pink",
             edgefont::String="Georgia",
             nodefont::String="Georgia",
             splines::String="spline") where {N,IL,OL,W}
    body  = subgraph_or_digraph(head, rankdir, bgcolor, boxcolor, label, splines, offset)
    body *= "    edge [arrowsize=0.7, fontname=\"$edgefont\"]\n"
    body *= "    node [color=black, fontname=\"$nodefont\"]\n"
    bias  = iszero(offset) ? "" : subdigits(offset) # use subscript number to distinguish subgraphs
    # dealing with arcs leaving src
    for src ∈ keys(statesof(T))
        src2arcs, ID = node2arcs(T,src,bias,digits,keepone,keepsame,startcolor,finalcolor)
        body *= src2arcs 
    end
    if isequal(head, "subgraph")
        return body * "    }\n\n"
    end
    return body * "}\n"
end


"""
    savedot(filepath::String, wfst::WFST; kws...)

Convert `wfst` into dot format string and save it in file `filepath`

# Key Word Arguments
`rankdir`:
+ `"LR"` is left to right layout → \n
+ `"RL"` is right to left layout ← \n
+ `"TB"` is top to down layout ↓ \n
+ `"BT"` is down to top layout ↑ \n
`label`: label for this graph\n
`keepone`: ignore unit semiring when `false`\n
`keepsame`: if `false`, then only show one symbol on arc when i o labels are the same.\n
`digits`: number of digits to keep for semiring numbers, default 2\n
`bgcolor`: background color\n
`boxcolor`: set box color, only valid if use `subgraph`\n
`startcolor`: color of start states\n
`finalcolor`: color of final states\n
`edgefont`: font of edge, like Arial/Georgia/微软雅黑/宋体/楷体/仿宋/Aldhabi etc \n
`nodefont`: font of node, see `edgefont`, just use the one you like \n
`splines`: edge shape, four options spline/polyline/line/ortho
"""
function savedot(filepath::String, wfst::WFST; kws...)
    body = dot(wfst; kws...)
    open(filepath, "w") do io
        write(io, body)
    end
    return nothing
end


"""
    dots(wfsts::Vector{<:WFST};
         labels::Vector{String}=["" for _ in 1:length(wfsts)],
         label::String="",
         rankdir::String="LR",
         keepsame::Bool=true,
         keepone::Bool=true,
         edgefont::String="Georgia",
         nodefont::String="Georgia",
         startcolor::String="gold",
         finalcolor::String="pink",
         boxcolor::String="transparent",
         bgcolor::String="white",
         splines::String="spline",
         digits::Int=2) -> dotstr::String

Convert several WFSTs into dot format string

# Arguments
`labels`: title for each subgraph\n
`label`: title for graph\n
`rankdir`:
+ `"LR"` is left to right layout → \n
+ `"RL"` is right to left layout ← \n
+ `"TB"` is top to down layout ↓ \n
+ `"BT"` is down to top layout ↑ \n
`keepsame`: if `false`, then only show one symbol on arc when i o labels are the same.\n
`keepone`: ignore unit semiring when `false`\n
`edgefont`: font of edge, like Arial/Georgia/微软雅黑/宋体/楷体/仿宋/Aldhabi etc \n
`nodefont`: font of node, see `edgefont`, just use the one you like \n
`startcolor`: color of start states\n
`finalcolor`: color of final states\n
`boxcolor`: set box color\n
`bgcolor`: background color\n
`splines`: edge shape, four options spline/polyline/line/ortho\n
`digits`: number of digits to keep for semiring numbers, default 2\n
!!! note
    We can NOT control each subgraph's direction independently. `direction` only controls global orientation.
"""
function dots(wfsts::Vector{<:WFST};
              labels::Vector{String}=["" for _ in 1:length(wfsts)],
              label::String="",
              rankdir::String="LR",
              keepsame::Bool=true,
              keepone::Bool=true,
              edgefont::String="Georgia",
              nodefont::String="Georgia",
              startcolor::String="gold",
              finalcolor::String="pink",
              boxcolor::String="transparent",
              bgcolor::String="white",
              splines::String="spline",
              digits::Int=2)
    @assert length(wfsts)==length(labels) "counts of labels and WFSTs are NOT matched"
    body = digraph(rankdir, bgcolor, label, splines)
    
    IterRange = if isequal(rankdir, "LR") || isequal(rankdir, "RL")
        length(wfsts) : -1 : 1
    else
        1 : +1 : length(wfsts)
    end

    for i ∈ IterRange
        body *= dot(wfsts[i],
                    rankdir=rankdir,
                    head="subgraph",
                    label=labels[i],
                    offset=i-1,
                    keepsame=keepsame,
                    keepone=keepone,
                    edgefont=edgefont,
                    nodefont=nodefont,
                    startcolor=startcolor,
                    finalcolor=finalcolor,
                    boxcolor=boxcolor,
                    bgcolor=bgcolor,
                    digits=digits)
    end
    return body * "}\n"
end


"""
    savedots(filepath::String, wfsts::Vector{<:WFST}; kws...)

Convert multiple WFSTs into dot format language string and save it in file `filepath`.

# Arguments
`labels`: title for each WFST\n
`label`: title for graph\n
`rankdir`:
+ `"LR"` is left to right layout → \n
+ `"RL"` is right to left layout ← \n
+ `"TB"` is top to down layout ↓ \n
+ `"BT"` is down to top layout ↑ \n
`keepsame`: if `false`, then only show one symbol on arc when i o labels are the same.\n
`keepone`: ignore unit semiring when `false`\n
`edgefont`: font of edge, like Arial/Georgia/微软雅黑/宋体/楷体/仿宋/Aldhabi etc \n
`nodefont`: font of node, see `edgefont`, just use the one you like \n
`startcolor`: color of start states\n
`finalcolor`: color of final states\n
`boxcolor`: set box color\n
`bgcolor`: background color\n
`splines`: edge shape, four options spline/polyline/line/ortho\n
`digits`: number of digits to keep for semiring numbers, default 2\n
!!! note
    We can NOT control each subgraph's direction independently. `direction` only controls global orientation.
"""
function savedots(filepath::String, wfsts::Vector{<:WFST}; kws...)
    body = dots(wfsts; kws...)
    open(filepath, "w") do io
        write(io, body)
    end
    return nothing
end



"""
    leveldot(T::WFST;
             rankdir::String="LR",
             label::String="",
             keepone::Bool=true,
             keepsame::Bool=true,
             digits::Int=2,
             bgcolor::String="white",
             boxcolor::String="transparent",
             startcolor::String="gold",
             finalcolor::String="pink",
             edgefont::String="Georgia",
             nodefont::String="Georgia") -> dotstr::String

Convert an **acyclic** WFST into dot format string, nodes 
of the same topological level are aligned. 

# Arguments
`rankdir`:
+ `"LR"` is left to right layout → \n
+ `"RL"` is right to left layout ← \n
+ `"TB"` is top to down layout ↓ \n
+ `"BT"` is down to top layout ↑ \n
`label`: title for the WFST\n
`keepone`: ignore unit semiring when `false`\n
`keepsame`: if `false`, then only show one symbol on arc when i o labels are the same.\n
`digits`: number of digits to keep for semiring numbers, default 2\n
`bgcolor`: background color\n
`boxcolor`: set box color, only valid if use `subgraph`\n
`startcolor`: color of start states\n
`finalcolor`: color of final states\n
`edgefont`: font of edge, like Arial/Georgia/微软雅黑/宋体/楷体/仿宋/Aldhabi etc \n
`nodefont`: font of node, see `edgefont`, just use the one you like \n
`splines`: edge shape, four options spline/polyline/line/ortho\n
"""
function leveldot(T::WFST{N,IL,OL,W};
                  rankdir::String="LR",
                  head::String="digraph",
                  label::String="",
                  keepone::Bool=true,
                  keepsame::Bool=true,
                  offset::Int=0,
                  digits::Int=2,
                  bgcolor::String="white",
                  boxcolor::String="transparent",
                  startcolor::String="gold",
                  finalcolor::String="pink",
                  edgefont::String="Georgia",
                  nodefont::String="Georgia",
                  splines::String="spline") where {N,IL,OL,W}
    body  = subgraph_or_digraph(head, rankdir, bgcolor, boxcolor, label, splines, offset)
    body *= "    edge [arrowsize=0.7, fontname=\"$edgefont\"]\n"
    body *= "    node [color=black, fontname=\"$nodefont\"]\n"
    bias  = iszero(offset) ? "" : subdigits(offset)
    # dealing with arcs leaving src
    for srcvec ∈ levelsort(T)
        ranked = "\t{rank=\"same\""
        for src ∈ srcvec
            src2arcs, ID = node2arcs(T,src,bias,digits,keepone,keepsame,startcolor,finalcolor)
            body *= src2arcs
            ranked *= "; \"$ID\""
        end
        ranked *= "}\n"
        body *= ranked
    end

    return body * "}\n"
end


"""
    saveleveldot(filepath::String, T::WFST; kws...)

Save an **acyclic** WFST into dot format string in dot file `filepath`, 
nodes of the same topological level are aligned. 

# Arguments
`rankdir`:
+ `"LR"` is left to right layout → \n
+ `"RL"` is right to left layout ← \n
+ `"TB"` is top to down layout ↓ \n
+ `"BT"` is down to top layout ↑ \n
`label`: title for the WFST\n
`keepone`: ignore unit semiring when `false`\n
`keepsame`: if `false`, then only show one symbol on arc when i o labels are the same.\n
`digits`: number of digits to keep for semiring numbers, default 2\n
`bgcolor`: background color\n
`boxcolor`: set box color, only valid if use `subgraph`\n
`startcolor`: color of start states\n
`finalcolor`: color of final states\n
`edgefont`: font of edge, like Arial/Georgia/微软雅黑/宋体/楷体/仿宋/Aldhabi etc \n
`nodefont`: font of node, see `edgefont`, just use the one you like \n
`splines`: edge shape, four options spline/polyline/line/ortho\n
"""
function saveleveldot(filepath::String, T::WFST; kws...)
    body = leveldot(T; kws...)
    open(filepath, "w") do io
        write(io, body)
    end
    return nothing
end


"""
    linedot(T::WFST; 
            rankdir::String="LR",
            head::String="digraph",
            label::String="",
            keepone::Bool=true,
            keepsame::Bool=true,
            offset::Int=0,
            digits::Int=2,
            bgcolor::String="white",
            boxcolor::String="transparent",
            edgefont::String="Georgia",
            nodefont::String="Georgia") -> dotstr::String

Convert a WFST into dot format string. All states are placed in one line.

# Arguments
`rankdir`:
+ `"LR"` is left to right layout → \n
+ `"RL"` is right to left layout ← \n
+ `"TB"` is top to down layout ↓ \n
+ `"BT"` is down to top layout ↑ \n
`label`: title for the WFST\n
`keepone`: ignore unit semiring when `false`\n
`keepsame`: if `false`, then only show one symbol on arc when i o labels are the same.\n
`digits`: number of digits to keep for semiring numbers, default 2\n
`bgcolor`: background color\n
`boxcolor`: set box color, only valid if use `subgraph`\n
`startcolor`: color of start states\n
`finalcolor`: color of final states\n
`edgefont`: font of edge, like Arial/Georgia/微软雅黑/宋体/楷体/仿宋/Aldhabi etc \n
`nodefont`: font of node, see `edgefont`, just use the one you like \n
`splines`: edge shape, four options spline/polyline/line/ortho\n
"""
function linedot(T::WFST{N,IL,OL,W}; 
                 rankdir::String="TB",
                 head::String="digraph",
                 label::String="",
                 keepone::Bool=true,
                 keepsame::Bool=true,
                 offset::Int=0,
                 digits::Int=2,
                 bgcolor::String="white",
                 boxcolor::String="transparent",
                 startcolor::String="gold",
                 finalcolor::String="pink",
                 edgefont::String="Georgia",
                 nodefont::String="Georgia",
                 splines::String="spline") where {N,IL,OL,W}
    body  = subgraph_or_digraph(head, rankdir, bgcolor, boxcolor, label, splines, offset)
    body *= "    edge [arrowsize=0.7, fontname=\"$edgefont\"]\n"
    body *= "    node [color=black, fontname=\"$nodefont\"]\n"
    bias  = iszero(offset) ? "" : subdigits(offset)
    # dealing with arcs leaving src
    ranked = "\t{rank=\"same\""
    for src ∈ keys(statesof(T))
        src2arcs, ID = node2arcs(T,src,bias,digits,keepone,keepsame,startcolor,finalcolor)
        body *= src2arcs
        ranked *= "; \"$ID\"" 
    end
    ranked *= "}\n"
    body *= ranked
    return body * "}\n"
end


"""
    savelinedot(filepath::String, T::WFST; kws...)

Save a WFST into dot format file `filepath`. All states are placed in one line.

# Arguments
`rankdir`:
+ `"LR"` is left to right layout → \n
+ `"RL"` is right to left layout ← \n
+ `"TB"` is top to down layout ↓ (recommended for linedot)\n
+ `"BT"` is down to top layout ↑ \n
`label`: title for the WFST\n
`keepone`: ignore unit semiring when `false`\n
`keepsame`: if `false`, then only show one symbol on arc when i o labels are the same.\n
`digits`: number of digits to keep for semiring numbers, default 2\n
`bgcolor`: background color\n
`boxcolor`: set box color, only valid if use `subgraph`\n
`startcolor`: color of start states\n
`finalcolor`: color of final states\n
`edgefont`: font of edge, like Arial/Georgia/微软雅黑/宋体/楷体/仿宋/Aldhabi etc \n
`nodefont`: font of node, see `edgefont`, just use the one you like \n
`splines`: edge shape, four options spline/polyline/line/ortho\n
"""
function savelinedot(filepath::String, T::WFST; kws...)
    body = linedot(T; kws...)
    open(filepath, "w") do io
        write(io, body)
    end
    return nothing
end


"""
    depthdot(T::WFST,
             direction::String="fwd";
             rankdir::String="LR",
             label::String="",
             keepone ::Bool=true,
             keepsame::Bool=true,
             digits::Int=2,
             bgcolor::String="white",
             boxcolor::String="transparent",
             startcolor::String="gold",
             finalcolor::String="pink",
             edgefont::String="Georgia",
             nodefont::String="Georgia") -> dotstr::String

Convert a WFST into dot format string. All states are placed according to its depth 
from initial state (if `direction`="fwd") or final state (if `direction`="bwd").

# Arguments
`rankdir`:
+ `"LR"` is left to right layout → \n
+ `"RL"` is right to left layout ← \n
+ `"TB"` is top to down layout ↓ \n
+ `"BT"` is down to top layout ↑ \n
`label`: title for the WFST\n
`keepone`: ignore unit semiring when `false`\n
`keepsame`: if `false`, then only show one symbol on arc when i o labels are the same.\n
`digits`: number of digits to keep for semiring numbers, default 2\n
`bgcolor`: background color\n
`boxcolor`: set box color, only valid if use `subgraph`\n
`startcolor`: color of start states\n
`finalcolor`: color of final states\n
`edgefont`: font of edge, like Arial/Georgia/微软雅黑/宋体/楷体/仿宋/Aldhabi etc \n
`nodefont`: font of node, see `edgefont`, just use the one you like \n
`splines`: edge shape, four options spline/polyline/line/ortho\n
"""
function depthdot(T::WFST{N,IL,OL,W},
                  direction::String="fwd";
                  rankdir::String="LR",
                  head::String="digraph",
                  label::String="",
                  keepone ::Bool=true,
                  keepsame::Bool=true,
                  offset::Int=0,
                  digits::Int=2,
                  bgcolor::String="white",
                  boxcolor::String="transparent",
                  startcolor::String="gold",
                  finalcolor::String="pink",
                  edgefont::String="Georgia",
                  nodefont::String="Georgia",
                  splines::String="spline") where {N,IL,OL,W}
    body  = subgraph_or_digraph(head, rankdir, bgcolor, boxcolor, label, splines, offset)
    body *= "    edge [arrowsize=0.7, fontname=\"$edgefont\"]\n"
    body *= "    node [color=black, fontname=\"$nodefont\"]\n"
    bias  = iszero(offset) ? "" : subdigits(offset)

    depth2states, maxdepth = depthvecs(T, direction)
    depthiter = if isequal(direction, "fwd")
        (0 : +1 : maxdepth)
    else
        (maxdepth : -1 : 0)
    end

    # dealing with arcs leaving src
    for depth ∈ depthiter
        srcvec =  depth2states[depth]
        ranked = "\t{rank=\"same\""
        for src ∈ srcvec
            src2arcs, ID = node2arcs(T,src,bias,digits,keepone,keepsame,startcolor,finalcolor)
            body *= src2arcs
            ranked *= "; \"$ID\""
        end
        ranked *= "}\n"
        body *= ranked
    end
    return body * "}\n"
end


"""
    savedepthdot(filepath::String, T::WFST, direction::String="fwd"; kws...)

Save a WFST into dot format file `filepath`. All states are placed according to its depth 
from initial state (if `direction`="fwd") or final state (if `direction`="bwd").

# Arguments
`rankdir`:
+ `"LR"` is left to right layout → \n
+ `"RL"` is right to left layout ← \n
+ `"TB"` is top to down layout ↓ \n
+ `"BT"` is down to top layout ↑ \n
`label`: title for the WFST\n
`keepone`: ignore unit semiring when `false`\n
`keepsame`: if `false`, then only show one symbol on arc when i o labels are the same.\n
`digits`: number of digits to keep for semiring numbers, default 2\n
`bgcolor`: background color\n
`boxcolor`: set box color, only valid if use `subgraph`\n
`startcolor`: color of start states\n
`finalcolor`: color of final states\n
`edgefont`: font of edge, like Arial/Georgia/微软雅黑/宋体/楷体/仿宋/Aldhabi etc \n
`nodefont`: font of node, see `edgefont`, just use the one you like \n
`splines`: edge shape, four options spline/polyline/line/ortho\n
"""
function savedepthdot(filepath::String, T::WFST, direction::String="fwd"; kws...)
    body = depthdot(T, direction; kws...)
    open(filepath, "w") do io
        write(io, body)
    end
    return nothing
end


"""
    printdot(T::WFST; kws...)
Print Dot formated strings
"""
printdot = ComposedFunction(print, dot)


"""
    printdots(wfsts::Vector{<:WFST}; kws...)
Print Dot formated strings
"""
printdots = ComposedFunction(print, dots)


"""
    printleveldot(T::WFST; kws...)
Print Dot formated strings
"""
printleveldot = ComposedFunction(print, leveldot)


"""
    printdepthdot(T::WFST; kws...)
Print Dot formated strings
"""
printdepthdot = ComposedFunction(print, depthdot)

