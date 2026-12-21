# TODO: when write big files, maybe should write by need,
# not to generate all strings at once then write 
"""
    to3ATTfiles(T::WFST{N,I,O,W};
                fstfile::String,
                isymsfile::String,
                osymsfile::String,
                eps::String="<eps>") where {N,I,O,W}

Convert `T` into 3 AT&T WeightedFST format files with paths and names specified by 
`fstfile`, `isymsfile` and `osymsfile`. `eps` is specified for epsilion 
label which is the empty string indeed.
"""
function to3ATTfiles(T::WFST{N,I,O,W}; 
                     fstfile::String,
                     isymsfile::String,
                     osymsfile::String,
                     eps::String="<eps>") where {N,I,O,W}
    T, isyms, osyms = to3ATTstrs(T, eps)
    open(fstfile, "w") do io
        write(io, T)
    end
    open(isymsfile, "w") do io
        write(io, isyms)
    end
    open(osymsfile, "w") do io
        write(io, osyms)
    end
    return nothing
end



"""
    to3ATTstrs(T::WFST{N,I,O,W}, eps::String="<eps>") where {N,I,O,W} -> (fst, isyms, osyms)::Tuple{String,String,String}
Convert `T` into three AT&T WeightedFST format strings. 
# AT&T WeightedFST `fst`
+ initial state must be first line
+ arc format: src dst ilabel olabel [weight]
+ final state format: state [weight]
+ unspecified weights default to 0.0 (for the library-default Weight type)
let's see an example\n
    0 1 a x .5
    0 1 b y 1.5
    1 2 c z 2.5
    2 3.5
# AT&T WeightedFST `isyms` and `osyms`
We must provide the mapping from symbols to non-negative integers explicitly with a symbol table like:\n
    <eps> 0
    a 1
    b 2
    c 3
The zero label ID is reserved for the epsilon label.
"""
function to3ATTstrs(T::WFST{N,I,O,W}, eps::String="<eps>") where {N,I,O,W}
    if !(N <: Integer)
        T = reorder(T)
    end

    if isequal(eps, "")
        @info """
        the epsilion symbol can't be empty, 
        now it's set to \"<eps>\" instead.
        """
    end

    ϵ = isequal(eps, "") ? "<eps>" : eps
    T = onestart!(T)
    S = startsof(T)
    F = finalsof(T)
    Q = statesof(T)

    # ╭──────────────────── write fst fileIO ────────────────────
    fstIO = IOBuffer()
    # write start state's arcs
    for start ∈ keys(S), arc ∈ Q[start]
        i, o, w, dst = iown(arc)
        i = !isone(i) ? i : ϵ
        o = !isone(o) ? o : ϵ
        write(fstIO, "$start $dst $i $o $w\n")
    end
    # write non start and non finals states and its arcs
    for (src, arcs) ∈ Q
        haskey(S, src) && continue # has been written
        for arc ∈ arcs
            i, o, w, dst = iown(arc)
            i = !isone(i) ? i : ϵ
            o = !isone(o) ? o : ϵ
            write(fstIO, "$src $dst $i $o $w\n")
        end
    end
    # write finals states and its weights
    for (final, w) ∈ F
        write(fstIO, "$final $w\n")
    end

    # ╭──────────────────── write isyms fileIO ────────────────────
    isymsIO = IOBuffer()
    write(isymsIO, "$eps 0\n")
    for (i, sym) ∈ enumerate(ilabelsof(T, false))
        write(isymsIO, "$sym $i\n")
    end

    # ╭──────────────────── write osyms fileIO ────────────────────
    osymsIO = IOBuffer()
    write(osymsIO, "$eps 0\n")
    for (i, sym) ∈ enumerate(olabelsof(T, false))
        write(osymsIO, "$sym $i\n")
    end

    return String(take!(fstIO)),
           String(take!(isymsIO)),
           String(take!(osymsIO))
end



@inline function epsorsym(sym::String, eps::String)
    return !isequal(sym, eps) ? sym : one(String)
end

function readATT(file::String, ::Type{W}; eps::String="<eps>", dlm::String="\t") where W
    !isfile(file) && error("$file is not a file")
    T = WFST{Int, String, String, W}()
    for line ∈ eachline(file)
        items = split(line, dlm, limit=5)
        nitems = length(items)
        if isequal(nitems, 5)
            # src───i:o/w───►dst
            src = parse(Int64, items[1])
            dst = parse(Int64, items[2])
            i = epsorsym(string(items[3]), eps)
            o = epsorsym(string(items[4]), eps)
            w = parse(Float64, items[5])
            addarc(T, src, dst, i, o, w)
        elseif isequal(nitems, 4)
            # src───i:o/1───►dst
            src = parse(Int64, items[1])
            dst = parse(Int64, items[2])
            i = epsorsym(string(items[3]), eps)
            o = epsorsym(string(items[4]), eps)
            addarc(T, src, dst, i, o, one(W))
        elseif isequal(nitems, 3)
            # src───i:i/1───►dst
            src = parse(Int64, items[1])
            dst = parse(Int64, items[2])
            i = epsorsym(string(items[3]), eps)
            addarc(T, src, dst, i, i, one(W))
        elseif isequal(nitems, 2)
            # A final state with w.
            final = parse(Int64, items[1])
            w = parse(Float64, items[2])
            addfinal(T, final, w)
        elseif isequal(nitems, 1)
            # A final state without w.
            final = parse(Int64, items[1])
            addfinal(T, final, one(W))
        else
            error("⚠ Invalid line length")
        end
    end
    addstart(T, 0, one(W))
    return T
end

