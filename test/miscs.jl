@testset "convert" begin
    KWS = ckws()
    @test isstart(KWS, 61)
    @test isfinal(KWS, 30)
    @test haseps(KWS)
    @test hasoeps(KWS)
    @test !hasieps(KWS)
    @test !hasioeps(KWS)
    @test !iswfsa(KWS)
    @test nstarts(KWS)==1
    @test nfinals(KWS)==10
    @test narcs(KWS)==43
    @test neps(KWS) == nieps(KWS) + noeps(KWS)
    @test nioeps(KWS) ≤ nieps(KWS) + noeps(KWS)
    @test sum(size(KWS)) == length(KWS)
    @test avgoutdegrees(KWS) isa Float64
    iset, oset = iolabelsof(KWS)
    @test iset isa Set
    @test oset isa Set
    let WTYPE = Dioid{max,+,Float16}
        @test convert(WFST{Int,String,String,WTYPE}, KWS) isa WFST{Int,String,String,WTYPE}
    end
    WeightedFST.set_max_shown(10)
    show(IOBuffer(), MIME("text/plain"), KWS)
    @test KWS[61] isa Vector
    @test KWS[61][1] isa Arc

    let Isyms = Set('a':'z'),
        Osyms = Set('A':'Z')
        @test nstates(randwfst(Isyms, Osyms, Float32, NS=10)) == 10
    end
    
    @testrun rmselfloops(hmmfst(3))
    @test !hascycle(randlinearofst("hi armina"))
    @test !hascycle(randlinearfst("hi sole"))
end



@testset "edit distances" begin
    e1 = quadedops("A B C" => "A C D", wtype=Dioid{max,+,Int})
    e2 = quadedops("A B C" => "A C D", wtype=Dioid{max,+,Int})
    @test equals(e1, e2)

    ed = quadedops("Z H A O" => "Z H U O", wtype=Dioid{max,+,Int})
    tw = first(topk(min(ed), 1))
    d  = last(tw)
    @test d == Dioid{max,+,Int}(1)

    ed = WeightedFST.quadedops2("Z H A O" => "Z H U O", wtype=Dioid{max,+,Int})
    tw = first(topk(min(ed), 1))
    d  = last(tw)
    @test d == Dioid{max,+,Int}(1)

    ed = WeightedFST.quadedops3("Z H A O" => "Z H U O", wtype=Dioid{max,+,Int})
    tw = first(topk(min(ed), 1))
    d  = last(tw)
    @test d == Dioid{max,+,Int}(1)
end



@testset "occursin and contains" begin
    # contains dirty phrases
    G = WFST()
    addpath(G, "0 FUCK/0.5 1 You/0.3 2")
    addpath(G, "0 Hello/0.1 1 Asshole/0.3 2")
    addstart(G, 0)
    addfinal(G, 2, 0.7)

    # the forbidden phrase
    T = WFST()
    addpath(T, "0 FUCK 1 You 2")
    addstart(T, 0)
    addfinal(T, 0)
    addfinal(T, 2)

    # erase the forbidden phrase
    D = connect(G-T)
    E = connect(difference!(G, T))
    @test occursin(["Hello", "You"], D)
    @test occursin(["Hello", "Asshole"], D)
    @test !occursin(["FUCK", "You"], E)

    # ------------------------------------
    KWS = ckws()
    @test occursin(["o", "f"], KWS, ilabel)
    @test occursin(["o", "f"], swapio(KWS), olabel)
    @test occursin(["s", "h", "o", "r", "t"], KWS, ilabel)
    @test !occursin(["s",      "o", "r", "t"], KWS, ilabel)

    @test contains(KWS, ["o", "f"], ilabel)
    @test contains(swapio(KWS), ["o", "f"], olabel)
    @test contains(KWS, ["s", "h", "o", "r", "t"], ilabel)
    @test contains(KWS, ["s",      "o", "r", "t"], ilabel)

    # ------------------------------------
    BYE = WFST()
    addpath(BYE, "0 I 1 loved 1 you 2 Masha 3")
    addpath(BYE, "1 was 4 so 5 sad 6")
    addpath(BYE, "4 lonely 6")
    addstart(BYE, 0)
    addfinal(BYE, 3, 0.19)
    addfinal(BYE, 6, 0.97)
    @test occursin(["loved", "you"], BYE, ilabel)
    @test occursin(["was", "lonely"], BYE, ilabel)
    @test !occursin(["i", "Masha"], BYE, ilabel)

    
    @test occursin(["loved", "you"], invert(BYE), olabel)
    @test occursin(["loved", "you"], invert!(BYE), olabel)
end



@testset "arcsort!" begin
    kws1 = copy(ckws())
    kws2 = deepcopy(kws1)
    arcsort!(kws2)
    @test equals(kws1, kws2)
end


@testset "onefinal! & onestart!" begin
    k = reverse(ckws())
    @test nstarts(onestart!(k)) == 1
    @test nfinals(onefinal!(ckws())) == 1
end


@testset "detwfsa" begin
    T = linearwfsa("hello world") + 
        linearwfsa("hello dude") +
        linearwfsa("ciao bella") + 
        linearwfsa("ciao ciao bella") +
        linearwfsa("who are you") + 
        linearwfsa("are you serious") + 
        linearwfsa("are you ok") + 
        linearwfsa("you are crazy")
    @testrun G = min(detwfsa(rmeps(T)))
end


@testset "reorder" begin
    @testrun reorder(ckws())
end


@testset "iow-rand" begin
    k = ckws()
    @test occursin(irand(k), k, ilabel)
    @test occursin(orand(k), k, olabel)
    @test wrand(k) isa Float64
end


@testset "+ *" begin
    T = WFST();
    addarc(T, "0 1 a:A/1")
    addarc(T, "0 2 b:C/1.5")
    addarc(T, "1 3 c:B/0.3")
    addarc(T, "2 3 d:D/2")
    addstart(T, 0, 0.2)
    addfinal(T, 3, 0.5)

    G = WFST();
    addarc(G, "0 1 d:F/0.2")
    addarc(G, "1 1 e:E/1.2")
    addarc(G, "1 2 f:D/0.6")
    addstart(G, 0, 1.3)
    addfinal(G, 2, 0.8)

    @testrun T + G
    @testrun T * G
    @testrun cat(T, G)
end


@testset "wprune & kprune" begin
    W = Dioid{min,+,Float64}
    F = WFST{Int,String,String,W}
    am = convert(F, fweight(x-> -log(x), amfst(3,4)))
    AM = deepcopy(am)
    smaller = wprune(am, 0.1, iskept = <)
    tiny = kprune(AM, 6, iskept = <)

    tw = first(topk(smaller, 1, iskept = <))
    s1  = last(tw)

    tw = first(topk(tiny, 1, iskept = <))
    s2 = last(tw)
    
    @test s1 == s2
end


@testset "star & plus" begin
    k = ckws()
    @test star(k) ≠ star!(k)
    k = ckws()
    @test plus(k) ≠ plus!(k)
end


@testset "iiproj & ooproj" begin
    k = ckws()
    @test iiproj(k) == iiproj!(k)
    k = ckws()
    @test ooproj(k) == ooproj!(k)
end



@testset "modify iow" begin
    am = amfst(3,1)
    @testrun fweight(x -> -log(x), am)
    @testrun filabel(uppercase, am)
    @testrun folabel(uppercase, am)
end


@testset "shortest dist" begin
    W = WFST{Int,String,String,Dioid{min,+,Float64}}
    am = convert(W, fweight(x-> log(x), amfst(3,4)))
    ma = reverse(am)
    src = first(keys(am.starts))
    dst = first(keys(am.finals))
    @test dist(am, src, dst) == dist(ma, dst, src) == dists(am)[dst] == WeightedFST.mindist(am)
end


@testset "make simple wfst" begin
    @test linearwfsa("hello world") |> iswfsa
    @test lines2wfsa("""
                        ni hao
                        hi there
                        how are you
                    """) |> iswfsa
    @test !iswfsa(dictwfst("it ih t"))
    @test !iswfsa(dictswfst("""
                            it ih t
                            stop s t aa p
                            """))
end



@testset "simple converts" begin
    SRC = 'p'
    DST = 'q'
    T = WFST{Char,Float64,Float64,Float16}()
    addarc(T, SRC, DST, 0.30, 3.0, 1.9)
    addarc(T, SRC, DST, 0.15, 1.5, 9.7)
    addarc(T, SRC, DST, 0.90, 9.0, 0.5)
    addstart(T, SRC, 0.22);
    addfinal(T, DST, 0.2025);
    # tshow(dot(T));println()
    @testrun convert(WFST{Char,Float16,Float64,Float16}, T) # i
    @testrun convert(WFST{Char,Float64,Float16,Float16}, T) # o
    @testrun convert(WFST{Char,Float64,Float64,Float32},   T) # w
    @testrun convert(WFST{Char,Float16,Float16,Float32},   T) # iow
end



@testset "depth" begin
    k = ckws()
    @test_throws ErrorException WeightedFST.depth(k, "FWD")
    begin
        _, MAX = WeightedFST.depthsets(k, "fwd")
        @test MAX == 6
        dist6to = symdists(k, 6)
        @test dist6to[17] == 3
        @test dist6to[41] == typemax(Int)
    end
end


@testset "ARC" begin
    a1 = Arc(0, "hello", "HI", 0.3)
    a2 = Arc(0, "hello", "HI", 0.3f0)
    a3 = Arc(0, "hello", "HI", 0.4f0)
    @test WeightedFST.isiowequal(a1, a2)
    @test a1 == a2
    @test a2 ≠ a3
end





