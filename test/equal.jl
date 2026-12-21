@testset "isequal" begin
    WTYPE = Dioid{min,+,Float64}
    T1 = WFST{Int,String,String,WTYPE}()
    addarc(T1, "0 1 A:a/0.1")
    addarc(T1, "0 2 A:a/0.3")
    addarc(T1, "1 3 :/0.6")   # ε:ε
    addarc(T1, "2 3 :/0.4")   # ε:ε
    addarc(T1, "3 4 B:b/0.1")
    addarc(T1, "3 5 C:c/0.2")
    addarc(T1, "3 6 F:f/0.6")
    addstart(T1, 0)
    addfinal(T1, 4, WTYPE(0.2))
    addfinal(T1, 5, WTYPE(0.3))
    addfinal(T1, 6, WTYPE(0.7))

    T2 = WFST{Int,String,String,WTYPE}()
    addarc(T2, "0 3 A:a/0.7") # 合并后：min(0.2+0.5, 0.3+0.4) = 0.7
    addarc(T2, "3 7 :/0.0")   # ε:ε
    addarc(T2, "7 4 B:b/0.1")
    addarc(T2, "7 5 C:c/0.2")
    addarc(T2, "7 6 F:f/0.6")
    addarc(T2, "4 8 :/0.0")   # ε:ε
    addarc(T2, "5 9 :/0.2")   # ε:ε
    addstart(T2, 0)
    addfinal(T2, 6, WTYPE(0.7))
    addfinal(T2, 8, WTYPE(0.2))
    addfinal(T2, 9, WTYPE(0.1))
    @test T1 == T2;
    @test !detailedequals(T1, T2);
end


@testset "invert and push label" begin
    T = WFST{Int,String,String,Float64}()
    addarc(T, "0 1 :d")
    addarc(T, "1 2 :abc")
    addarc(T, "1 2 :ab")
    addstart(T, 0)
    addfinal(T, 2)
    @test swapio(pusho(T)) == pushi(swapio(T))
end


@testset "reverse and push label" begin
    WTYPE = Dioid{min,+,Float64}
    T = WFST{Int,String,String,WTYPE}()
    addpath(T, "0 a 0 c: 1 b:d 0")
    addpath(T, "1 a: 2 b: 3 c:d 4 d: 2")
    addpath(T, "4 a:d 4 a: 5 f:d 6")
    addstart(T, 0)
    addfinal(T, 6)
    @test reverse(pusho(T, "tostart")) == pusho(reverse(T), "tofinal")
end


@testset "push weight" begin
    T = demofst(3, 4)
    WTYPE = Dioid{min,+,Float64}
    FType = WFST{Int,String,String,WTYPE}
    T = convert(FType, T)
    @test pushw(T, "tostart") == pushw(T, "tofinal")
end;
