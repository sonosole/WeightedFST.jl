# epsilon free composition
@testset "Compose: generic vs ϵ-free" begin
    a = WFST();
    addarc(a, 0, 1, "cat",    "cats",    0.1)
    addarc(a, 1, 3, "cute",   "lovely",  0.5)
    addarc(a, 0, 2, "dog",    "dogs",    0.2)
    addarc(a, 2, 3, "eating", "barking", 0.6)
    addstart(a, 0, 0.1)
    addfinal(a, 3, 0.9)

    # Upper case for first letter
    b = WFST();
    addarc(b, 0, 0, "cats",    "Cats",    1.0)
    addarc(b, 0, 0, "lovely",  "Lovely",  1.0)
    addarc(b, 0, 0, "dogs",    "Dogs",    1.0)
    addarc(b, 0, 0, "barking", "Barking", 1.0)
    addstart(b, 0, 1.9)
    addfinal(b, 0, 1.1)
    Φ = EpsMatcher("<ε₁>", "<ε₂>", Float64)
    @test compose(a,b) == Φ(a, b)
end;

@testset "Compose: ϵ-free" begin
    a = WFST();
    addarc(a, 0, 1, "cat",    "cats",    0.1)
    addarc(a, 1, 3, "cute",   "lovely",  0.5)
    addarc(a, 0, 2, "dog",    "dogs",    0.2)
    addarc(a, 2, 3, "eating", "barking", 0.6)
    addstart(a, 0, 0.1)
    addfinal(a, 3, 0.9)

    # Upper case for first letter
    b = WFST();
    addarc(b, 0, 0, "cats",    "Cats",    1.0)
    addarc(b, 0, 0, "lovely",  "Lovely",  1.0)
    addarc(b, 0, 0, "dogs",    "Dogs",    1.0)
    addarc(b, 0, 0, "barking", "Barking", 1.0)
    addstart(b, 0, 1.9)
    addfinal(b, 0, 1.1)
    
    @test compose(a,b) == WeightedFST._compose1(a, b)
    @test compose(a,b) == WeightedFST._compose2(a, b)
    @test compose(a,b) == WeightedFST._compose3(a, b)
    @test compose(a,b) == WeightedFST._compose4(a, b)
end;


@testset "Compose: 3-WAY by two 2-way" begin
    A = WFST{Int, String, String, Float64}()
    # cat: 0 →1 (c→C), 1→2 (a→A), 2→3 (t→T)
    addarc(A, 0, 1, "c", "C", 1.0)
    addarc(A, 1, 2, "a", "A", 1.0)
    addarc(A, 2, 3, "t", "T", 1.0)
    # dog: 0 →4 (d→D), 4→5 (o→O), 5→6 (g→G)
    addarc(A, 0, 4, "d", "D", 1.0)
    addarc(A, 4, 5, "o", "O", 1.0)
    addarc(A, 5, 6, "g", "G", 1.0)
    addstart(A, 0, 1.0)
    addfinal(A, 3, 1.0)
    addfinal(A, 6, 1.0)

    # ────────────────────────
    B = WFST{Int, String, String, Float64}()
    # 路径 C-A-T → 输出 "CAT"
    addarc(B, 0, 1, "C", "", 1.0)
    addarc(B, 1, 2, "A", "", 1.0)
    addarc(B, 2, 3, "T", "CAT", 1.0)
    # 路径 D-O-G → 输出 "DOG"
    addarc(B, 0, 5, "D", "", 1.0)
    addarc(B, 5, 6, "O", "", 1.0)
    addarc(B, 6, 7, "G", "DOG", 1.0)
    addstart(B, 0, 1.0)
    addfinal(B, 3, 1.0)
    addfinal(B, 7, 1.0)

    # ────────────────────────
    C = WFST{Int, String, String, Float64}()
    addarc(C, 0, 1, "CAT", "🐱", 1.0)
    addarc(C, 0, 2, "DOG", "🐕", 1.0)
    addstart(C, 0, 1.0)
    addfinal(C, 1, 1.0)
    addfinal(C, 2, 1.0)
    
    Φ = EpsMatcher("<ε₁>", "<ε₂>", Float64)
    println(IOBuffer(), MIME("text/plain"), Φ)
    try
        ABC = Φ(Φ(A, B),C)
    catch
        @test false
    else
        @test true
    end
    
    # autoshow(dots([A,B,C, ABC], edgefont="Sans Not-Rotated 14"));
    # @test compose(A,B,C) == Φ(Φ(A, B),C)
end;


@testset "Compose: ϵ 1 2 3" begin
    a = WFST();
    addarc(a, 0, 1, "cat",    "cats",    0.1)
    addarc(a, 1, 3, "cute",   "lovely",  0.5)
    addarc(a, 0, 2, "dog",    "dogs",    0.2)
    addarc(a, 2, 3, "eating", "barking", 0.6)
    addstart(a, 0, 0.1)
    addfinal(a, 3, 0.9)

    # Upper case for first letter
    b = WFST();
    addarc(b, 0, 0, "cats",    "Cats",    1.0)
    addarc(b, 0, 0, "lovely",  "Lovely",  1.0)
    addarc(b, 0, 0, "dogs",    "Dogs",    1.0)
    addarc(b, 0, 0, "barking", "Barking", 1.0)
    addstart(b, 0, 1.9)
    addfinal(b, 0, 1.1)
    
    c = compose(a,b)
    Φ = EpsMatcher("<ε₁>", "<ε₂>", Float64)
    @test c == WeightedFST._compose1(a, b, Φ)
    @test c == WeightedFST._compose2(a, b, Φ)
    @test c == WeightedFST._compose3(a, b, Φ)
end;

