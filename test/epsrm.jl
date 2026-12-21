@testset "remove epsilon" begin
    T = WFST()
    addarc(T, "0 3 A:a/0.7")
    addarc(T, "3 7 :/0.0")   # ε:ε
    addarc(T, "7 4 B:b/0.1")
    addarc(T, "7 5 C:c/0.2")
    addarc(T, "7 6 F:f/0.6")
    addarc(T, "4 8 :/0.0")   # ε:ε
    addarc(T, "5 9 :/0.2")   # ε:ε
    addstart(T, 0)
    addfinal(T, 6, 0.7)
    addfinal(T, 8, 0.2)
    addfinal(T, 9, 0.1)

    @test hasioeps(T)
    @test !hasioeps(rmeps(T))
    @test !hasioeps(xeps(T))
end

