@testset "push label" begin
    T = WFST(1, 2, "hi", "bella", 0.3)
    addarc(T, "0 1 :d")
    addarc(T, "1 2 :abc")
    addarc(T, "1 2 :ab")
    addstart(T, 0)
    addfinal(T, 2)
    S = swapio(T)

    # check pusho and pushi
    G = pusho(deepcopy(T), "tostart")
    H = pushi(deepcopy(S), "tostart")
    # autoshow(dots([G,H]))
    @test equals(swapio(G), H)
end

