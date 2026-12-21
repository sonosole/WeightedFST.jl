@testset "iepsnorm and oepsnorm" begin
    W = Float64
    Txy = WFST{Int,String,String,W}()
    addarc(Txy, "0 4 :/0.2")
    addpath(Txy, "0 :a/0.5 1 A:p/0.1 2 :b/0.2 3 :c/0.3 4 B:d/0.4 5")
    addpath(Txy, "2 :f/0.3 4 F:d/0.6 5 V:h/0.1 6 :g/0.2 7 :v/0.1 8")
    addstart(Txy, 0)
    addfinal(Txy, 4, 0.7)
    addfinal(Txy, 5, 0.4)
    addfinal(Txy, 6, 0.3)
    addfinal(Txy, 7, 0.1)
    addfinal(Txy, 8, 0.9)
    Tyx = swapio(Txy)
    A = iepsnorm(Txy)
    B = oepsnorm(Tyx)
    @test equals(A, swapio!(B))
end;

