@testset "iepsdists vs oepsdists" begin
    timeseed!()
    Lxy = randlinearifst("she is so pretty", rand(1:100))
    Lyx = swapio(Lxy)
    for p ∈ keys(statesof(Lxy))
        q2yw = iepsdists(Lxy, p)
        q2xw = oepsdists(Lyx, p)
        @test q2xw == q2yw
    end
end;
