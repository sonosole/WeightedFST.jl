@testset "isdet" begin
    k = ckws()
    d = reorder(detwfsa(iiproj(k)))
    @test !isdet(k)
    @test isdet(d)
    @test issequential(d)
    @test !isfunctional(d)
    @test isdet(adet(k))
end

