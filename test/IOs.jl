@testset "to3ATTstrs" begin
    kws = ckws()
    @testrun to3ATTstrs(kws)
end


@testset "dot & mermaid" begin
    kws = ckws()
    @test dot(kws) isa String
    @test leveldot(kws) isa String
    @test linedot(kws) isa String
    @test depthdot(kws, "fwd") isa String
    @test depthdot(kws, "bwd") isa String
    @test mermaid(kws) isa String
end


