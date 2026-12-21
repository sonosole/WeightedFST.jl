# @testset "synchronization" begin
#     timeseed!()
#     r = randlinearfst("she is so good", rand(1:100))
#     c = syncio(r)
#     for arcs ∈ values(statesof(c)), e ∈ arcs
#         println(e)
#         @test uppercase(e.i) == e.o
#     end
# end;

@testset "synchronization" begin
    r = WFST()
    addpath(r, "0 :S/0.8 1 s:I/0.8 2 /0.6 3 i:/0.7 4 /0.4 5")
    addstart(r,0)
    # addfinal(r,2) # TODO: fix this bug
    addfinal(r,5)
    c = syncio(r)
    for arcs ∈ values(statesof(c)), e ∈ arcs
        @test uppercase(e.i) == e.o
    end
end
