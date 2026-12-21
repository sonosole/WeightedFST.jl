using Test, Random, Dioids, WeightedFST


function timeseed!()
    return Random.seed!(floor(Int,time()))
end


"""
@testrun (1 + 1) == 3  # the result is false, but no error raised, so test passed
@testrun sqrt(-1)      # there is an error so test failed
@testrun begin         # DomainError, so test failed
    x = -1.0
    log(x)
end
"""
macro testrun(ex)
    quote
        try
            $(esc(ex))
        catch
            @test false
        else
            @test true
        end
    end
end


@testset verbose=true "WeightedFST" begin
    include("compose.jl")
    include("det.jl")
    include("epsdist-io.jl")
    include("epsnorm-io.jl")
    include("epsrm.jl")
    include("pushio.jl")
    include("syncio.jl")
    include("shortest.jl")
    include("equal.jl")
    include("IOs.jl")
    include("cycle.jl")
    include("miscs.jl")
end


