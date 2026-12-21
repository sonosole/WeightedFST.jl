@testset "ShortestDist: boolean" begin
    W = Dioid{|, &, Bool}

    T = WFST{Int, String, String, W}()
    addstart(T, 0)
    addfinal(T, 0)
    addarc(T, 0, 0, "Hello", "World", one(W))

    src = 0
    dst = 0
    @test dist(T, src, dst) == one(W)
end;


@testset "ShortestDist: tropical" begin
    timeseed!()

    W = Dioid{min, +, Float64}

    T = WFST{Int, String, String, W}()
    v = W(rand() + 1e-9)
    addstart(T, 0)
    addfinal(T, 0)
    addarc(T, 0, 0, "Hello", "World", v)

    src = 0
    dst = 0
    @test dist(T, src, dst) == one(W)
end;


@testset "ShortestDist: probability 0─►0" begin
    timeseed!()

    T = WFST{Int, String, String, Float64}()
    v = 5rand() # ∈ [0,5)
    addstart(T, 0)
    addfinal(T, 0)
    addarc(T, 0, 0, "Hello", "World", v)

    src = 0
    dst = 0
    DIST = dist(T, src, dst, rtol=1e-3)

    if 0.0 ≤ v < 1.0
        @test isapprox(DIST, inv(1 - v), rtol=1e-2)
    else
        @test DIST == Inf
    end
end;


@testset "ShortestDist: probability 0─►0 0─►1 1─►1" begin
    timeseed!()
    #    a┌─►─┐       c┌─►─┐ 
    #    ┌┴───┴┐      ┌┴───┴┐
    #    │  0  ├──b──►│  1  │
    #    └─────┘      └─────┘
    T = WFST{Int, String, String, Float64}()
    a, b, c = rand(), rand(), rand()
    addstart(T, 0)
    addfinal(T, 1)
    addeps(T, 0, 0, a) # 0->0 : 1+a+a²+a³+...+aⁿ
    addeps(T, 0, 1, b) # 0->1 :     b
    addeps(T, 1, 1, c) # 1->1 : 1+c+c²+c³+...+cⁿ
    src = 0
    dst = 1
    DIST = dist(T, src, dst, atol=1e-5)
    REAL = inv(1 - a) * b * inv(1-c)
    @test isapprox(DIST, REAL, atol=1e-2)
end;


@testset "ShortestDist: smoothmin 0─►0" begin
    #= ────────────────────────────┐
    │ Domian Transfer Relationship │
    ├────────────┬─────────────────┤
        prob         -logprob       
    ├────────────┴─────────────────┤     so if a=-log(p), then p=e⁻ᵃ
        p       ⇒   -log(p)              1/(1-p) ⇒  -log(1/(1-p)) 
        e⁻ᵃ     ⇐    a                               = log(1-p) = log(1-e⁻ᵃ)
    └──────────────────────────────┘
    ╭──────────────────────────────────╮
     ∵ a+b+c = -log(e⁻ᵃ + e⁻ᵇ + e⁻ᶜ)
     ∴ 1+a+a²+a³+...+aⁿ 
       = 1+a+2a+3a+...+na 
       = -log(1+e⁻ᵃ+e⁻²ᵃ+ ...+ e⁻ⁿᵃ) 
       = log(1-e⁻ˣ)
    ╰──────────────────────────────────╯=#
    timeseed!()
    W = Dioid{smoothmin, +, Float64}

    T = WFST{Int, String, String, W}()
    p = rand()
    a = -log(p)
    addstart(T, 0)
    addfinal(T, 0)
    addarc(T, 0, 0, "Hello", "World", W(a))
    
    src = 0
    dst = 0
    DIST = dist(T, src, dst, atol=1e-9)
    @test isapprox(DIST, W(log(1 - exp(-a))), rtol=1e-2)
    @test isapprox(exp(-value(DIST)), inv(1-p), rtol=1e-2)
end;


