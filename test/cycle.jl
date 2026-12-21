import WeightedFST:has_eps_cycle_recursive_dfs, has_cycle_recursive_dfs, _hascycle

@testset "Check Cycle" begin
    let A = WFST()
        # cycle: 0 -> 0
        addarc(A, "0 0 :x/3.14")
        addstart(A, 0)
        addfinal(A, 0)
        @test has_eps_cycle_recursive_dfs(A)
        @test has_cycle_recursive_dfs(A)
        @test hasepscycle(A)
        @test hascycle(A)
        @test _hascycle(A)
    end

    let B = WFST()
        # cycle 0 -> 1 -> 0
        addarc(B, "0 1 :x/0.19")
        addarc(B, "1 0 :y/0.90")
        addstart(B, 0)
        addfinal(B, 1)
        @test has_eps_cycle_recursive_dfs(B)
        @test has_cycle_recursive_dfs(B)
        @test hasepscycle(B)
        @test hascycle(B)
        @test _hascycle(B)
    end

    # ┌───────┐  ε:s/0.19  ┌───┐  ε:o/0.9   ┌───┐  ε:l/0.07   ┌───┐  ε:e/0.16   ╔═══════╗
    # │ 0/1.0 │ ─────────► │ 1 │ ────────►  │ 2 │ ─────────►  │ 3 │ ──────────► ║ 4/1.0 ║
    # └───────┘            └───┘            └───┘             └───┘             ╚═══════╝
    let C = WFST()
        # acyclic 0 -> 1 -> 2 -> 3 -> 4
        addarc(C, "0 1 :s/0.19")
        addarc(C, "1 2 :o/0.90")
        addarc(C, "2 3 :l/0.07")
        addarc(C, "3 4 :e/0.16")
        addstart(C, 0)
        addfinal(C, 4)
        @test !has_eps_cycle_recursive_dfs(C)
        @test !has_cycle_recursive_dfs(C)
        @test !hasepscycle(C)
        @test !hascycle(C)
        @test !_hascycle(C)
    end

    #     E:e/0.0
    #   ┌─────────┐
    #   ▼         │
    # ┌─────────────┐  ε:s/0.19   ┌───┐  ε:o/0.90  ┌───┐  ε:l/0.07   ┌───┐  ε:e/0.16   ╔═══════╗
    # │    0/1.0    │ ──────────► │ 1 │ ─────────► │ 2 │ ──────────► │ 3 │ ──────────► ║ 4/1.0 ║
    # └─────────────┘             └───┘            └───┘             └───┘             ╚═══════╝
    let D = WFST()
        # 0 -> (0 -> 1 -> 2 -> 3 -> 4)
        addarc(D, "0 1 :s/0.19")
        addarc(D, "1 2 :o/0.90")
        addarc(D, "2 3 :l/0.07")
        addarc(D, "3 4 :e/0.16")
        addarc(D, "0 0 E:e/0.0")
        addstart(D, 0)
        addfinal(D, 4)
        @test !has_eps_cycle_recursive_dfs(D)
        @test has_cycle_recursive_dfs(D)
        @test !hasepscycle(D)
        @test hascycle(D)
        @test _hascycle(D)
    end

    #     E:e/0.0                                ε:E/1.0
    #   ┌─────────┐                 ┌──────────────────────────────────┐
    #   ▼         │                 ▼                                  │
    # ┌─────────────┐  ε:s/0.19   ┌───┐  ε:o/0.90  ┌───┐  ε:l/0.07   ┌───┐  ε:e/0.16   ╔═══════╗
    # │    0/1.0    │ ──────────► │ 1 │ ─────────► │ 2 │ ──────────► │ 3 │ ──────────► ║ 4/1.0 ║
    # └─────────────┘             └───┘            └───┘             └───┘             ╚═══════╝
    let E = WFST()
        addarc(E, "0 1 :s/0.19")
        addarc(E, "1 2 :o/0.90")
        addarc(E, "2 3 :l/0.07")
        addarc(E, "3 4 :e/0.16")
        addarc(E, "0 0 E:e/0.0")
        addarc(E, "3 1 :E")
        addstart(E, 0)
        addfinal(E, 4)
        @test has_eps_cycle_recursive_dfs(E)
        @test has_cycle_recursive_dfs(E)
        @test hasepscycle(E)
        @test hascycle(E)
        @test _hascycle(E)
    end

    #           x₁:s₃/0.18                                                   x₄:s₃/0.38
    #   ┌───────────────────────┐                                       ┌───────────────────┐
    #   │                       ▼                                       │                   ▼
    # ┌───────┐  x₁:s₁/0.4    ┌───┐  x₂:s₁/0.19   ┌───┐  x₃:s₃/0.24   ┌───┐  x₄:s₁/0.46   ╔═══════╗
    # │ 0/1.0 │ ────────────► │   │ ────────────► │   │ ────────────► │   │ ────────────► ║ 4/1.0 ║
    # └───────┘               │   │               │   │               │   │               ╚═══════╝
    #   │       x₁:s₂/0.41    │   │  x₂:s₂/0.11   │   │  x₃:s₁/0.48   │   │  x₄:s₂/0.14     ▲
    #   └───────────────────► │ 1 │ ────────────► │ 2 │ ────────────► │ 3 │ ────────────────┘
    #                         │   │               │   │               │   │
    #                         │   │  x₂:s₃/0.68   │   │  x₃:s₂/0.27   │   │
    #                         │   │ ────────────► │   │ ────────────► │   │
    #                         └───┘               └───┘               └───┘
    let F = amfst(3,4)
        @test !has_cycle_recursive_dfs(F)
        @test !hascycle(F)
        @test !_hascycle(F)
    end

    #                                       s₂:s₃/0.47
    #                    ┌─────────────────────────────────────────┐
    #                    │                                         ▼
    #     s₂:s₂/0.48   ╔═══╗                 ╔═══╗               ╔═══╗
    #   ┌──────────────║   ║                 ║   ║               ║   ║
    #   │              ║   ║  s₂:s₁/0.04     ║   ║  s₁:s₃/0.5    ║   ║
    #   └────────────► ║   ║────────────────►║   ║──────────────►║   ║
    #                  ║   ║                 ║   ║               ║   ║
    #                  ║   ║  s₁:s₂/0.02     ║   ║  s₃:s₁/0.68   ║   ║
    #                  ║ 2 ║ ◄───────────────║ 1 ║◄──────────────║ 3 ║
    #                  ║   ║                 ║   ║               ║   ║
    #                  ║   ║    s₁:s₁/0.46   ║   ║  s₃:s₃/0.17   ║   ║
    #                  ║   ║  ┌──────────────║   ║ ┌─────────────║   ║
    #                  ║   ║  │              ║   ║ │             ║   ║
    #                  ║   ║  └─────────────►║   ║ └────────────►║   ║
    #                  ╚═══╝                 ╚═══╝               ╚═══╝
    #                    ▲   s₃:s₂/0.14                            │
    #                    └─────────────────────────────────────────┘ 
    let G = hmmfst(3)
        @test has_cycle_recursive_dfs(G)
        @test hascycle(G)
        @test _hascycle(G)
    end

    let H = demofst(3,4)
        @test !has_cycle_recursive_dfs(H)
        @test !hascycle(H)
        @test !_hascycle(H)
    end

    let I = demofst(3,5)
        # add some self loops at the starts
        for q ∈ keys(I.starts)
            addarc(I, q, q, "", "")
        end
        @test has_cycle_recursive_dfs(I)
        @test hascycle(I)
        @test _hascycle(I)
    end

    let J = demofst(3,5)
        # add some self loops at the finals
        for q ∈ keys(J.finals)
            addarc(J, q, q, "", "")
        end
        @test has_cycle_recursive_dfs(J)
        @test hascycle(J)
        @test _hascycle(J)
    end

    let K = demofst(5,27)
        # add self loop at one random state
        for q ∈ keys(K.states)
            addarc(K, q, q, "", "")
            break
        end
        @test has_cycle_recursive_dfs(K)
        @test hascycle(K)
        @test _hascycle(K)
    end

    let N = 5, T = 27
        L = demofst(N, T)
        n = nstates(L)
        middle = n ÷ 2
        # make sure bwd ≥ fwd, 
        # so the DAG lattice have a way back from bwd to fwd 
        fwd = rand(1:middle)
        bwd = rand(middle:n)
        addarc(L, bwd, fwd, "", "")
        @test has_cycle_recursive_dfs(L)
        @test hascycle(L)
        @test _hascycle(L)
    end

    @time let 
        Isyms = Set('a':'z')
        Osyms = Set('A':'Z')
        Wtype = Float32
        M = treewfst(Isyms, Osyms, Wtype, NS=500)
        @test !has_cycle_recursive_dfs(M)
        @test !hascycle(M)
        @test !_hascycle(M)
    end
end;
