"""
Detecte the existence of any cycle in the whole WFST using recursive depth first search
method. This is for the verification of correctness, not for production usage, because 
the recursive stack is resource constrained.
"""
function has_cycle_recursive_dfs(T::WFST{N,I,O,W}) where {N,I,O,W}
    Edges = statesof(T)
    UNVISITED = 0x00
    VISITING = 0x01
    VISITED = 0x02
    status = Dict{N, UInt8}()

    # depth first search
    function dfs(src::N)
        status[src] = VISITING
        # ╭─ deal with downstream nodes
        for arc ∈ Edges[src]
            dst   = next(arc)
            visit = get(status, dst, UNVISITED)
            if isequal(visit, UNVISITED)
                dfs(dst) && return true
            elseif isequal(visit, VISITING)
                return true # found cycle here
            end
        end
        # ╭─── downstream nodes are all visited ─────╮
        # ╰─  so common ancestor is set visited too ─╯
        status[src] = VISITED
        return false
    end

    # ╭─ check all nodes
    for node ∈ keys(Edges)
        visit = get(status, node, UNVISITED)
        if visit == UNVISITED
            dfs(node) && return true
        end
    end
    return false
end

# ☝️
# expand recursive process with no cycle
# specify: A ➝ B ➝ C
# ┍━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━┑
# dfs(A)
# │   mark A=VISITING
# │   dfs(B)
# │   │   mark B=VISITING
# │   │   dfs(C)
# │   │   │   mark C=VISITING
# │   │   ╰───mark C=VISITED ◅ C has no children
# │   ╰───mark B=VISITED ◅ B has no children
# ╰───mark A=VISITED ◅ A has no children
# ┕━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━┙
# After all successive subnodes B and C have been VISITED, 
# the ancestor A can be changed from VISITING to VISITED
# 👇

"""
Detecte the existence of any input epsilon cycle in the whole WFST using recursive depth 
first search. This is for the verification of correctness, not for production usage, because 
the recursive stack is resource constrained.
"""
function has_eps_cycle_recursive_dfs(T::WFST{N,I,O,W}, isepsfn::Function=isieps) where {N,I,O,W}
    Edges = statesof(T)
    UNVISITED = 0x00
    VISITING = 0x01
    VISITED = 0x02
    status = Dict{N, UInt8}()

    # depth first search
    function dfs(src::N)
        status[src] = VISITING
        # ╭─ deal with downstream nodes
        for arc ∈ Edges[src]
            !isepsfn(arc) && continue
            dst   = next(arc)
            visit = get(status, dst, UNVISITED)
            if isequal(visit, UNVISITED)
                dfs(dst) && return true
            elseif isequal(visit, VISITING)
                return true # found cycle here
            end
        end
        # ╭─── downstream nodes are all visited ─────╮
        # ╰─  so common ancestor is set visited too ─╯
        status[src] = VISITED
        return false
    end

    # ╭─ check all nodes
    for node ∈ keys(Edges)
        visit = get(status, node, UNVISITED)
        if visit == UNVISITED
            dfs(node) && return true
        end
    end
    return false
end
