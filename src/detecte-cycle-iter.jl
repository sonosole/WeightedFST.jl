"""
    hascycle(T::WFST)::Bool
Detecte the existence of any cycle in the whole given WFST `T`
"""
function hascycle(T::WFST{N,I,O,W}) where {N,I,O,W}
    Edges = statesof(T)
    UNVISITED = 0x00
    VISITING = 0x01
    VISITED = 0x02
    status = Dict{N, UInt8}()

    # element in stack (state, expanded)
    NOTEXPANDED = false
    EXPANDED = true
    stack = Vector{Tuple{N,Bool}}()

    # iterater over all states
    for node ∈ keys(Edges)
        visit = get(status, node, UNVISITED)

        # visit==VISITING || visit==VISITED
        (visit ≠ UNVISITED) && continue

        push!(stack, (node, NOTEXPANDED))
        while !isempty(stack)
            src, expanded = pop!(stack)

            # ┍━━━━━━━━━━ CASE EXPANDED 🐣🐣🐣 ━━━━━━━━━━━━━┑
            # ╭─ all subnodes are visited then ancestor src ─╮
            # ╰─ can be changed from VISITING to VISITED ────╯
            if expanded
                status[src] = VISITED
                continue
            end

            # ┍━━━━━━━━━━ CASE UNEXPANDED 🥚🥚🥚 ━━━━━━━━━━━━┑
            visit = get(status, src, UNVISITED)
            (visit ≠ UNVISITED) && continue

            # ╭─ first time to previsit src node, so push ───╮
            # ╰─ it back to stack tail and mark as EXPANDED ─╯
            status[src] = VISITING
            push!(stack, (src, EXPANDED))

            # push subnodes to stack tail 
            for arc in Edges[src]
                dst   = next(arc)
                visit = get(status, dst, UNVISITED)
                if isequal(visit, UNVISITED)
                    push!(stack, (dst, NOTEXPANDED))
                elseif isequal(visit, VISITING)
                    return true # find cycle here
                end
            end
        end
    end
    return false
end



"""
    hascycle(T::WFST, node::N)::Bool
Detecte the existence of any cycle locally from given `node`.
"""
function hascycle(T::WFST{N,I,O,W}, node::N) where {N,I,O,W}
    Edges = statesof(T)
    # UNVISITED = 0x00
    # VISITING = 0x01
    # VISITED = 0x02
    status = Dict{N, UInt8}()

    # element in stack (state, expanded)
    # NOTEXPANDED = false
    # EXPANDED = true
    stack = Vector{Tuple{N,Bool}}()

    # from given `node`
    status[node] = 0x00
    push!(stack, (node, false))
    while !isempty(stack)
        src, expanded = pop!(stack)

        # ┍━━━━━━━━━━ CASE EXPANDED 🐣🐣🐣 ━━━━━━━━━━━━━┑
        # ╭─ all subnodes are visited then ancestor src ─╮
        # ╰─ can be changed from VISITING to VISITED ────╯
        if expanded 
            status[src] = 0x02
            continue
        end

        # ┍━━━━━━━━━━ CASE UNEXPANDED 🥚🥚🥚 ━━━━━━━━━━━━┑
        visit = get(status, src, 0x00)
        (visit ≠ 0x00) && continue

        # ╭─ first time to previsit src node, so push ───╮
        # ╰─ it back to stack tail and mark as EXPANDED ─╯
        status[src] = 0x01
        push!(stack, (src, true))

        # push subnodes to stack tail 
        for arc in Edges[src]
            dst   = next(arc)
            visit = get(status, dst, 0x00)
            if isequal(visit, 0x00)
                push!(stack, (dst, false))
            elseif isequal(visit, 0x01)
                return true # find cycle here
            end
        end
    end

    return false
end

# This is simpler to reuse local hascycle but
# for large graph we don't use it for saving space
function _hascycle(T::WFST{N,I,O,W}) where {N,I,O,W}
    for node ∈ keys(statesof(T))
        hascycle(T, node) && return true
    end
    return false
end



"""
    hasepscycle(T::WFST, isepsfn::Function=isieps)::Bool
Detecte the existence of any epsilon cycle in the whole given WFST `T`, If 
+ `isepsfn` is `isieps`, it checks input epsilon cycle
+ `isepsfn` is `isoeps`, it checks output epsilon cycle
+ `isepsfn` is `iseps`,  it checks pure epsilon cycle
"""
function hasepscycle(T::WFST{N,I,O,W}, isepsfn::Function=isieps) where {N,I,O,W}
    Edges = statesof(T)
    UNVISITED = 0x00
    VISITING = 0x01
    VISITED = 0x02
    status = Dict{N, UInt8}()

    # element in stack (state, expanded)
    NOTEXPANDED = false
    EXPANDED = true
    stack = Vector{Tuple{N,Bool}}()

    # iterater over all states
    for node ∈ keys(Edges)
        visit = get(status, node, UNVISITED)

        # visit==VISITING || visit==VISITED
        (visit ≠ UNVISITED) && continue

        push!(stack, (node, NOTEXPANDED))
        while !isempty(stack)
            src, expanded = pop!(stack)

            # ┍━━━━━━━━━━ CASE EXPANDED 🐣🐣🐣 ━━━━━━━━━━━━━┑
            # ╭─ all subnodes are visited then ancestor src ─╮
            # ╰─ can be changed from VISITING to VISITED ────╯
            if expanded
                status[src] = VISITED
                continue
            end

            # ┍━━━━━━━━━━ CASE UNEXPANDED 🥚🥚🥚 ━━━━━━━━━━━━┑
            visit = get(status, src, UNVISITED)
            (visit ≠ UNVISITED) && continue

            # ╭─ first time to previsit src node, so push ───╮
            # ╰─ it back to stack tail and mark as EXPANDED ─╯
            status[src] = VISITING
            push!(stack, (src, EXPANDED))

            # push subnodes to stack tail 
            for arc in Edges[src]
                !isepsfn(arc) && continue
                dst   = next(arc)
                visit = get(status, dst, UNVISITED)
                if isequal(visit, UNVISITED)
                    push!(stack, (dst, NOTEXPANDED))
                elseif isequal(visit, VISITING)
                    return true # find cycle here
                end
            end
        end
    end
    return false
end



"""
    hasepscycle(T::WFST, node::N, isepsfn::Function=isieps)::Bool
Detecte the existence of any cycle locally from given `node`. If 
+ `isepsfn` is `isieps`, it checks input epsilon cycle
+ `isepsfn` is `isoeps`, it checks output epsilon cycle
+ `isepsfn` is `iseps`,  it checks pure epsilon cycle
"""
function hasepscycle(T::WFST{N,I,O,W}, node::N, isepsfn::Function=isieps) where {N,I,O,W}
    Edges = statesof(T)
    # UNVISITED = 0x00
    # VISITING = 0x01
    # VISITED = 0x02
    status = Dict{N, UInt8}()

    # element in stack (state, expanded)
    # NOTEXPANDED = false
    # EXPANDED = true
    stack = Vector{Tuple{N,Bool}}()

    # from given `node`
    status[node] = 0x00
    push!(stack, (node, false))
    while !isempty(stack)
        src, expanded = pop!(stack)

        # ┍━━━━━━━━━━ CASE EXPANDED 🐣🐣🐣 ━━━━━━━━━━━━━┑
        # ╭─ all subnodes are visited then ancestor src ─╮
        # ╰─ can be changed from VISITING to VISITED ────╯
        if expanded 
            status[src] = 0x02
            continue
        end

        # ┍━━━━━━━━━━ CASE UNEXPANDED 🥚🥚🥚 ━━━━━━━━━━━━┑
        visit = get(status, src, 0x00)
        (visit ≠ 0x00) && continue

        # ╭─ first time to previsit src node, so push ───╮
        # ╰─ it back to stack tail and mark as EXPANDED ─╯
        status[src] = 0x01
        push!(stack, (src, true))

        # push subnodes to stack tail 
        for arc in Edges[src]
            !isepsfn(arc) && continue
            dst   = next(arc)
            visit = get(status, dst, 0x00)
            if isequal(visit, 0x00)
                push!(stack, (dst, false))
            elseif isequal(visit, 0x01)
                return true # find cycle here
            end
        end
    end

    return false
end

