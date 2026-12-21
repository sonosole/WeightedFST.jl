module WeightedFST


import Random:shuffle!

include("type-arc.jl")
export Arc
export swapio!, iseps, isieps, isoeps, ismatched
export ilabel, olabel, weight, next

include("type-fst.jl")
export WFST
export isstart, isfinal
export haseps, hasieps, hasoeps, hasioeps
export iswfsa
export startsof, finalsof, statesof
export ilabelsof, olabelsof, iolabelsof
export nstates, nstarts, nfinals, narcs, neps, nieps, noeps, nioeps, avgoutdegrees

include("op-basic.jl")
export addstart, addfinal, addeps, addarc, addpath
export rmstart, rmfinal, rmstate

include("order.jl")
export keyorder, reorder

include("dicted-arcs.jl")
export qi2arcs, qi2arc
export qo2arcs
export qio2arcs, qio2arc

include("miscs.jl")
export demofst, amfst, hmmfst
export rmselfloops
export randlinearifst
export randlinearofst
export randlinearfst
export ckws

# inner useage only ☃
include("strsemiring.jl")

include("detecte-cycle-recursive.jl")
include("detecte-cycle-iter.jl")
export hascycle, hasepscycle


#╭───────────────────────╮
#├─ sampling operations ─┤
#╰───────────────────────╯
include("random-iow.jl")
export irand, orand, wrand


#╭─────────────────────────╮
#├─ generate random WFSTs ─┤
#╰─────────────────────────╯
include("random-wfst.jl")
export randwfst, treewfst


#╭─────────────────────╮
#├─ search operations ─┤
#╰─────────────────────╯
include("shortest-dist-eps.jl")
include("shortest-dist-eps-i.jl")
include("shortest-dist-eps-o.jl")
include("shortest-dist-symbol.jl")
include("shortest-dist.jl")
include("shortest-path.jl")
include("shortest-topk.jl")
export dists, dist, mindist
export epsdists, ϵdists
export iepsdists, iϵdists
export oepsdists, oϵdists
export symdists
export topk, trail
export paths


#╭────────────────────────────╮
#├─ normalization operations ─┤
#╰────────────────────────────╯
include("norm-start-final.jl")
include("norm-push-label-i.jl")
include("norm-push-label-o.jl")
include("norm-push-weight.jl")
include("norm-sort-arcs.jl")
include("norm-sort-topo.jl")
include("norm-eps-input.jl")
include("norm-eps-output.jl")
include("norm-synchronize.jl")
export onestart!, onefinal!

# ——— push ilabel ———
export ipotential2final, pushi2start
export ipotential2start, pushi2final, pushi
# ——— push olabel ———
export opotential2final, pusho2start
export opotential2start, pusho2final, pusho
# ——— push weight ———
export wpotential2final, pushw2start
export wpotential2start, pushw2final, pushw

export arcsort!
export indegree, toposort, levelsort

export iepsnorm
export oepsnorm
export syncio


#╭───────────────────────╮
#├─ rational operations ─┤
#╰───────────────────────╯
include("rational-concat.jl")
include("rational-star-plus.jl")
include("rational-union.jl")
export star, star!, plus, plus!


#╭────────────────────╮
#├─ unary operations ─┤
#╰────────────────────╯
include("unary-modify-iow.jl")
include("unary-invert.jl")
include("unary-project.jl")
include("unary-reverse.jl")
include("unary-complement.jl")
export filabel, folabel, fweight
export swapio, swapio!, invert, invert!
export iiproj, iiproj!, ooproj, ooproj!
export complement, complement!


# ╭─────────────────────╮
# ├─  compose filters  ─┤
# ╰─────────────────────╯
include("filter-eps-matcher.jl")
export EpsilonFilter, EpsMatcher
export isblocked
export epsloopT1, oepsT1
export epsloopT2, iepsT2


# ╭─────────────────────╮
# ├─ binary operations ─┤
# ╰─────────────────────╯
include("binary-compose-eps-free.jl")
include("binary-compose-eps.jl")
include("binary-compose-eps-free-3way.jl")
include("binary-intersect.jl")
include("binary-difference.jl")
export compose, _compose, epsmatcher, matchcompose
export matchcompose3way
export difference, difference!


include("edit-dist-quadratic.jl")
export quadeditwfst, quadedops


#╭───────────────────────────╮
#├─ optimization operations ─┤
#╰───────────────────────────╯
include("optimal-connect.jl")
include("optimal-detwfsa.jl")
include("optimal-detwfst.jl")
include("optimal-minimize.jl")
include("optimal-rmepsilon.jl")
include("optimal-rmeps-xxx.jl")
include("optimal-prune.jl")
export connect
export adet, detwfsa, isdet, issequential, isfunctional
export tdet, detwfst, det
export rdrdfsa, rdrd
export epsqv, ϵindegree, ϵtoposort, until_not_eps_states
export rmeps, rmϵ, rm_acyclic_eps
export xeps, xϵ
export wprune, kprune

include("op-combination.jl")
export ideti, rmambiguity
export detailedequals, equals

#╭─────────────────────────────╮
#├─ pretty showing operations ─┤
#╰─────────────────────────────╯
include("io-mermaid.jl")
include("io-graphviz.jl")
include("io-AT&T.jl")
export mermaid, printmermaid
export dot, savedot, printdot, savewfst
export dots, savedots, printdots
export leveldot, saveleveldot
export depthdot, savedepthdot
export linedot, savelinedot
export to3ATTfiles, to3ATTstrs, readATT

#╭───────────────────────╮
#├─ creating operations ─┤
#╰───────────────────────╯
include("create.jl")
export linearwfsa, lines2wfsa
export dictwfst, dictswfst



end # module WeightedFST
