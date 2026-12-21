<div align="center">
  <img src="LOGO.svg" alt="WeightedFST.jl" width="716">
</div>

[![Build Status](https://github.com/sonosole/WeightedFST.jl/actions/workflows/CI.yml/badge.svg?branch=master)](https://github.com/sonosole/WeightedFST.jl/actions/workflows/CI.yml?query=branch%3A) [![Coverage](https://codecov.io/gh/sonosole/WeightedFST.jl/branch/master/graph/badge.svg)](https://codecov.io/gh/sonosole/WeightedFST.jl)

# Installation 💾

```julia
pkg> add WeightedFST
```

# Supported Operations


|       Type       |                          Ops                          |
| :-----------------: | :-----------------------------------------------------: |
|   **Rational**   |                 union concat closure                 |
|     **Unary**     |           reverse invert project complement           |
|    **Binary**    |             compose intersect difference             |
| **Optimization** |       connect rmeps determinize minimize prune       |
| **Normalization** | toposort arcsort push-weight/label epsnorm sychronize |
|   **Searching**   |           shortest-path shortest-distances           |

# Quick Manual

## 1. Fundamental Principles

A Weighted Finite-State Transducer (WFST) is a weighted extension of the finite-state automaton. It carries three pieces of information per arc: **input symbol, output symbol, and transition weight**. It provides a unified framework for modeling "symbol sequence mapping + weight scoring" tasks, and serves as a core modeling tool in speech recognition, natural language processing, compiler design and other fields.

### 1.1 Weight Semirings

The weight computation of WFST is built on the algebraic structure of a **semiring**, defined as a 5-tuple:

$$
\mathbb{K} = (K, ⊕, ⊗, \bar{0}, \bar{1})
$$

Where:

- $K$: the set of weight values
- $⊕$: addition operation, commutative and associative, with $\bar{0}$ as the additive identity
- $⊗$: multiplication operation, associative, with $\bar{1}$ as the multiplicative identity
- Multiplication left- and right-distributes over addition:
  $a ⊗ (b ⊕ c) = a ⊗ b ⊕ a ⊗ c$
  $(b ⊕ c) ⊗ a = b ⊗ a ⊕ c ⊗ a$
- $\bar{0}$ annihilates multiplication: $\bar{0} ⊗ a = a ⊗ \bar{0} = \bar{0}$

Commonly used semirings in engineering:


| Semiring Type |       Addition $⊕$       | Multiplication $⊗$ | Zero $\bar{0}$ | Unit $\bar{1}$ |                 Typical Application                 |
|:-------------:|:------------------------:|:------------------:|:--------------:|:--------------:|:---------------------------------------------------:|
|   Tropical    |          $\min$          |        $+$         |   $+\infty$    |      $0$       |             Shortest path, ASR decoding             |
|    Boolean    |       $\lor$ (OR)        |   $\land$ (AND)    | $\text{false}$ | $\text{true}$  |          Regex matching, language decision          |
|      Log      | $-\log(e^{-a} + e^{-b})$ |        $+$         |   $+\infty$    |      $0$       | Probabilistic modeling (avoids numerical underflow) |

There is a user-defined Semiring package called `Dioids.jl` can be used in this WFST framework.

### 1.2 Formal Definition of WFST

A WFST can be represented as an tuple:

$$
T = (Q, Σ, Δ, \mathbb{K}, I, F, E, λ, \rho)
$$

Notation:

- $Q$: finite set of states
- $Σ$: input alphabet (finite set of discrete symbols)
- $Δ$: output alphabet (finite set of discrete symbols)
- $\mathbb{K}$: weight semiring
- $I \subseteq Q$: set of initial states
- $F \subseteq Q$: set of final states
- $E$: set of directed arcs. Each arc is written as $e = (p, a, b, w, q)$, meaning a transition from source state $p$ to destination state $q$ with input symbol $a$, output symbol $b$ and transition weight $w$. $a,b$ can be the empty symbol $\varepsilon$ (no symbol consumed/produced).
- $λ: I \to K$: initial state weight function
- $\rho: F \to K$: final state weight function

For a **complete** path $π = e_1 e_2 … e_n$ from an initial state to a final state, its total weight is:

$$
w(π) = λ(p_0) ⊗ w(e_1) ⊗ w(e_2) ⊗ … ⊗ w(e_n) ⊗ \rho(p_n)
$$

where $p_0 \in I$ is the path start and $p_n \in F$ is the path end.

For an input sequence $x$ and output sequence $y$, the mapping weight of the WFST is the sum (under semiring addition) of the weights of all matching paths:

$$
T(x,y) = \bigoplus_{π: x \to y} w(π)
$$


## 2. Typical Engineering Applications

### 2.1 Decoding Graph Construction for Automatic Speech Recognition (ASR)

WFST is the core framework of industrial-grade speech recognition engines. The acoustic model (H), context-dependency model (C), pronunciation lexicon (L) and n-gram language model (G) are each modeled as independent WFSTs, and merged layer by layer into a unified `HCLG` decoding graph through the **composition** operation. The graph is then compressed via determinization, minimization and epsilon removal.

During decoding, audio features are mapped to a **shortest path** search on HCLG (equivalent to the highest-probability text sequence). Acoustic scoring, pronunciation matching and language model scoring are completed in one pass, far more efficient than step-by-step decoding.

### 2.2 Text Correction and Word Segmentation

- **Text correction**: Spelling error patterns, candidate dictionaries and language models are modeled as WFSTs and combined into a correction decoder via composition. Given erroneous input text, an N-shortest-path search yields Top-N correction candidates.
- **Word segmentation**: A segmentation lexicon, segmentation rules and language model are built into a WFST. The optimal segmentation result is obtained by shortest-path search over the input character sequence, supporting flexible extension of new words and rules.


## 3 Normal WFST Operations

> all APIs' documentation can be found in source code, so just find more details in Julia's help mode `help?>`

### 3.1 Normalization Operations

Normalization operations adjust the symbols, weights or order of arcs to optimize structure while preserving WFST equivalence, improving the efficiency and stability of subsequent operations.

#### Push Input Label
Push input symbols on arcs as far toward the initial states as possible, so that input symbols appear earlier along a path. Essentially rearranges epsilon arcs to move non-$\varepsilon$ input symbols forward, equivalent to "early consumption" on the input side. This op optimizes matching efficiency of composition and reduces the number of intermediate states.

```julia
pushi(T::WFST, direction::String="tostart")
```

#### Push Output Label
Push output symbols on arcs as far toward the final states as possible, so that output symbols are generated later along a path. This op adapts to the output logic of generative tasks; often used together with input pushing to regularize symbol distribution along paths.

```julia
pusho(T::WFST, direction::String="tostart")
```

#### Push Weight
Redistributes weights along paths based on semiring arithmetic and a potential function; it is an equivalent transformation that preserves the total weight of all paths. Formula: Given a potential function $ϕ: Q \to K$, the transformed arc weights, initial weights and final weights satisfy:

  $$
  \begin{align*}
  w'(e) &= ϕ(p)^{-1} ⊗ w(e) ⊗ ϕ(q) \quad ∀ e=(p,a,b,w,q) \\
  λ'(q) &= λ(q) ⊗ ϕ(q) \quad ∀ q \in I \\
  \rho'(q) &= ϕ(q)^{-1} ⊗ \rho(q) \quad ∀ q \in F
  \end{align*}
  $$

When $ϕ(q)$ is set to "the shortest path weight from $q$ to all final states", this is **final-state pushing**, concentrating weights at final states; the reverse is initial-state pushing. This op unifies weight distribution, avoids numerical drift, and improves stability of subsequent determinization and minimization.

```julia
pushw(T::WFST, direction="tostart"; atol::Real=0, rtol::Real= atol>0 ? 0 : 1e-2)
```

#### Sort Arcs
Sorts outgoing arcs of each state according to a specified rule (lexicographic order of symbols, ascending weight, etc.). This op accelerates operations that require symbol matching such as composition and determinization, and reduces the time complexity of finding matching arcs.

```julia
arcsort!(T::WFST; by::Function=weight, rev::Bool=true)
```

#### Sort Topologically
Performs topological sorting on states of an acyclic WFST, so that all arcs go from earlier states to later states in the order. This op eables sequential execution of dynamic programming algorithms (e.g. shortest path, weight pushing) without iterative convergence, greatly improving computation efficiency for acyclic WFSTs.

```julia
levelsort(T::WFST{N}) -> sorted::Vector{Vector{N}}
```

### 3.2 Rational Operations

Rational operations are the weighted extension of Kleene operations on regular languages, and form the basis of WFST expressive power for constructing complex sequence mappings. Operations suffixed with `!` are **in-place operations**, which modify the original WFST object directly without extra copying.

#### Kleene Star Closure
Representing zero or more self-concatenations of the original WFST. Implementation adds a global initial/final state and connects original final states back to the original initial states via epsilon arcs, enabling looping. Weight formula:

$$
  ⟦T^*⟧(x,y) = \bigoplus\limits_{n=0}^{+∞} ⟦T⟧^n(x,y)
$$

This op builds repeatable patterns, such as word repetition and phoneme loops in language models.

```julia
star(T::WFST)
star!(T::WFST)
```
#### Kleene Plus Closure
Representing one or more self-concatenations of the original WFST, weight formula:

$$
  ⟦T^+⟧(x,y) = \bigoplus\limits_{n=1}^{+∞} ⟦T⟧^n(x,y)
$$

This op builds repeating patterns that appear at least once; a basic component of regular operations.

```julia
plus(T::WFST)
plus!(T::WFST)
```
#### Union
Contains strings in $T₁$ and $T₂$, weight formula:

$$
⟦T_1 + T_2⟧ (x,y) = ⟦T_1⟧(x,y) + ⟦T_2⟧(x,y)
$$

```julia
union(T₁::WFST, T₂::WFST)
```


#### Concat
Contains strings in $T₁$ followed by $T₂$, weight formula:

$$
⟦T_1 ⊗ T_2⟧ (x,y) = \underset{x=x1x2,\ y=y1y2}{\Large \bigoplus} ⟦T_1⟧(x_1,y_1) ⊗ ⟦T_2⟧(x_2,y_2)
$$

```julia
cat(T₁::WFST, T₂::WFST)
```

### 3.3 Unary Operations

Unary operations take a single WFST as input and output a new equivalent or transformed WFST, used to reverse mapping direction, extract substructures, etc.

#### Invert
Swaps the input symbol and output symbol of every arc; initial/final states and weights remain unchanged. Formal: For any arc $e=(p,a,b,w,q)$, the inverted arc is $e'=(p,b,a,w,q)$ , weight formula:

$$
⟦T^{-1}⟧(x,y) = ⟦T⟧(y,x)
$$

This op reverses an "input→output" mapping to "output→input"; for example, turning a generative model into a recognition model, or adjusting matching direction in composition.

```julia
invert(T::WFST)
swapio(T::WFST)
```

#### Project
Converts a WFST into a weighted acceptor (identical input and output symbols). Two modes:

  - Input projection: replaces output symbol of every arc with its input symbol, extracting the input language of the WFST, weight formula: $⟦A⟧(x)=\bigoplus\limits_{y}⟦T⟧(x,y)$
    ```julia
    iiproj(T::WFST)
    iiproj!(T::WFST)
    ```
  - Output projection: replaces input symbol of every arc with its output symbol, extracting the output language of the WFST, weight formula: $⟦A⟧(y)=\bigoplus\limits_{x}⟦T⟧(x,y)$
    ```julia
    ooproj(T::WFST)
    ooproj!(T::WFST)
    ```
This op analyzes input-side or output-side language properties independently, e.g. deciding whether a string belongs to the corresponding language.

#### Reverse
Reverses the direction of all arcs, swaps initial and final states, and swaps initial and final weights. Formal: Original arc $e=(src,a,b,w,dst)$ becomes $e'=(dst,a,b,w,src)$ after reversal; original initial states become final states and vice versa, weight formula:

$$
⟦\tilde{T}⟧(x,y) = ⟦T⟧(\tilde{x},\tilde{y})
$$

This op is used to compute shortest paths from final states to initial states, supports bidirectional search algorithms, and is also used for connectivity analysis.

```julia
reverse(T::WFST)
```

#### Complement
Computes the complement of the input language of a WFST (well-defined only for deterministic weighted acceptors). Typically first determinizes the WFST, then adds failure paths covering all unmatched symbols with weight equal to the semiring $\bar{0}$. This op is used in set difference, anomaly pattern matching and other scenarios.

```julia
complement!(B::WFST{N,I,O,W}, Aᵢ::Set{I}=Set{I}()) where {N <:Integer,I,O,W}
complement(B::WFST{N,I,O,W}, Aᵢ::Set{I}=Set{I}()) where {N <:Integer,I,O,W}
```

### 3.4 Binary Operations

Binary operations take two WFSTs as input and output a merged WFST; they are the core of multi-level modeling and layer-by-layer composition in WFST.

#### Compose : $X ∘ Y$
Matches the output of the first WFST with the input of the second WFST, producing a new WFST whose input is the input of X and output is the output of Y, with weights equal to the semiring product of the two weights. Formal definition: Given $X = (Q_X, Σ, Γ, \mathbb{K}, I_X, F_X, E_X, λ_X, \rho_X)$ and $Y = (Q_Y, Γ, Δ, \mathbb{K}, I_Y, F_Y, E_Y, λ_Y, \rho_Y)$, the composition $X \circ Y$ satisfies:

  - State set: $Q = Q_X × Q_Y$ (state pairs)
  - Initial states: $I = I_X × I_Y$, initial weight $λ((q_x,q_y)) = λ_X(q_x) ⊗ λ_Y(q_y)$
  - Final states: $F = F_X × F_Y$, final weight $\rho((q_x,q_y)) = \rho_X(q_x) ⊗ \rho_Y(q_y)$
  - Arc set: if $e_x=(p_x,a,b,w_x,q_x) \in E_X$ and $e_y=(p_y,b,c,w_y,q_y) \in E_Y$, then there exists an arc $((p_x,p_y), a, c, w_x ⊗ w_y, (q_x,q_y))$

Weight formula:

$$
⟦ X ∘ Y ⟧ (x,z) = \bigoplus_{y} ⟦ X ⟧(x,y) \otimes ⟦ Y ⟧(y,z)
$$

This op cascades multi-level models, e.g. layer-by-layer H→C→L→G composition in speech recognition; one of the most core WFST operations.

```julia
compose(T₁::WFST, T₂::WFST, Φ::FILTER) # for WFSTs with epsilon labels
compose(T₁::WFST, T₂::WFST)            # for epsilon-free WFSTs.
```

#### Intersect : $X ∩ Y$
Takes two weighted acceptors and outputs the set of strings accepted by both, with weights equal to the semiring product of the two weights. Essentially a special case of composition (input and output symbols are identical for both acceptors). This op fuses multiple constraints, e.g. filtering sequences that satisfy both lexicon rules and a language model, weight formula:

$$
⟦ X ∩ Y ⟧ (x) = ⟦ X ⟧(x) \otimes ⟦ Y ⟧(x)
$$

```julia
intersect(T₁::WFST, T₂::WFST; isfsa::Bool=true)
```

#### Difference : $X - Y$
Takes two weighted acceptors and outputs the set of strings accepted by X but not by Y. Implemented via complement and intersection: $X - Y = X ∩ \text{complement}(Y)$. This op filtering illegal sequences, excluding existing patterns, etc,  weight formula:

$$
⟦ X - Y ⟧(x) = ⟦ X ∩ \bar{Y} ⟧(x)
$$

```julia
difference(A::WFST, B::WFST)
difference!(A::WFST, B::WFST)
A - B
```

### 3.5 Search Operations

Search operations compute path weights and symbol sequences on a WFST based on dynamic programming and shortest-path algorithms, and are the core of decoding and inference stages.

#### Shortest Distances in Epsilon Closure
Computes the shortest weight (in the semiring sense) reachable from each state via pure epsilon paths on the epsilon-edge subgraph. Usually converges iteratively based on Dijkstra or BFS. Formula: For state $q$, its epsilon-closure shortest distance is

$$
  d_ε[q] = \bigoplus_{π ∈ \text{ε-paths}(q)} w(π)
$$

where $\text{ε-paths}(q)$ is all paths starting from $q$ and traversing only epsilon edges. This op is a basic component of epsilon removal and composition; used to skip empty symbols and compute effective transitions directly.

```julia
iepsdists(T::WFST{N,I,O,W}, src::N) # for input epsilon closure
oepsdists(T::WFST{N,I,O,W}, src::N) # for output epsilon closure
```


#### Shortest Distances
Computes the best path weights from the a state to each state, implemented via dynamic programming.

$$
  d[q] = \bigoplus_{π ∈ \text{paths}(q)} w(π)
$$

```julia
dists(T::WFST{N}, p::N) # from state p to all states
dists(T::WFST)          # from start states to all states.
```

#### N-Sortest Paths
On top of N shortest distances, backtracks to restore complete path information, outputting the top-N full paths from initial to final states, including input sequence, output sequence and total weight. This op final decoding output, e.g. N-best recognition results in speech recognition, candidate sentence output in text correction.

```julia
topk(T::WFST{N,I,O,W}, k::Int) # returns the top-k paths with weights
```

### 3.6 Optimization Operations

Compress the number of states and arcs while preserving WFST equivalence, reducing storage overhead and improving computation efficiency.

#### Connect
Removes all redundant states and arcs that are "unreachable from initial states" or "cannot reach final states". Implemented via two traversals: forward traversal from initial states to find reachable states, reverse traversal from final states to find states that can reach final states, keep the intersection. This op quickly removes invalid nodes, reduces WFST size, and serves as a preprocessing step for other optimization operations.

```julia
connect(T::WFST)
```

#### Minimization
Merges all equivalent states (states from which all paths to final states have exactly the same symbols and weights), yielding the equivalent WFST with the fewest states. Requires the WFST to be deterministic, unambiguous and over a divisible semiring. This op greatly compresses WFST size, reduces memory usage, and speeds up decoding.

```julia
min(T::WFST)
```

#### Determinization
Converts a non-deterministic WFST into an equivalent deterministic WFST, where each state has at most one outgoing arc per input symbol. Based on weighted subset construction, each new state corresponds to a weighted subset of original states.
Note: Not all WFSTs are determinizable (e.g. those with non-converging epsilon cycles); acyclic WFSTs over the tropical semiring are always determinizable. This op eliminates ambiguity, reduces state count, and is a prerequisite for minimization, complementation and other operations.

```julia
tdet(T::WFST) # for WFST
adet(T::WFST) # for WFSA
```

#### Remove Epsilon
Eliminates all epsilon edges (edges where both input and output are $\varepsilon$) from the WFST. Directly connects start/end points of non-epsilon edges via epsilon-closure computation and merges path weights, yielding an equivalent epsilon-free WFST. This op simplifies WFST structure, improves efficiency of determinization, composition and other operations; a standard step in industrial WFST optimization.

```julia
rmeps(T::WFST) # may keep some redundant states
xeps(T::WFST)  # no redundant states
```

#### Remove Ambiguity
Resolves WFST ambiguity, so that any input sequence corresponds to at most one optimal path (unique output and weight). Usually implemented via a combined pipeline of **determinization + weight pushing + minimization**. This op guarantees uniqueness of input-to-output mapping and avoids multi-candidate ambiguity during decoding.

```julia
rmambiguity(T::WFST)
```

### 3.7 Pretty Showing Operations

Visualization output operations that convert WFST structure into standard graph language formats for debugging, documentation and structural analysis.

#### Output/save DOT lang format string in depth/line/topology order
Converts the WFST into a Graphviz DOT format string, supporting three state ordering modes: depth-first, breadth-first (linear) and topological order. Arc labels follow the format `input:output/weight`; initial and final states have special markers.

```julia
dot(wfst::WFST;
    label::String="WFST",
    keepone::Bool=true,
    keepsame::Bool=true,
    digits::Int=2,
    bgcolor::String="white",
    boxcolor::String="transparent",
    startcolor::String="gold",
    finalcolor::String="pink",
    edgefont::String="Georgia",
    nodefont::String="Georgia",
    splines::String="spline") -> dotstr::String
```

We can use `ShowDOT` package to dispaly `dotstr` in a terminal or vscode or notebooks(jupyter and pluto).

#### Output mermaid lang format string
Converts the WFST into Mermaid state-diagram syntax, which can be directly embedded in Markdown documents, web pages and other environments supporting Mermaid rendering.
*API*:

  ```julia
    mermaid(T::WFST{N,IL,OL,W}; 
            rankdir::String="LR",
            keepone ::Bool=true,
            keepsame::Bool=true,
            digits::Int=2) where {N,IL,OL,W} -> mermaid_str::String
  ```

## Creating Operations

WFST construction interfaces that support fast instantiation of WFST objects from various text formats.

### Create WFST via AT&T WeightedFST Format Files
Parse and constructe WFSTs from AT&T WeightedFST format files like:

```c
0 1 a x .5
0 1 b y 1.5
1 2 c z 2.5
2 3.5
```

The text format defines one arc per line `(source-state, destination-state, input-symbol, output-symbol, weight)`, with initial state at the first line, final states and their weights paired at the end lines. 

```julia
readATT(file::String, ::Type{W}; eps::String="<eps>", dlm::String="\t") where W
```

Also we can write a WFST into AT&T WeightedFST format files with:

```julia
to3ATTfiles(T::WFST;
            fstfile::String,
            isymsfile::String,
            osymsfile::String,
            eps::String="<eps>")
```

Convert `T` into 3 AT&T WeightedFST format files with paths and names specified by `fstfile`, `isymsfile` and `osymsfile`. `eps` is specified for epsilion label which is the empty string indeed.

### Create a Linear WFST
```julia
linearwfsa(text::String; dlm::String=" ", wtype::DataType=Float64)
```

returns a linear **WFSA** by the labels in `text`, like
```
    Ⓢ ──t₁/1──►○──t₂/1──►○─···─►○──tₙ₋₁/1──►○──tₙ/1──►Ⓔ
```
where $tᵢ ∈ \rm{text}, i = 1...n$

### Create a Multiple Linear WFST
```julia
lines2wfsa(src::String; wtype::DataType=Float64)
```

returns a **WFSA** described in each line of `src`, where `src` could be a file in txt format or a mutiple line string. The returned WFSA is like:
```c
    〇──I/1──►○──have/1──►○──many/1──►○──dreams/1──►◉
    ├───How/1──►○──are/1──►○──you─►○──doing/1──►◉
    ╰───Can/1──►○──AI/1──►○──dream─►○──digital/1──►○──sheep/1──►◉
```
### Create Dict WFST
```julia
dictwfst(text; wtype::DataType=Float64)
```

creates a WFST for a dict of one word, where `wtype` is the data type of WFST's weight. The returned WFSA is like `〇──it:it/1──►○──t:ϵ/1──►◉`

```julia
dictswfst(src::String; wtype::DataType=Float64)
```

creates a dict WFST from `src` recording mutiple words and corresponding pronunciations. where 
`src` could be a file in txt format or a mutiple line string. The returned WFSA is like
```
    〇──it:it/1──►○──t:ϵ/1──►◉
    ╰───s:stop/1──►○──t:ϵ/1──►○──aa:ϵ/1─►○──p:ϵ/1──►◉
```
