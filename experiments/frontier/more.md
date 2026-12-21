## Assistant

Saved the previous discussion separately in [BOUNDARY_RELATIONS.md](BOUNDARY_RELATIONS.md), including the experimental statistics, algorithmic ideas, and reproducible diagnostic programs.

## 1. Unrolling the knightships

**Yes, there is a remarkably conspicuous shared motif.** And the more interesting finding is that its presence appears to be associated with a substantially greater number of possible continuations.

Both supplied RLEs move by \((-1,-2)\) in six generations. I used the quotient-lattice coordinates

\[
\boxed{u=2x-y,\qquad v=2x+2y+t}
\]

These are invariant under the spaceship's space-time translation. The horizontal coordinate is perpendicular to the direction of travel, and advancing physical time increases the vertical coordinate by one.

| | Sir Robin | Sprayer |
|---|---:|---:|
| Original dimensions | 31 × 79 | 80 × 178 |
| Original population | 282 | 608 |
| Unrolled dimensions | 54 × 204 | 97 × 488 |
| Unrolled population | 1,767 | 3,780 |
| Verification | Passed | Passed |

I verified the six-generation translation, reconstructed all six physical phases from the unrolled grids, and independently checked every Life equation on the quotient lattice, including possible births outside the occupied region.

[Sir Robin — unrolled text](experiments/knightships/sir-robin.txt) · [Sprayer — unrolled text](experiments/knightships/sprayer.txt) · [Full-resolution comparison](experiments/knightships/lattice.png)

![Unrolled knightships with matching motifs highlighted](experiments/knightships/lattice.png)

## 2. The shared motif

This exact 9 × 5 arrangement occurs **once in Sir Robin and three times in Sprayer**.

```text
.*.***...
********.
*.*.****.
..*.****.
.*.*...**
```

That's 27 live and 18 dead cells, all matching exactly, without reflection, rotation or wildcards.

| Occurrence | Lattice coordinates |
|---|---:|
| Sir Robin | (3, 8) |
| Sprayer A | (17, 23) |
| Sprayer B | (−5, 94) |
| Sprayer C | (−51, 318) |

The latter two occurrences are particularly interesting because they're partway down Sprayer's body, forming new local leading edges.

![Four occurrences of the same motif](experiments/knightships/motif.png)

I also exhaustively scanned translated matching rectangles between the two ships. The largest match by live-cell count contains **32 live cells in an 11 × 8 rectangle**, associated with Sprayer B and Sir Robin's nose.

## 3. Is the motif actually preferred, or simply forced?

This is where it gets interesting.

I used a local SAT enumeration to investigate what other arrangements could have occupied each of those four positions.

I fixed the preceding eight rows, the first row of the motif, and its immediate horizontal surroundings through the remaining four rows. I then allowed the interior and subsequent rows to vary, enforcing all complete Life equations within a 32-column box.

The following table counts distinct possible fillings of the original 9 × 5 rectangle as we require increasingly deep continuations.

| Lookahead horizon¹ | Sir Robin | Sprayer A | Sprayer B | Sprayer C |
|---|---:|---:|---:|---:|
| 7 | 104 | 104 | 104 | 52 |
| 10 | 45 | 55 | 22 | 22 |
| 14 | 1 | 11 | 9 | 13 |
| 18 | 1 | 11 | 8 | 12 |
| 22 | 1 | 11 | 8 | 12 |
| 26 | 1 | 11 | 8 | 11 |

¹ Measured from the first row of the motif.

Sir Robin's instance becomes forced. **None of the three Sprayer instances does.**

There are numerous locally valid alternatives.

## 4. The motif with the most continuations wins every time

I went one step further and enumerated every distinct 9 × 9 extension of each permissible 9 × 5 filling, subject to the 18-row horizon.

| Location | Extensions of observed motif | Best alternative | Total extensions | Observed share |
|---|---:|---:|---:|---:|
| Sir Robin | 39 | — | 39 | 100% |
| Sprayer A | **830** | 247 | 1,539 | 53.9% |
| Sprayer B | **333** | 17 | 377 | 88.3% |
| Sprayer C | **179** | 44 | 297 | 60.3% |

**In every case, the actual motif is the one admitting the greatest number of distinct continuations.**

At Sprayer B, it admits almost twenty times as many as its nearest competitor.

I repeated the comparison with a shallower horizon of 14 rows. The same motif ranked first at every location again.

## 5. What this means for the original speculation

I think your recollection is pointing toward something quite real.

There are three distinguishable properties of a local configuration:

1. **Validity** — whether it satisfies the immediate CA equations.
2. **Extensibility** — how many different ways it can continue consistently.
3. **Global utility** — whether those continuations can ultimately participate in a completed spaceship.

The second property is measurable locally, and the observed motif exhibits it exceptionally strongly.

There is an important statistical qualification. If we chose uniformly among the locally valid fillings at the three Sprayer locations, the probability of selecting the same particular motif would be \(1/1056\). If instead we sampled uniformly among their distinct 9 × 9 extensions, that probability would rise to roughly **29%**.

Neither is a formal significance test. We selected the motif after examining the ships, and the occurrences aren't necessarily independent. The evidence establishes a strong local extensibility advantage. Establishing additional global preference would require a larger sample of independent searches.

But this suggests a very practical way to implement the original idea.

**Learn which literal motifs have unusually high continuation multiplicity, conditional on their surroundings.**

A search program could discover such motifs from relatively shallow partial searches, well before finding any complete spaceship. It could preferentially extend through them, compile their associated boundary relations, and reuse those relations whenever the motif recurs elsewhere. Exhaustiveness would be preserved by retaining the less promising alternatives.

That would give us a connection between the two notions of motif we've been discussing. The literal arrangements are recognizable, recurring physical structures. Their boundary relations explain why those structures are useful computationally.

I've saved the complete investigation, including the original RLEs, unrolled grids, figures, SAT enumeration, and individual alternative-filling counts in [experiments/knightships/README.md](experiments/knightships/README.md). The production solver remains unchanged.


## Assistant

The biggest conceptual change is that **we're back to searching row by row, but doing something resembling slice-based elimination inside each row decision.** The two techniques operate at different scales.

## 1. What is a choice?

In the old solver, extending by one row meant extending every surviving two-column history, checking compatibility between neighboring slices, and retaining the supported histories.

In the new solver, a **choice** is an attempt to append one particular complete flattened row to one particular prefix.

For odd-symmetric width 29, that means choosing a 15-bit integer representing the center cell and the 14 cells on one side.

| Old solver | New solver |
|---|---|
| Slice leaf | History of two adjacent columns, with no direct new equivalent |
| Compatible path across slices | One concrete prefix |
| Extension | Advance the entire frontier by one flattened row |
| Choice | Attempt one complete row on one prefix |
| Kept choice | A child prefix that passes local consistency tests |
| Exhausted frontier | All branches of the DFS have failed |

The old solver could implicitly represent enormous numbers of concrete prefixes. The new solver visits concrete prefixes individually, so its success depends critically on **how few it needs to visit**.

## 2. What order does it search in?

For 3c/7, the unrolled row index is

\[
i=7y+3t.
\]

Consequently the physical phase order as we advance through consecutive flattened rows is

```text
0  5  3  1  6  4  2  |  0  5  3  1  6  4  2  | ...
```

The search is depth-first. At each step, the immediate equation for a proposed row is

\[
F(r_{i-14},r_{i-7},r_i)=r_{i-4}.
\]

The last 14 committed rows contain the complete historical information needed to continue.

However, the solver also maintains information about the next seven unknown rows. This is where most of the interesting improvement comes from.

## 3. The projected cycle

Call the seven future rows \(X_0,\ldots,X_6\).

Following physical time through these rows gives the cycle

```text
X₀ → X₃ → X₆ → X₂ → X₅ → X₁ → X₄ → X₀
```

Three of these variables can be eliminated from the explicit representation.

```text
X₀ ──────→ X₃
 ↑          │
via X₄    via X₆
 │          ↓
X₁ ←────── X₂
    via X₅
```

We therefore maintain just **four explicit lists of possible complete rows**. The other three rows are represented implicitly by compatibility relations.

For instance, checking whether two explicit values are compatible through an omitted row amounts to asking whether

\[
\exists U,Y:\quad F(M,X,U)=Y,\qquad F(A,B,Y)=Z.
\]

This is a small, localized constraint satisfaction problem.

When we commit \(X_0\):

- Its possible successors are checked.
- The previously implicit \(X_4\) becomes explicit.
- Unsupported values are removed around the cycle.
- The window advances by one row, reusing unchanged lists.

If any required list becomes empty, the choice is rejected immediately.

This is much closer to the original boundary-relations idea than ordinary DFS lookahead. We carry information about families of possible futures forward, without constructing those futures individually.

## 4. Where does the speed come from?

There are three main sources.

**First, stronger elimination before branching.** The solver can rule out a row because of a contradiction several physical phases away, without explicitly choosing any of the intervening rows.

**Second, spatial decomposition within those compatibility tests.** At width 29 the 15 independent cells are divided into groups of 6, 3 and 6. The outer groups communicate through small sets of overlap assignments. The middle group joins them using precomputed 16 × 16 bit matrices.

This recovers some of the locality advantage that made slicing so effective originally.

**Third, incremental computation.** Advancing the cut changes only a small portion of the constraint system. Unchanged lists are inherited from ancestor frames, and propagation stops when nothing further changes.

The recent low-level optimizations improved throughput by another 14.5% against the earlier arithmetic with identical eliminations.

Interestingly, global rolling-state deduplication has contributed essentially nothing to this particular result. We check for repeated windows along the current branch, and the entire width-27 search recorded **zero loop eliminations**.

Also, the adaptive ending policy we developed earlier is only relevant to bounded searches. This particular unbounded 3c/7 search uses chronological ordering throughout.

## 5. What is a part?

A part is considerably simpler than an old partition.

The old partitioner selected a slice and divided its surviving column histories into intervals, generally because the frontier was becoming too large.

For width 29, the new solver starts with 32,768 possible first rows. Initial consistency propagation leaves **287 nonzero candidates**. These are distributed round-robin into 32 parts.

Each part therefore owns eight or nine possible first rows and all their descendants.

| Mechanism | Scheduling |
|---|---|
| Parts | Fixed before searching |
| Branches within a part | Dynamically distributed among 16 workers |
| Idle workers | Receive untried siblings from busy workers |
| Checkpoints | Save remaining branches every three minutes |

The parts are exhaustive and disjoint. They are extremely unequal in cost, though. At width 27 the median part took 4.92 seconds and the largest took 1,229 seconds.

**Part number is consequently a poor progress indicator.** Throughput and total choices are more informative.

## 6. Is this still exhaustive?

Yes, for the existence question. Every actual spaceship supplies a consistent assignment to all seven future rows, including those represented implicitly. Consequently none of the compatibility tests can eliminate its continuation. The DFS eventually tries every surviving value.

The conceptual tradeoff is that we've exchanged the old solver's global sharing of column histories for much stronger, reusable local reasoning about complete rows.

I think that is the most interesting outcome of these experiments.

[Detailed algorithm and completeness arguments](ADAPTIVE_SEARCH.md)

## Assistant

Yes. In fact, I think **a genuinely hybrid search is probably the most promising direction for the next substantial algorithmic improvement**. I would approach it somewhat differently from how we originally approached the boundary configuration problem.

The interesting question is whether we can retain the locality and incremental computation of the new row search while recovering the ability of slices to operate on exponentially many possibilities simultaneously.

## 1. What the experiments have taught us

There are several results that I think are particularly informative in retrospect.

| Experiment | Result | Implication |
|---|---|---|
| Deduplicating complete rolling windows on the original five benchmarks | Zero witnessed duplicates at the tested cuts | Exact global deduplication has limited opportunities there |
| Grouping rolling configurations into implicit families | Up to 68× fewer queue entries, yet substantially slower | Maintaining a general implicit representation can consume all its benefits |
| Retaining conditional lower rows at 3c/8 | 10.5× fewer choices, 1.91× faster | Correlations between local possibilities are extremely valuable |
| Adaptive nonchronological row ordering | Relatively modest improvements | Changing the order alone probably isn't enough |
| Four-row boundary relations | 117,956 input keys collapsed to 1,497 distinct relations | Local computations have enormous potential for reuse |
| HighLife 3c/7 odd widths 21–27 | Approximately 8–9× more choices per additional independent bit | The row engine still has a serious width-scaling problem |

The last observation concerns me most. Our current row search is extremely fast at what it does, but the exponential dependence on width is brutal.

Sources are in [BOUNDARY_SEARCH.md](BOUNDARY_SEARCH.md), [ADAPTIVE_SEARCH.md](ADAPTIVE_SEARCH.md) and the [alternative graph experiments](experiments/boundary-relations/OTHER_GRAPHS.md).

## 2. The current row engine is already a primitive hybrid

Consider what we're actually doing at 3c/7.

We have a known rolling rectangle and a collection of possible future rows, with constraints connecting them in physical time order.

Schematically,

```text
       X0 ─── X3 ─── X6
       │              │
       X4             X2
       │              │
       X1 ─── X5 ─────┘
```

Some of these rows are implicit. Some are represented by explicit lists of supported values. After making a decision, we update only the affected constraints.

Even our optimized `through()` operation is effectively a tiny slice calculation. It eliminates intermediate rows by combining spatial segments, matching overlaps and intersecting compatibility matrices.

The distinction is that we currently decide **in advance** which rows to represent explicitly, which to eliminate, and where to perform the spatial decomposition.

I think we should generalize that.

## 3. My preferred idea — adaptive representation of row domains

Suppose a future row has 15 free bits and 8,000 possible values.

The current engine can represent that as a list of 8,000 integers. Alternatively, we could represent the same set as a small graph across the width.

```text
          columns →

          0   1   2   3   4   5   6   7

          ○───○───○───○───○───○───○───○
           ╲ ╱ ╲ ╱     ╲ ╱ ╲ ╱     ╲ ╱
            ○───○───────○───○───────○
```

Every path represents a possible row. Shared prefixes and suffixes are represented once.

For a single inverse Life equation, this representation is particularly natural. Given two known rows and a known output,

\[
F(A,B,X)=C,
\]

the possibilities for \(X\) form a regular language. A spatial scan needs to remember only the previous two bits of \(X\), giving at most four overlap states per position before incorporating additional constraints.

That is potentially a massive difference between enumerating \(2^w\) possibilities and representing them with \(O(w)\) storage.

The difficulty comes when several such constraints interact. The representation can grow exponentially again.

**That growth is precisely what I would make adaptive.**

Allow each domain to take whichever representation is currently cheapest.

| Situation | Representation |
|---|---|
| One possible row | Concrete integer |
| Few possible rows | Explicit sorted list |
| Moderate dense domain | Bitset |
| Many possibilities with simple spatial structure | Layered graph |
| Several strongly correlated rows | Joint slice relation |
| Joint relation becoming too expensive | Branch on a selected variable |

The normal search would continually move between these representations.

The existing row algorithm becomes one extreme of this method. The traditional slice algorithm becomes another.

## 4. The more interesting possibility — branching on fragments

Once we have this representation, why should choosing a complete row be the fundamental operation?

Suppose the unknown future looks roughly like this, where `?` represents an unresolved cell.

```text
       0123456789abcdef
 X0    000??????0000000
 X1    00????????????00
 X2    0000011000000000
 X3    0000??????000000
 X4    000???????????00
 X5    00000????0000000
 X6    00????????????00
```

Currently we might enumerate every supported value of X0.

Instead, suppose the following small region is particularly strongly coupled.

```text
       0123456789abcdef
 X0    000??[???]0000000
 X1    00???[???]??????00
 X2    00000[110]00000000
 X3    0000?[???]??000000
 X4    000??[???]?????00
```

We could compile the joint possibilities of those cells, propagate their consequences, and branch on one of their boundary assignments.

This would allow us to exploit situations where:

- A small spatial region determines much of a future row.
- Two distant regions of a row are almost independent.
- Several individually unconstrained rows become highly constrained when examined together.
- A particular part of a prospective spaceship is responsible for most of the uncertainty.

In particular, an almost-independent left and right component is disastrous for explicit whole-row enumeration. If there are 100 possibilities on each side, we get 10,000 combinations. A suitable slice representation might carry roughly 200 possibilities plus their interface.

We should postpone forming that Cartesian product until something actually requires it.

## 5. A concrete first experiment for 3c/7

I think there's a particularly accessible experiment that doesn't require building the general machinery yet.

Consider the following physical-time dependencies at the current cut, using flattened row offsets.

```text
       Z(1) ──→ M(4) ──→ x(0) ──→ Y(3)
       Q(8)     N(11)    U(7)
       R(15)
```

The necessary equations include

\[
\begin{aligned}
M &= F(B_1,Z,Q),\\
x &= F(A_4,B_4,M),\\
N &= F(Z,Q,R),\\
U &= F(B_4,M,N),\\
Y &= F(B_0,x,U).
\end{aligned}
\]

Here the \(A_i,B_i\) are known historical rows.

Our current projected 3c/7 search checks substantial portions of this structure. However, local support for adjacent links can use mutually incompatible assignments of the lower rows.

We could construct two relations:

- Which \(N\) can the left-hand calculations produce?
- Which \(N\) can the right-hand calculations accept?

Then intersect them.

The obvious implementation with explicit row lists could be expensive. Instead, **compute the intersection using a spatial slice through these equations**, existentially eliminating \(Q,R,U\) as we go.

We wouldn't even have to start with an exact full-width intersection. We could initially project both relations onto four or six consecutive bits of \(N\) and compare 16-bit or 64-bit masks.

A disjoint pair of masks proves impossibility immediately. An overlapping pair permits further investigation.

This is especially appealing because the analogous stronger consistency calculation at 3c/8 already gave us a substantial improvement, and our current 3c/7 projected search lacks that particular strengthening.

I would test this first.

## 6. A general formalization

I think the mathematical object we've been looking for is a **dynamically partitioned constraint graph with bounded variable elimination**.

Let a region \(R\) have interior variables \(I_R\) and boundary variables \(B_R\). Its representation is

\[
T_R(B_R)=
\exists I_R\;
\bigwedge_{c\in R}c.
\]

This is the original boundary relation idea, with an additional capability. At any point the solver can choose among four operations.

1. **Join** two neighboring relations to expose an otherwise hidden contradiction.
2. **Project** variables whose remaining constraints are fully accounted for.
3. **Split** a domain into disjoint cases when its representation becomes expensive.
4. **Relax** an expensive relation into cheaper necessary conditions, retaining the original equations for subsequent enforcement.

The adaptive objective is to minimize the expected cost of establishing whether a continuation exists.

There is a useful continuum here.

```text
Complete explicit row search
           │
Explicit rows with implicit neighboring rows
           │
Explicit rows with spatially factored domains
           │
Small joint relations on selected future regions
           │
Irregular frontier of joined relations
           │
Complete slice search
```

We are currently somewhere around the second level.

The fourth level is where I suspect the most interesting opportunities lie.

### Why this remains exhaustive

Every genuine spaceship supplies a consistent assignment to every boundary encountered.

- Exact joins preserve that assignment.
- Existential projection preserves its remaining variables.
- Exhaustive splitting places it in at least one child.
- Sound relaxation preserves it, possibly alongside spurious assignments.

We must retain enough information to enforce any relaxed constraints eventually, and verify complete witnesses against the original CA equations.

For unbounded searches, I would initially retain the existing chronological rolling-window framework as the outer search. That preserves our current termination argument while allowing arbitrary local computation inside the lookahead region.

## 7. How I would make it adaptive

One lesson from our experiments is that minimizing surviving candidates is a poor proxy for minimizing runtime.

At 3c/8 we managed to eliminate roughly 90% of choices and gained less than a factor of two in speed. Some more aggressive ending calculations actually slowed things down.

I would therefore use a small collection of competing operations and measure their value directly.

For example, occasionally sample a node and compare:

- Ordinary projected row propagation.
- Stronger joint propagation.
- Spatially factored propagation.
- Branching on a smaller row domain.
- Branching on a spatial fragment.

Measure the computation invested and the subsequent subtree work avoided, with capped replay as in the adaptive ending scheduler.

The policy could condition on quantities such as domain sizes, spatial entropy, number of distinct boundary masks, observed fan-out and recent rejection rates.

The important part is that all these decisions affect performance alone. A badly trained policy should still give the right answer.

## 8. Is it worth pursuing?

My ranking would be:

| Direction | Potential | Implementation risk |
|---|---|---|
| Stronger local slice relations inside row propagation | High | Low–medium |
| Implicit spatial representation of large row domains | Very high | Medium |
| Adaptive branching on row fragments | Very high | High |
| General irregular boundary with arbitrary elimination order | Potentially transformative | Very high |
| Switching wholesale between current row and slice engines mid-search | Moderate | High |
| General global decision diagram of rolling rectangles | Low given previous results | Very high |

I would particularly avoid starting with wholesale conversion between the two existing engines. Converting a large slice frontier into individual rolling rectangles can immediately destroy its compression, and reconstructing a useful slice frontier from unrelated DFS branches has the opposite difficulty.

**The most promising hybrid would use slice computations as a primitive inside the row search, then progressively remove the requirement that rows ever be materialized in full.**

Ultimately, the benchmark I would care about is whether we can change the observed width multiplier from approximately 8–9× per independent bit to something like 4–5×. Even if that costs a factor of two in raw processing speed, it would become enormously worthwhile at larger widths.

That multiplier is an aspiration, of course. We haven't measured the proposed hybrid yet. But I think the previous experiments provide considerably more justification for pursuing it than we had when we first started discussing motifs.


## Assistant

I think the breadth-first requirement actually makes the theoretical problem more interesting, and considerably better defined.

The question becomes **how to represent the set of all reachable boundaries, and how to choose which correlations within that set are worth maintaining explicitly**.

Your center-slice experiment is a useful starting point. You were effectively conditioning the search on a separator that made the remaining problem decompose into two relatively independent problems. The generalization I have in mind would allow the solver to discover and choose separators like that dynamically.

## 1. What I mean by projected

Let me clear this up first, because it is fairly central to the idea.

Suppose we have three unknown rows \(X,Y,Z\), with constraints

\[
R(X,Y),\qquad S(Y,Z).
\]

We could maintain all three sets of possible rows, together with both compatibility relations.

Alternatively, we could eliminate \(Y\) and compute the relation

\[
T(X,Z)=\exists Y\;R(X,Y)\land S(Y,Z).
\]

This is a projection. It tells us exactly which combinations of \(X,Z\) admit a suitable intermediate \(Y\).

In the current solver, one such calculation is

\[
T(X,Z)=\exists U,Y:
\begin{cases}
F(M,X,U)=Y\\
F(A,B,Y)=Z
\end{cases}
\]

where \(M,A,B\) are known rows and \(F\) is the cellular automaton transition function applied to three rows.

We can evaluate this without enumerating all possibilities for either \(U\) or \(Y\), using small spatial compatibility matrices. That is the particularly efficient operation implemented by `through()`.

At 3c/7, the physical time cycle of future rows is

\[
0\to3\to6\to2\to5\to1\to4\to0.
\]

The projected engine eliminates three intermediate rows, leaving four explicit domains.

```text
Explicit       0 ──── 3       2       1
                       ╲     ╱ ╲     ╱ ╲     ╱
Implicit                 6       5       4
                                         └──→ 0
```

There is a subtlety. Eliminating a variable is exact for the equations included in that calculation. If another equation elsewhere also needs that same variable, independently projecting it out of both calculations can lose a correlation. We might have two witnesses for the eliminated variable that disagree.

That's precisely the kind of information the stronger 3c/8 experiment recovered.

Your center-slice algorithm and this projection calculation are closely related. Both exploit the fact that fixing a small interface allows us to reason about the regions on either side independently.

## 2. Why breadth-first changes the problem

Your B36/S245 example is particularly relevant here.

At 3c/8 even width 20, there are ten independent bits per row. The rolling rectangle contains sixteen rows, hence 160 independent cell positions before imposing constraints.

A DFS that reaches depth 3000 without finding a solution at 2096 tells us very little about how much of the relevant search space has been explored. It could be spending most of its time in a small number of exceptionally fertile but ultimately sterile families.

That is a serious disadvantage when the goal is finding ships, even if DFS is excellent at exhausting certain negative cases.

I would therefore separate three concepts.

| Concept | Meaning |
|---|---|
| Search depth | How far we have established reachability from the starting background |
| Representation | How we encode the collection of reachable configurations |
| Evaluation order | In what order we solve the equations needed to advance that collection |

I would make the first primarily breadth-first, the second adaptive, and the third as unrestricted as we can reasonably manage.

There is no fundamental requirement that all three use the same ordering.

## 3. A deeper theoretical observation about the rolling rectangle

Consider an orthogonal coprime velocity \(kc/p\), and divide the rolling rectangle into two blocks of \(p\) rows.

```text
        A0
        A1
        ...
        A(p−1)
        ───────
        B0
        B1
        ...
        B(p−1)
        ───────   current cut
        X0
        X1
        ...
        X(p−1)
```

The next block \(X\) must satisfy

\[
F(A_i,B_i,X_i)=
\begin{cases}
B_{i+k},&i+k<p,\\
X_{i+k-p},&i+k\geq p.
\end{cases}
\]

After advancing one block, the rolling rectangle becomes \((B,X)\). The entire block \(A\) disappears.

Consequently, **the only information about A that matters is the relation it induces on X, given B**.

Write this relation as \(L_{A,B}(X)\).

Now suppose two reachable rectangles have the same \(B\), and

\[
L_{A_1,B}\subseteq L_{A_2,B}.
\]

We can discard the first rectangle outright, provided the relevant activity and search conditions agree. Every possible successor of the first is also a possible successor of the second.

Even more generally, we can represent all reachable histories with the same \(B\) by

\[
L_B(X)=\bigvee_{A\text{ reachable with }B}L_{A,B}(X).
\]

This is an exact description of their possible next blocks.

Equality of complete rolling rectangles is therefore only one very special case of redundancy. Two unequal rectangles can be equivalent, or one can dominate the other, in terms of everything that matters to the remaining search.

Of course, storing an explicit dictionary keyed by all of \(B\) might still be prohibitively expensive. The interesting question is whether this operation can be performed **locally and incrementally on a factored representation**.

I suspect it can.

## 4. The irregular boundary I have in mind

Imagine the unrolled lattice. A conventional search draws a horizontal line and represents everything above it.

An irregular search might instead have a boundary resembling this schematic.

```text
             spatial position →

             01234567890123456789

             ████████████████████
             ████████████████████
             ████████████████████
             ███████▓▓▓██████████
             █████▓▓   ▓█████████
             ████▓      ▓▓███████
             ████▓        ▓██▓▓▓▓
             ▓▓▓▓          ▓▓
```

Here:

- `█` denotes a region whose constraints have been processed.
- `▓` denotes variables that still interact with unprocessed constraints.
- Blank space is the unexplored region.

This is a schematic of the dependency graph. The real boundary would account for the phase jumps and the full CA neighborhood.

The important freedom is that one part of the strip can be more advanced than another. A region where propagation is cheap and decisive can advance. A region where introducing more variables would create an enormous relation can wait.

We need a representation of the set of assignments to that irregular boundary.

### My preferred representation

I would use a graph of small, overlapping relations.

For example,

```text
      R1 ─── R2 ─── R3 ─── R4
       │      │      │      │
      R5 ─── R6 ─── R7 ─── R8
```

Each relation has:

- A set of boundary variables.
- A representation of its allowed assignments.
- Shared variables with neighboring relations.
- Enough provenance to reconstruct an interior witness when required.

The whole frontier has the semantics

\[
\mathcal F(B)=
\exists H\;\bigwedge_i R_i(B_i,H_i),
\]

where \(H\) can include auxiliary variables that encode correlations between regions.

These auxiliary variables are very important. They allow us to remember a correlation without retaining the entire history that created it.

For example, suppose the possible histories imply

\[
(L_1\times R_1)\cup(L_2\times R_2).
\]

We can represent this with one auxiliary bit selecting which pair of contexts is allowed.

Forgetting that bit would introduce the false combinations \(L_1\times R_2\) and \(L_2\times R_1\). This is exactly the problem encountered in our earlier experiments with merging recent slice histories.

The auxiliary variable can be thought of as the remaining information about the past that the future still needs.

## 5. A theoretical measure of the difficulty of a boundary

This is where I think there is something genuinely deeper.

Suppose we divide the boundary into two sets of variables \(L,R\), and construct the Boolean compatibility matrix

\[
M_{l,r}=
\begin{cases}
1 & \text{if }(l,r)\text{ is reachable},\\
0 & \text{otherwise}.
\end{cases}
\]

Consider three idealized possibilities.

**Independent regions**

```text
11111111
11111111
11111111
11111111
```

**A small number of correlated families**

```text
11110000
11110000
11110000
00001111
00001111
00001111
```

**Strongly coupled regions**

```text
10000000
01000000
00100000
00010000
00001000
00000100
00000010
00000001
```

The first needs no information transmitted between the regions.

The second needs one bit.

The third needs three bits, even though it admits fewer combinations than either of the others.

This illustrates why the raw number of surviving candidates is an inadequate measure of search difficulty.

### Boolean rank

Suppose we want to factor the matrix as

\[
M(l,r)=\bigvee_{s=1}^{k}
P(l,s)\land Q(s,r).
\]

The smallest possible \(k\) is the Boolean rank of \(M\).

It tells us how many values an intermediate separator variable needs to represent this particular two-region decomposition exactly.

The logarithm of that number is a natural measure of how much information must cross the separator.

This connects the problem to Boolean matrix factorization, communication complexity, decision diagrams and variable elimination.

There is also a more restrictive but more easily computable version. Count the distinct rows of \(M\). Each distinct row represents a different set of permissible right contexts.

That is the number of states needed if each left assignment must deterministically select a single context class.

This has a direct interpretation in our search:

> Two partial configurations are interchangeable whenever they admit exactly the same remaining contexts.

Computing the globally minimal representation is itself expensive. But measuring local approximations to this quantity seems extremely worthwhile.

I would even consider this the principal theoretical justification for the whole project.

**We should try to minimize the information that has to cross the current boundary.**

Geometric boundary size is a useful upper bound on this information. The actual constraints can make the information content dramatically smaller.

## 6. What should guide the four operations?

I would maintain several different signals. I don't think one scalar measure of complexity will suffice.

### A. Join — measure incompatible witnesses

Suppose two neighboring relations independently support most of their assignments.

How often does requiring a common assignment to their shared variables destroy that support?

For example:

```text
R1 individually supports     10,000 assignments
R2 individually supports      8,000 assignments

After joint consistency:
R1 supported assignments        700
R2 supported assignments        430
```

That is an excellent candidate for a join.

I would measure:

- Fraction of values losing support after a trial join.
- Fraction of previously surviving combinations eliminated.
- Number of downstream relations affected by the resulting propagation.
- Size and construction cost of the joint representation.
- Number of times the joint relation can be reused.

The most promising locations are where independent projections frequently find mutually incompatible witnesses.

This is the mechanism responsible for much of our observed 3c/8 improvement.

### B. Project — measure how much history can be forgotten

Projecting a variable reduces the number of variables. It can also create a large, complicated relation between all its neighbors.

For example,

```text
       A
       │
 B ─── X ─── C
       │
       D
```

Eliminating X can introduce a relation involving A, B, C and D simultaneously.

This is the familiar fill-in problem in variable elimination.

I would measure:

- Number of distinct remaining contexts after elimination.
- Number of eliminated assignments per distinct context.
- Increase in the number of coupled variables.
- Actual representation size before and after projection.
- Whether the newly introduced relation has a simple spatial factorization.

A variable with many possible values but only three distinct effects on the future is an excellent candidate for projection.

A binary variable distinguishing two otherwise independent large regions might be extremely valuable to keep.

### C. Split — measure the reduction in conditional complexity

This is the generalization of your center-slice experiment.

Suppose a relation is expensive to represent, but becomes almost independent after conditioning on a few variables.

Then splitting on those variables could be very profitable.

The measure should be something like

\[
\frac{\text{estimated cost before conditioning}}
{\sum_v\text{estimated cost after conditioning on }v}.
\]

A good branching variable needn't have a small domain. It might have a moderately large domain whose assignment makes several other expensive relations disappear.

I would distinguish two reasons to split:

- **Computational splitting**, where the sum of the work in the children is predicted to be smaller.
- **Memory splitting**, where the total work may increase but the individual children fit in memory.

The latter becomes the basis of the partition manager.

### D. Relax — measure the price of maintaining correlations

Suppose a large relation is expensive to update and has rejected almost nothing over the last several extensions.

We can replace it temporarily by weaker projections, retaining the exact underlying constraints for subsequent enforcement.

I would measure:

- Cost of maintaining the relation.
- Frequency with which it uniquely eliminates candidates.
- Amount of extra work incurred when omitting it.
- Frequency with which the lost correlation is needed again shortly afterward.

This last quantity matters. Repeatedly discarding and reconstructing the same correlation could be exceptionally expensive.

Our current projected row algorithm already makes a largely static version of this decision.

## 7. Some additional signals specific to cellular automata

Beyond the general constraint-solving measures, there are several signals I would really like to collect on the B36/S245 example.

### Spatial correlation length

How much does fixing a particular fragment affect possibilities five, ten or fifteen columns away?

If the influence dies quickly, spatial decomposition should be very profitable.

If it travels almost unchanged across the entire width, whole-row representations may be preferable.

### Persistence of correlations

If two row fragments are strongly correlated at depth \(h\), how often does that correlation remain useful at \(h+1,h+2,\ldots,h+p\)?

A correlation expensive to construct but useful for twenty subsequent operations can be worth retaining.

### Effective branching factor

Measure the number of descendants surviving after one, two, four, eight and sixteen further rows.

In particular,

\[
b_{\mathrm{eff}}(h,d)=
\left(\frac{N_{h+d}}{N_h}\right)^{1/d}
\]

for well-defined frontier populations \(N_h\).

This needs to be measured separately for individual configurations and structural representation sizes.

It would tell us whether a seemingly explosive frontier is followed by a collapse, and how far ahead we should look before committing to storing it.

### Age of the oldest relevant information

For a given boundary fragment, determine how much of its history is actually needed to distinguish compatible remaining contexts.

My suspicion is that this varies enormously across both position and depth.

Some regions might need only a few recent rows. Others may carry a choice made hundreds of rows ago that still determines which distant region is compatible.

### Diversity of boundary relations

This is the original motif hypothesis in a more useful form.

Measure how often geometrically or historically different regions induce identical compatibility relations.

Our early experiment finding 1,497 relations among 117,956 input keys remains one of the strongest reasons to pursue this.

## 8. How I would organize the overall breadth-first search

I would begin with a common **logical depth** for the frontier.

At depth \(h\), each frontier item represents a family of reachable configurations. Different items may have different internal representations and different amounts of additional lookahead.

```text
Depth h

    F1       F2       F3       F4
    │        │        │        │
   exact    graph    mixed    graph
   rows              regions

      ↓ expand, propagate, eliminate

Depth h+1

    G1    G2    G3    G4    G5
```

Internally, advancing one depth might involve dozens of irregular joins, projections and speculative decisions.

The outer organization stays simple.

I would initially restrict irregularity to a moving band around this logical depth. For example, allow regions to explore up to one or two periods ahead of their neighbors. This is an engineering starting point, not a theoretical requirement.

That gives us:

- A meaningful global progress measure.
- Regular opportunities for merging compatible families.
- Predictable checkpoint locations.
- Natural opportunities to redistribute work.
- A straightforward way to preserve breadth-first behavior.

## 9. What I would actually investigate first

Before implementing a fully general engine, I would build a measurement program around the 3c/8 even width 20 B36/S245 case you mentioned.

It sounds substantially more informative than another collection of small negative Life searches.

I would want the following plots against depth.

| Measurement | Question it answers |
|---|---|
| Number of reachable rolling rectangles, or estimates where enumeration is infeasible | How large is the actual search space? |
| Distinct recent column pairs | How much spatial reuse exists? |
| Distinct left and right context sets | How much correlation must be retained? |
| Estimated separator complexity at each column | Where should we divide the problem? |
| Survival after 1, 4, 8, 16 and 32 additional rows | How far should we look ahead? |
| Repeated full rolling rectangles | How important is cross-depth deduplication? |
| Number of distinct local relations | How valuable would a relation cache be? |
| Frontier complexity conditioned on selected fragments | Where should we branch? |
| Distribution of sizes of descendant families | How badly is DFS being affected by imbalance? |

I would be particularly interested in a heatmap with horizontal position on one axis, depth on the other, and estimated separator complexity as the color.

If that heatmap has persistent valleys, then a dynamically chosen version of your center-slice idea has a very strong justification.

If the valleys move with depth, that would be an especially compelling argument for an irregular boundary.

If the heatmap is fairly uniform but particular groups of physical time phases exhibit strong correlations, then phase-based projection may be the better direction.

## 10. My overall hypothesis

I suspect the optimal practical search will maintain something resembling a **compressed nondeterministic automaton of reachable rolling configurations**, with the freedom to factor that automaton differently across different regions.

The ideal solver would recognize three qualitatively different situations:

- **Independence**, where large Cartesian products should remain implicit.
- **Strong constraint**, where joining variables immediately eliminates almost everything.
- **Persistent ambiguity**, where a small amount of historical information must be preserved to distinguish otherwise similar contexts.

Traditional slices are particularly good at the first. Our new row engine is particularly good at the second. The third is where both representations can potentially waste enormous amounts of work.

The most interesting theoretical objective, in my opinion, is therefore to discover the **smallest sufficient information about the past needed by the remaining search**, subject to that information being cheap enough to compute incrementally.

That gives us both a justification for the irregular boundary and a concrete direction for the measurements. We can start investigating it without committing ourselves to a huge general-purpose constraint solver.
