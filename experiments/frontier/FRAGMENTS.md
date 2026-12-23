# Let the rule choose the boundary

**Try a field of local constraints whose overlaps carry sets of allowed
patterns.** An individual update is always the same small operation. A
change to its inputs can force a cell, remove a combination from another
update, or do nothing. Only the first two need to travel further. The
boundary is the set of dependencies still carrying information. Its shape
can change independently below each child, split, and close again.

This gives a specific alternative to optimizing the position of a seam.
On the two difficult B36/S245 3c/8 even-20 families, fixing both ends of
a recorded 24-row interval exposed a large difference between sending
individual cells and sending their joint possibilities. The difference
survived including the saved domains. It also exposed a trap. A good
order for recovering one answer can destroy sharing across a family.

[Interactive replay](search-results/fragments/viewer.html) ·
[Data and reproduction](fragments/README.md) ·
[Follow-up timings](CONTACTS.md) ·
[Previous late-queue experiment](LATE.md) · [Earlier roadmap](ROADMAP.md)

All measurements below are offline. They use stored paths, local truth
tables, archived probe outcomes and seven known ships. No solver search
was run. Explicit questions count disclosures of **recorded** answers.
They omit the cost of finding those answers, proving alternatives dead,
maintaining indexes and backtracking. No speedup over a production
engine follows from these counts.

## The strongest observation

A and B start from different saved 16-row histories at depth 1,898.
A follows the known ship. B was selected for its unusually expensive
subtree. Each record contains 24 more rows of ten independent cells,
numbered 0 through 23. Give the calculation the same incoming history,
its five initial row domains, and the last eight recorded rows.
Repeat local implications to a fixed point.

| Information shared between equations | A completely reconstructed | B completely reconstructed |
|---|---:|---:|
| Individual cells | 0% | 0% |
| Joint across neighboring columns | 0% | 0% |
| Joint between consecutive rows of a physical phase | 37.16% | 29.69% |
| Both directions | 76.95% | 94.63% |
| Both directions and joint contact with the five domains | **80.76%** | **94.68%** |

Each column uses the same 2,048 systematic midpoints of the ordered
trial records for that family. Every row of the table includes the
five domains as constraints. In the first four they send individual
values. In the last they can send up to three bits jointly. All
unmentioned contacts propagate individual values in every variant.
Without any domain constraints, using both directions still recovers
72.31% and 86.62%.

With all contacts enabled, the counts of completely recovered records
at six, seven, eight and nine supplied final rows were **3, 636, 1,654,
2,048** on A and **191, 648, 1,939, 2,048** on B. With only five final
rows, 173 and 167 cells were still unknown on every sampled record.
Even with eight rows supplied, the hardest sampled cases left 143 and
134 cells open. Nine worked on every sample. This is an empirical
threshold for these paths. There is no guarantee for unseen paths.

[Measurements for A](search-results/fragments/A.overlap.csv) ·
[Measurements for B](search-results/fragments/B.overlap.csv) ·
[Local consistency check](fragments/overlap.cpp)

### Why the overlap fits in one word

Write the flattened rows as `y`. At step `t` the E20 rule is

```text
F(y[t−16], y[t−8], y[t]) = y[t−5].
```

At column `x` the left side reads a 3×3 input neighborhood. Its value
must agree with one output bit. The even mirror lies just left of
column 0. The other edge has a dead halo, including its own equation
to prevent births outside the strip. The same construction works on
other ordinary orthogonal speeds by replacing 8 with p and 5 with p−k.

Within one phase the inputs form a grid. Two neighboring 3×3
neighborhoods share a 3×2 or 2×3 rectangle, at most six distinct
variables. The characteristic function of the allowed patterns on
that rectangle takes **64 bits**. An ordinary cross-phase connection
sends one output bit to the equations using it. Reflection identifies
variables, with counts still including their multiplicities.

For E20 there are 264 physical equations, including the exterior,
and five optional domain factors. Of 3,094 intersecting pairs with the
domains, **661 contacts suffice**. Keep adjacent columns, consecutive
rows in each phase, one link from each producer to a consumer, and
contacts from each domain to its first row of neighborhoods. For
every omitted intersection there is a path of contacts all containing
that whole intersection. For example, two overlapping diagonal
rectangles can move horizontally and then vertically without losing
their common cells. The program checks this path condition on every
intersecting pair. At a fixed point, projecting equal neighboring
relations onto the common subset along the path gives equality for
the omitted pair as well. Recheck the condition when changing geometry.

For an equation f let R_f be its remaining valid tuples. A contact S
between f and g carries the intersection of the projections of R_f and
R_g on S. Remove tuples whose projection is absent, enqueue changed
neighbors and repeat. This is a semijoin. The 64-bit limit is **per
contact**. A factor can have up to 512 allowed tuples and its joint
relation must still be enforced. A result containing no tuples proves
failure. Any full solution supplies a tuple that survives every
deletion, by induction. At a fixed point different tuples may still
rely on mutually incompatible supports around a cycle.

The constraints, pins and outstanding branch alternatives define the
exact family. Messages are derived from them. This matters when
checkpointing, merging, or dropping a message to save space. Keeping
only the projected messages and freely recombining them could admit
spurious paths. The measurement code stores literal tuples for clarity.
At eight supplied rows it counts about 367,000 and 371,000 tuple
projections per record, including the common initial closure. That is
an argument for compiling local operations and reusing unchanged
results. A naive implementation would have considerable overhead.

## What should evolve during a search?

There are two useful descriptions of one partial assignment.

* **What must change?** Fill undecided cells provisionally from a
  reference. This could be a neighboring witness, or the dead background
  after anchoring the first live cell. A violated equation demands a
  change. Its incident undecided variables tell us where to branch.
* **What can still interact?** A local equation is open in the
  measurements if it touches a decided input and still excludes at
  least one assignment of its remaining variables. Even a currently
  satisfied equation can be open. It may have to propagate when a
  neighbor changes. Open equations are a useful measure of how much
  past work remains exposed.

A reference bit is free until explicitly fixed or logically forced.
For a binary outer-totalistic rule, a local state is
`neighbor_count + 9 × center + 18 × output`. A 36-bit set describes
which states are valid. A change adds or subtracts the corresponding
weight, adding multiplicities for repeated mirror inputs. Only incident
equations change. The same rule table can supply support for either
value of a cell and detect contradictions. The 36-bit arithmetic
describes **one equation**. It cannot replace the joint contact patterns.

### A complete decision rule for a finite test

1. Propagate all forced values. If a value lacks support in one equation
   it is impossible. If neither value survives, fail. Stronger joint
   propagation is safe by the same induction as above.
2. Test the reference on the remaining variables. If all constraints
   are satisfied this is a witness for an existence query.
3. For a violated equation find a smallest subset C of free inputs
   such that holding just C at their reference values makes the
   equation impossible, given the fixed inputs. The full free set
   always works. An empty C means failure. Otherwise **at least one
   member must change**. Precompute C on the local truth table.
4. Branch on one member, keeping both change and stay. Equivalently,
   partition by the first changed member of an ordered C, holding all
   preceding members fixed at reference. This is disjoint and covers
   every solution. For a nonlocal constraint with no cheap local C,
   use a complete split on one of its free variables.
5. If too many equations remain open, take an older undecided cell
   first and retain both branches. A budget stop keeps the unresolved
   work or hands it back to the ordinary engine.

Each branch fixes at least one cell. This proves completeness on a
finite interval provided all restrictions are included. For an actual
search, include domain membership, lexicographic bounds, symmetry,
terminal conditions, halo, nonemptiness and any required exact width
or period. With a quiescent background, starting from blank also
requires enumerating admissible first live anchors. A reference can
span an arbitrarily shaped set of differences. If an entire remaining
component has no violated constraint, no relevant output, and no
contact with the unrepresented future, keeping its reference values
is sound for existence.

For a second view, take a real solution and mark the still undecided
sites. For each incident equation, a marked site needs a local
alternative changing it and perhaps other marked sites. Iteratively
remove unsupported sites. This is exactly single-equation domain
propagation expressed as differences from the solution. Its greatest
fixed point is independent of removal order. The difference from any
other compatible solution lies inside it. An overlap message adds the
requirement that the **same local change pattern** be supported next
door. Larger cycles can still defeat it.

### Preserve the breadth-first search

Keep the logical breadth layers and the last 2p rows for ordinary
reachability. Use the above work inside a bounded survival test or a
bridge with both ends specified. Finding one short continuation keeps
the parent eligible. It cannot justify replacing all ways forward by
that witness. To advance a breadth layer, represent every reachable
outgoing state or use a proved equivalence for the final goal. Store
enough history to reconstruct a ship. Physical rolling states with
different search restrictions also need those restrictions reconciled.

For an unbounded negative result a finite probe alone never suffices.
One needs closure of the reachable rolling states or another proof of
exhaustion. A finite positive return must be checked with the actual
rule and blank exterior. A reusable negative result needs a certificate
whose premises are implied in the new context. For example a local
empty intersection is such a certificate with its restrictions.
To combine failed children include all their premises and the coverage
of their split. Archive frequencies alone cannot justify pruning.

## Distinguish one witness from a family

### One known ship

Start with a blank past, the first live cell of row zero and any
earlier dead cells of that row. All later cells default to dead until
decided, including four periods of padding. No known final endpoint
is pinned. The calculation takes a bit from the supplied ship only
when the policy asks. It checks every forced answer against the ship.
In all seven cases every live cell was accounted for when the
remaining dead defaults satisfied the equations.

The chronological control asks for the earliest unknown cell, using
the same local unit implications. The repair order takes a shortest
necessary disjunction, breaking ties in favor of the earliest
equation. Rank its members by multiplying local support ratios for
change versus stay, counting each other free reference match with
weight 15 and each difference with weight 1. These are individual
truth-table counts. The product is a heuristic since the equations
overlap. When open equations exceed the threshold, ask about the
earliest unknown cell instead. All these figures use single-cell
propagation, separately from the overlap experiment.

| E20, 2,120 unrolled rows | Binary questions | Peak open equations |
|---|---:|---:|
| Chronological cells | 9,097 | 169 |
| Threshold 160 | 8,257 | 170 |
| Threshold 200 | **5,535** | **208** |
| Threshold 240 | 5,228 | 247 |
| Threshold 320 | 5,168 | 330 |
| No limit | 4,659 | 4,325 |

![Cost of different disclosure orders on the known ship](search-results/fragments/tradeoff.svg)

At 200, the order returned to the earliest cell 1,380 times. It
resolved 20,816 cell values including 5,660 live ones. Implications
can overshoot the threshold. The maximum number of decided sites
still touching open equations was 207. With a threshold of 125% of
the rolling bit count, the seven known ships needed **27.6–39.2%
fewer questions**. The chronological control here is a binary
disclosure order. The production row engine can handle many cell
possibilities in one operation.

In the unrestricted E20 replay only 26 equations were broken on
average while 2,179 remained open. Removing disconnected satisfied
components retrospectively reduced the latter to 545 on average,
still peaking at 1,601. The reverse pass connects each residual
predicate to exactly its essential free arguments, protects broken
equations and the last 2p rows, and releases fixed answers in reverse
order. Freeing an input cannot remove an existing dependency, so
union-find suffices. A prospective attempt to find one variable whose
fixing could separate a satisfied region picked no such variable at
the 200 threshold on E20.

[Seven ships](search-results/fragments/complete.csv) ·
[Residual components](search-results/fragments/islands.csv) ·
[All 5,535 questions](search-results/fragments/E20.steps.csv)

### Segments of ordinary archived branches

For each of 512 systematic E20 prefixes at depth 1,898, supply the
past before the final 192 rows. With a free endpoint the 125% order
took 469.7 questions on average against 720.2 chronologically. It
left 0.58% of the recorded live cells undisclosed. Another valid
completion of the local equations can have a different outgoing
state. That is precisely why this stopping rule is suitable for
an existence query only.

Pin the final 16 rows too and there are now **two exposed ends**.
Budgeting for one end reduced the repair order almost to chronological.
At 125% of both ends, 400 open equations, it took 373.6 questions
against 608.8, with a peak of 417. The analogous period-nine test
on O25 used 216 rows, the last 18 pinned, and took 502.5 against
764.8, with a peak of 596. All 512 samples in each comparison used
fewer questions. The cost of obtaining the endpoint is excluded.
[Segment measurements](search-results/fragments/prefixes.csv)

### Many paths under the same parent

The following comparison charges a question once per distinct
history of answers within a family. The policy chooses the cell
without looking at the hidden labels. Partition the recorded paths
by the actual answers, propagate the common consequences and repeat
on nonempty groups only. Continue until **all 240 cells** are fixed,
including any reference matches. The calculation checks every
reconstructed leaf against its record. It uses the five incoming
domains and ordinary single-equation implications. Neither endpoint
nor outcome is given to the policy.

| Order on 24-row trials | Questions per path alone A / B | Shared questions per path A / B | Shared factor contacts per path A / B |
|---|---:|---:|---:|
| Chronological cells | 109.3 / 102.6 | 8.78 / 8.00 | 63.5 / 51.6 |
| Last five rows first | 61.1 / 59.0 | 21.45 / 19.21 | 1,337.5 / 1,280.3 |
| Follow the phase cycle | 59.8 / 58.5 | 7.89 / 9.85 | 95.0 / 127.6 |
| Broken equations within one period | 89.9 / 96.7 | 9.04 / 8.16 | 49.9 / 43.4 |
| Local implication score within one period | 104.6 / 100.4 | 10.07 / 9.97 | 48.3 / 43.6 |

A contact counts one assigned cell updating one incident factor,
including assignments by propagation, beyond the common initial
closure. The near orders use a window beginning at the earliest
unknown row and a local score based on the immediate implications of
both possible values. The phase order visits 3, 6, 1, 4, 7, 2, 5, 0
modulo 8 across the whole interval.

For n distinct paths there are exactly n−1 questions with two
observed answers. The remaining questions have only one observed
answer even though local implications allow both. Each such question
is also a missing sibling whose absence a real solver would have to
explain or investigate. Missing siblings were never evaluated. The
same qualitative loss of sharing with the ending first occurs on the
larger physical families. This points to keeping a common early
order while a family is large and allowing freer repairs in a
one-witness probe. The numbers do not establish an optimal threshold.

[Family A](search-results/fragments/A.pack.csv) ·
[Family B](search-results/fragments/B.pack.csv) · [Grouping code](fragments/pack.cpp)

## The rule gives a principled set of places to ask

Orient the equations toward their output. For E20 the internal rows obey

```text
y[j] = F(y[j−11], y[j−3], y[j+5]).
```

All three inputs are in the preceding time phase, j−3 modulo 8.
In a block of 24 new rows with a fixed past, the last five rows
19 through 23 have no defining output equation in the block. Supply
them and any pair of rows r, r+8 with r in 3 through 7. The rest
follows by forward evaluation in phases r+3, r+6, … modulo 8.
Check the equations at the supplied sites, the outputs into the
past, side conditions and halo as well.

This gives a **70-bit determining set for 240 cells**. A direct
forward dependency graph requires all 50 terminal bits and at
least 20 more. In each column there are disjoint directed cycles
on rows 0–7 and 8–15, following −3 or +5 within each group of eight.
Each needs a cut. All 171 pairs of internal rows were checked.
Exactly the five pairs above suffice. This lower bound applies to
breaking the structural graph for direct evaluation. Inverse rule
implications can do better. The 70 bits describe an interval with a
known past, without reducing the 160-bit rolling state by fiat.

More generally, after propagation, each strongly connected component
of the remaining directed graph can use its own least populated phase
as a cut. Every arc steps by −k modulo p, so every cycle visits every
phase when gcd(k,p) = 1. For noncoprime speeds use the phases in the
corresponding orbit. This is a reason to branch on particular cells
even when no straight cut suggests itself.

On systematic 1-in-128 samples of the physical families, given the last
five rows and past, ordinary one-equation implication required the
following mean numbers of **additional** binary disclosures to determine
the entire record. The five saved list constraints are omitted here.

| Next free cell | A | B |
|---|---:|---:|
| Chronological | 47.97 | 29.53 |
| Highest immediate implication score anywhere | 27.31 | 21.94 |
| Highest score restricted to rows 3 and 11 | **11.76** | **9.55** |

The last line was selected after comparing five possible phases. The
score adds the number of immediate implications for the two values
over incident equations and favors smaller remaining scopes.

The distinction between identifying a record and **computing** it is
large. In the two trial sets, the last five rows and just two more
individual cells per family distinguish the recorded paths. Fixing
those values still left 185 and 178 unresolved sites on every trial
with single-cell propagation. The five rows alone left 187 and 180.
The small key encodes a lookup in an already computed list.

[Dependency graph](fragments/causal.hpp) · [Reconstruction](fragments/frame.cpp) ·
[Disclosures A](search-results/fragments/A.peel.csv) ·
[Disclosures B](search-results/fragments/B.peel.csv)

## What repeats across distant branches?

The merged E20 archive contains 797,500 pairs of siblings differing
in one cell, with at least 24 further rows recorded under each child.
Take the lexicographically first such descendant on both sides.
Compare signed changes, starting with the initial 0 to 1 edit.

Begin with one switch per changed cell. For each completed local
equation, sum the signed weights of the edits in each existing group.
Test all subset sums in a 36-bit mask. If some subset could break
the equation, tie all groups with nonzero contribution together.
That restores a recorded local state. Later ties can only restrict
the combinations. This gives a conservative partition into switches
that can be chosen independently **for the checked equations**.
Continuation beyond them is a separate question.

Keep the signed switch containing the initial edit, preserving the
column. Look for exactly the same signed edit set at another fork
whose parent 64 rows back has a disjoint subtree.

| Rows after fork | Repeated in a distant subtree |
|---:|---:|
| 5 | 97.72% |
| 8 | 58.30% |
| 10 | 23.36% |
| 16 | 0.56% |
| 24 | 13 of 797,500 |

![Signed changes across branches and local implication with pinned ends](search-results/fragments/signals.svg)

The first compulsory response occurs five rows after the fork, when
the altered cell is the output. At eight rows the altered cell also
enters the middle input row. The signed motifs include their actual
changes, with no requirement that the untouched surrounding bits
match. A repeated edit still needs its local guards checked.

On 213,342 forks from depth 1,658 onward, take one recorded descendant
as the provisional reference for its sibling. At each broken equation
reveal the first actual change in a ranked necessary disjunction,
including the earlier stays. Through age eight, the first option was
compatible at **every** step for 48.87% of forks using the 15-to-1
local score, versus 16.66% in local index order and 43.39% by the
number of immediately repaired equations. Reversing the endpoints
gave 46.34%, and resampling descendants under each child gave 48.16%.
At 16 and 24 rows the original 48.87% fell to 3.35% and 0.05%.
These observations support short guarded repairs. They give little
reason to commit to a long stored patch.

[Components](search-results/fragments/E20.components.csv) ·
[Signed changes](search-results/fragments/E20.motifs.csv) ·
[Ranking](search-results/fragments/E20.implications.csv)

### Why even separated changes need conditions

Use the complete archived set of 24-row paths that admit another
16 rows under each seed's initial domains, ignoring its lexicographic
bound. About 73.65% of A and 78.58% of B have another member one
literal bit away. For pairs of such changes touching disjoint
equations inside the 24 rows, the combined version is missing in
1,288,491 of 5,518,143 anchored pairs in A and 2,907,230 of
10,979,694 in B. All combined versions still satisfy the checked
24-row equations. A third change can restore support.

The most explicit example in A consists of six sites in the last
five rows. Coordinates are (row, independent column), with the
mirror at the left.

```text
(19,0)  (19,8)  (21,0)  (21,9)  (22,0)  (23,0)
```

**All 63 proper subsets admit another 16 rows. The full set fails.**
The failed combination is also actual probe record 1,276,236,
rejected in one trial. B has an analogous five-site example,
record 2,102,968, rejected in two trials. All indices are zero-based.
The negative statement is possible because the physical parent
relation is complete for this horizon. It would be unsound to make
it from missing entries in the trial sample. With the other sites
held fixed, no conjunction of independent restrictions on at most
five of those six switches can express the A relation without
auxiliary information. This example is cheap for the original probe.

[Try the combinations](search-results/fragments/viewer.html) ·
[A lookup](search-results/fragments/A.corner_check.csv) ·
[B lookup](search-results/fragments/B.corner_check.csv)

## How much does a moving seam buy?

Children may choose independently. The exact dynamic program on
the recorded tree assigns each node a shape, sums its local cost
and its children's optimal costs, and charges for a child changing
shape. A parent needs the cheaper of keeping the shape and taking
the child's best shape plus the fee. It need not move all children.

Here the 141 balanced two-column shapes can move one column between
successive physical phases. Tags on the five incoming domains
preserve their allowed right sides. On the physical families a
straight middle split rejoining left and right independently
produces 7.31 and 8.70 times the recorded path counts. The best
balanced irregular root splits give 4.94 and 7.79 times. This
inflation is about losing the requirement of a further 16 rows.

Across prefix depths 0 through 16, charge one unit per joined pair
and one per recorded path changing shape. The optimal independent
policy saved 0.84% and 9.59% against the best fixed shape. Relative
to a policy requiring siblings to agree, it saved **0.42% and 1.24%**.
There were 1,004 and 1,749 branching parents with some children
moving and some staying. This confirms the distinction while putting
the gain in perspective. These are hindsight costs for a specified
menu of shapes, objective and fee. They are neither timings nor a
bound on general decomposition.

[Shape costs A](search-results/fragments/A.policy.csv) ·
[Shape costs B](search-results/fragments/B.policy.csv) · [Method](fragments/policy.cpp)

## What I would build next

Keep the current breadth-first queue, partitioning and cheap row
expansion. Start with one bounded survival query on a difficult
family. Reuse a nearby witness as reference where available. Send
cheap forced bits first. If propagation stalls in a cycle, promote
the overlaps of the affected neighborhoods in **both** directions.
Queue a neighbor only when its permitted patterns shrink. Trail
changes for undo. Retain the original constraints as the authority.

Use a short disjunction of required changes to decide where to repair.
Use open equations to prevent work from spreading too far. For a
bridge with known ends, prefer a cell on a remaining feedback cycle.
For a large family, price the shared updates across children before
changing order. When a budget expires, preserve the unresolved branch.
A real test would need costs of failed branches, amortized message
updates, peak bytes and total time to a common later breadth layer.
None of those solver comparisons has been made here.
