# Which work repeats late in the even-20 search?

In B36/S245 at 3c/8, even symmetry leaves ten independent bits in a
row. The last complete checkpoint available locally is
`build/wave/newarm/build/pilot-a30/s1874-580103509020` (410,175,009
bytes). The transfer of a later snapshot at 2,042 was incomplete.
The usable checkpoint was saved partway through a round. It contains
797,426 inputs at 1,874, 1,816 donated intermediate prefixes and
1,185,275 outputs at 1,898. Compare the two large populations separately.
Neither represents every prefix at its depth.

**Every one of these histories can be told apart by what may come
next.** The promising sharing is inside the computation of future
support, especially among descendants of the same input. Preserving
only the existence of a return to blank still leaves room for a
different algorithm.

## A lower bound independent of how a history is encoded

Let M have one row for each history in a population and one column
for each possible string of 16 further ten-bit rows. An entry is 1
if the string satisfies all 16 new physical equations, including
reflection and the exterior halo. Ignore all solver pruning, cached
lists, search order and lower bounds for this definition.

For each history I looked for just **one private continuation**, a
column with a 1 in its row and a 0 in every other row. The
[cross-check](late_futures.cpp) found one for *every* history at
each depth. A second experiment tried to extend the test to 40 rows
under a small budget.

| Depth | Histories compared | Private through 16 | Verified private through 40, at least |
|---|---:|---:|---:|
| 1,874 | 797,426 | 797,426 | 775,504 |
| 1,898 | 1,185,275 | 1,185,275 | 1,149,796 |

Hence M contains an **identity submatrix of full row size**. It has
full row rank over any field. A cover by all-ones rectangles needs
at least one rectangle per history, since two diagonal ones in the
identity cannot share a rectangle. Even allowing an arbitrary
intermediate label z and overlapping representations in
`M(h,t) = OR_z (P(h,z) AND Q(z,t))` needs at least that many labels.
No history's set of 16-row futures is covered by the union of all
the others. These are statements about the cut between an entire
history and its future. A diagram interleaving parts of the future
with parts of the history is outside this bound.

**What this leaves open.** A private string may lead to a dead end.
Restrict M to columns that can eventually reach the blank tail and
the identity argument may disappear. After 16 new rows the rest of
the physical search depends only on those new rows. The relevant
set of columns therefore has a definition independent of the input
histories. This motivates working backwards from the ending on a
relaxed strip and looking for ways to share failures. The lower bound
also leaves open cheaper ways to compute many distinct answers.

### How the cross-check works

The [measurements](search-results/engine/late/futures.csv) reuse the
physical part of each recorded probe bound when possible. A bound can
end at an untried choice, so the code tests every row literally. The
16-row run tries up to 8,192 projected trials for missing examples and
then uses an exact two-period calculation without the saved restrictions.
This last step supplied 13 examples at 1,898 and seven at 1,874.
The 40-row run uses only 256 trials to reconstruct a longer example
and otherwise keeps any verified 16-row prefix of the recorded bound.
A missing example establishes nothing.

Write the past as A,B and the proposed continuation as X,U. With
Y = X followed by U, each candidate past must satisfy
`F(B[i], X[i], U[i]) = Y[i+3]` for all i from 0 to 7. By vertical
reflection this can be inverted for B[i]. Index the pasts under pairs
of B values, choose a pair with few candidate combinations and look
up **all** such combinations. The index needs no guess about similarity
between pasts. The two filters are checked by independently intersecting
literal neighbor-count masks over all 1,024 values of the unknown row.
Check every remaining past by all applicable physical equations.
At 1,898 this took 67,186,915 candidate inspections for the 16-row
test. Exactly the original history matched in every case. A separate
unindexed scan checks every 65,537th example.

## How much does a different cut buy on the saved queue?

The [lineage audit](ROADMAP.md#1-keep-breadth-layers-and-bounded-probes)
found no repeated 16-row window among 37,115,194 distinct prefixes of
this snapshot starting at row 24. Even the **last six** rows distinguish
all 1,185,275 outputs from one another. Using the last five gives
1,185,261 different values. This observation does not justify replacing
16 rows by six in a solver.

Write the two known periods as A and B, and let D be the five saved
lists of first-period row choices. Consider the following five groups
of data, one for each j from 0 to 4.

* Keep Dⱼ and Bⱼ.
* For j less than 3 also keep Aⱼ₊₅ and Bⱼ₊₅, the inputs to the row
  that will produce the chosen value at j.

The [cut census](search-results/engine/late/rectangles.csv) found
that any **four** of these groups identify an output uniquely.
Consequently every Cartesian product of five sets contained in this
relation is a singleton. Varying one coordinate alone would require
two outputs agreeing on the other four.

There is a quantitative obstruction even if we allow arbitrary
correlations within two groups on one side of a cut and three on
the other. Make each observed pair of projections an edge in a
bipartite graph. Pick an edge at a degree-one vertex, delete both
endpoints and repeat. No later selected edge can be in a common
all-ones rectangle with the first one. One of the required cross
edges was absent while both of its endpoints were still present.
This gives a lower bound on **any** exact rectangle cover. Conversely,
every rectangle with at least two values on both sides lies entirely
in the 2-core remaining after peeling leaves.

Across all ten 2 vs 3 cuts at 1,898 the lower bound is at least
1,010,044 rectangles, and at most 15,029 edges (1.27%) are in the
2-core. This statement concerns these particular coordinates. When
cutting the 16 rows vertically with two shared columns, the best
simple grouping by identical neighborhoods saves only 3,481 entries
at the middle cut after four free columns. That last number measures
one construction, with a rectangle of sides a and b charged
min(ab, a+b) entries.

## Look before the probe removes most of a family

Starting at zero-based output ordinal 128, replaying every 256th
record at 1,898 took 147,317,466 row trials for 4,630 inputs. One
input took 109,183,958 of them. Another input was selected deliberately
because it follows the supplied ship. These two cases expose large
branches. They cannot estimate the typical cost of an input.

The [two saved seeds](search-results/engine/late/) suffice to repeat
the local measurements without the large checkpoint. A is block
7,986, record 54, on the ship. B is block 7,927, record 243, the
outlier in the systematic sample. Blocks start at one and records
at zero. The [chronological replay](late_replay.cpp) uses the saved
domains and inclusive lower bound, advances 24 rows and tries another
40, with the usual limit of 8,192 choices per probe. It has no
scheduling, duplicate table or early stop on the known answer.

| [Replay](search-results/engine/late/replay.csv) | A | B |
|---|---:|---:|
| Row trials including probes | 142,723,121 | 109,183,958 |
| 24-row paths entering probes | 2,993,096 | 3,506,360 |
| Row trials inside probes | 119,515,058 | 78,441,614 |
| Kept, including budget stops | 30,632 | 15,216 |
| Budget stops | 329 | 162 |

### A direct construction using physical time phases

Number new rows from zero. Negative subscripts refer to the two known
periods. Each equation is

```text
F(y[t-16], y[t-8], y[t]) = y[t-5].
```

F includes the even reflection and the blank exterior. For d periods
put rows s, s+8, …, s+8(d−1) into one word. Retain the sources in
the cyclic order **5 → 3 → 6 → 4 → 7 → 5**. For s ≥ 5 its word
determines the entire word at s−5. That word determines the first
d−1 rows of the next retained source. For s = 3 or 4 the first
d−1 rows of its successor follow directly. The top equations must
also respect the initial window and the five D lists.

Connect adjacent words if the required prefixes agree and at least
one extra row at the source produces the last required output. A
two-equation link also uses the determined intermediate row. Each
link has its own extra rows, disjoint from the other four links.
Thus a closed path is precisely an 8d-row prefix with **some** further
eight rows, under those initial domains. This calculation ignores
the saved lexicographic bound. It can include extra physical paths.

The [constructor](phase_graph.cpp) starts from the seed alone.
Each link and one choice of its extra row become a vertex at the
next level, with the two old endpoints as contacts. Matching contacts
enforces the old equations. With `--pairs` the two adjacent old links
must also have occurred together on a closed path. This is necessary
because every longer path projects to such a path. A limiting case
is the [existing one-period operation](../../src/rlife/frontier_band.hpp).

For a fixed pivot A in A→B→C→D→E→A, count paths from A to C and
from D to A. Multiply those counts across each compatible C→D.
This counts all paths without emitting them. The old endpoints of
the lifted A, C and D together identify all five old vertices.
Deduplicating these tuples answers how many shorter prefixes have
at least one witness. Keeping the first witness suffices for this
test. To continue searching, keep the shorter prefix and allow **all**
its extensions, or retain the full supported relation.

| [Physical graph](search-results/engine/late/graph.csv) | A | B |
|---|---:|---:|
| 24-row prefixes with at least 8 more rows | 108,182,906 | 197,921,365 |
| Links on those closed paths | 3,485,373 | 3,578,072 |
| 32-row prefixes with at least 8 more rows | 349,700,697 | 250,476,262 |
| Links on those closed paths | 25,900,747 | 24,552,481 |
| Distinct first 24 rows of those 32-row prefixes | 3,976,656 | 4,622,525 |
| Mean number of 32-row witnesses per such prefix | 87.94 | 54.19 |

To build level four on A the contact test alone proposes 3,285,932,074
pairs. Requiring a common parent cycle leaves 1,037,730,792 physical
tests. On B the corresponding numbers are 4,246,698,004 and
1,164,783,702. A small final graph can be very costly to construct.

### Which connections should be built?

The [unpaired construction](search-results/engine/late/unpaired.csv)
agrees on all path counts up to 24 rows. At that depth testing only
adjacent links known to occur together reduces candidate tests from
235.8 to 142.7 million on A and 269.9 to 120.5 million on B.

One further choice is to leave C→D out entirely until the paths
through B and E have given us the possible endpoints. Test the link
directly only at that join. Here a slot names C in the original
numbering. The pivot is forced by the omitted link, so this compares
whole policies. The explicit variant chooses the pivot minimizing
the combined number of two-step paths on the two arms.

| Seconds to construct and count | All links | Omit 3 | Omit 4 | Omit 5 | Omit 6 | Omit 7 |
|---|---:|---:|---:|---:|---:|---:|
| A, 24 rows | 3.85 | 4.80 | 3.91 | 3.97 | 7.03 | 7.42 |
| B, 24 rows | 4.00 | 8.08 | 4.99 | 4.27 | 5.20 | 7.69 |
| A, 32 rows | 48.59 | 69.55 | 96.62 | 42.46 | 61.09 | 107.66 |
| B, 32 rows | 56.92 | 100.63 | 73.01 | 49.68 | 70.53 | 154.00 |

Each is one run on the same Intel efficiency core with other cores
busy. Times include earlier levels and counting projected parents.
At 32 rows they include collecting the parent keys up to the final
sort and file write, which are excluded. All six variants produced
byte-identical sorted sets of projected 24-row prefixes in each
family. In the CSV, `products` and `delayed_products` count separate
sets of tests. The latter can include repeats. Arc counts refer to
materialized links only. Omitting slot 5 at 32 rows took about 13%
less time on both inputs despite *more* physical tests. This is a
comparison inside the prototype, with no full-search speedup established.

Partitioning by one fixed word can limit memory. In the
[partition census](search-results/engine/late/sizing.csv) for A,
splitting on slot 3 of the 24-row graph produces 8,837 parts.
The estimated largest next graph has 4.54 million vertices instead
of 20.43 million. Across all parts that costs 73.82 million vertices.
Slot 7 cuts the maximum to 130,892 but produces 152.22 million in
total. These are counts from the supported subgraphs, before the
next round of pruning. Share common relations across parts when possible.

### Test the query the search actually asks

The [fixed-prefix verifier](phase_lift.cpp) starts with an individual
24-row path. It directly checks the physical equations, builds the
domains of the fourth period and asks whether they admit a cycle
that also has a fifth period. For every replayed path the answer
matched membership in the independently constructed set of 24-row
parents. The two procedures share the low-level rule tables.

| [Physical test](search-results/engine/late/probe.csv) | A | B |
|---|---:|---:|
| Replayed paths admitting 16 more rows | 2,712,575 | 3,060,374 |
| Paths rejected | 280,521 | 445,986 |
| Fraction of paths rejected | 9.37% | 12.72% |
| Original probe trials on rejected paths | 361,172 | 595,832 |
| Fraction of probe trials on rejected paths | 0.30% | 0.76% |

In the table of raw data, fail 0 means an empty domain, 1 through
5 give the shortest failing open chain, 6 needs closure to fail and
7 passes. A perfectly free test used only to reject these prefixes
would save very little probe work. All the more expensive tests made
while pursuing a remaining witness would still be necessary.

The [local queries](search-results/engine/late/witness.csv) show
where sharing could help. After [indexing domains](search-results/engine/late/setup.csv),
start at the smallest domain. Fix its value and try to reach that
same value around the ring. Cache failed suffixes separately for
each starting value. Stop at the first witness. Optional sharing
across prefixes uses two bits per possible pair, distinguishing
unseen, possible and impossible. All three methods agree individually
on all 6,499,456 inputs.

| Family | Test all distinct pairs | First witness, individual | First witness, shared |
|---|---:|---:|---:|
| A, physical tests | 294,958,351 | 307,032,717 | 70,731,513 |
| B, physical tests | 305,221,738 | 481,156,444 | 93,180,005 |
| A, seconds after indexing | 3.96 | 2.80 | 2.62 |
| B, seconds after indexing | 4.23 | 4.16 | 3.66 |

Building the domain index took another 1.19 and 1.25 seconds. The
pair index took 1.55 and 1.88 seconds. Individual tests can omit
the pair index. The full test also diagnoses open-chain failures.
These are illustrative timings. The reduction in physical tests is
large, but the index costs more than the time saved here. A useful
implementation would have to reuse it over further lifts or compute
identifiers cheaply as part of expansion.

### Can a smaller description of the observed paths suffice?

With hindsight the [observed words](search-results/engine/late/words.csv)
of A have only 74,188 distinct values across five positions. Rejoining
them on their two determined rows admits 236,493,461,489 paths. Keeping
each adjacent pair that occurred in the replay yields 48,428,367.
Keeping runs of three gives 4,638,540. Runs of four give 3,005,291
against 2,993,096 actual paths. On B these counts start at
1,218,451,799,016 and fall to 107,785,958, 6,277,175 and 3,547,171
against 3,506,360 actual paths. Observed pieces alone lose correlations.
An unseen piece in a sample cannot safely be forbidden.

For a second test, intern equal sets of remaining suffixes at each
level of a multi-valued decision diagram. Across [all 120 static
orders](search-results/engine/late/diagrams.csv) the smallest arc counts
are 2,283,492 for order 4,7,5,6,3 on A and 2,778,743 for 3,6,5,7,4
on B. Using adjacent pairs as the five symbols costs at least 3,194,588
and 3,719,060 arcs. These are exact representations of finite lists
after generation. They say little about the cost of generating the
lists or about other kinds of decision diagram.

## Can the ending itself help?

Keep the two outermost columns of the half-strip. Drop the equation
whose neighborhood would require an unknown third column. Enforce
the other equation and the dead halo. Do the analogous experiment at
the even mirror. Every full return projects to a return here.

The [backward calculation](edge_return.cpp) starts with a set S of
16-row windows. Form its predecessors by appending a symbol z, testing
the equation on rows 0, 8 and z against row 11 and looking up rows
1 through 15 followed by z in S. Starting at the blank window gives
the windows that can return to blank. Starting at the whole universe
gives the windows that can continue for arbitrarily many steps.
The first sequence grows because blank has a self-loop. The second
shrinks. Equal cardinality on successive steps proves stabilization.

* At the **outside**, exactly 3,560,608,160 of 2³² windows can
  continue for 17 steps. This set is already stable. Exactly the
  same number can return to blank within 45 steps. The latter set
  is contained in the former, hence they are equal.
* At the **mirror**, all 2³² windows can reach blank within 56
  steps. Just one window still needs the last step.

The [counts](search-results/engine/late/backward.csv) come from a
dense bitset and two reduced decision diagrams. All counts agree at
shared horizons. The phase-ordered version processes eight rows
at once, reading (Aₛ,Bₛ) and feeding (Bₛ,Xₛ) to the previous diagram
in order 3,6,1,4,7,2,5,0. It remembers the required output from the
previous phase and the first target to close the ring. At 32 steps
the outer-edge set uses **1,730 nodes in phase order vs 170,598 in
row order**. Yet the resulting test rejects [zero of the replayed
paths](search-results/engine/late/backward-probes.csv). The relaxed
edge can forget enough information to make returning easy.

The diagram budgets cut off the two-column mirror return calculation
before convergence, so its final answer uses the dense reference.
For three columns the exact diagrams reached their limits on both
sides. An unfinished backward search from blank is an underapproximation.
Absence from it must never prune a prefix.

### Retaining adjacent pairs through unbounded depth

The [second prototype](edge_pairs.cpp) retains a relation between
each pair of neighboring physical phases. A symbol holds both rows of
one phase. For old symbols u = (Bₛ,Xₛ) and v at the next phase, a
link carries the possible Aₛ producing the requested output in v.
In a closed walk u→v→w→…→u, the labels on the first two links are
independent. Project their product onto the corresponding two
predecessor symbols (A,B), and take the union over all closed walks.
Repeat using the eight resulting relations. Dropping correlations
between different pairs admits extra paths. Every genuine predecessor
remains covered by induction.

On [both sides at every width from two through five](search-results/engine/late/backward-pairs.csv)
the pair relations at convergence are identical starting from blank
or from the universe. This was checked bit for bit. At width five,
6,968,128 of 8,388,608 pairs remain on the outside and 7,329,408
at the mirror. None of the 6,499,456 replayed probe starts is rejected.
This result applies to the pair relaxation. The exact three-column
and wider questions remain open.

## What I would try next

Keep breadth layers. For one expensive parent, leave a **shared
phase variable** unresolved across several periods. Build short
transfers on its two sides, keeping the same value of that variable
until the sides meet. Extend only the side responsible for an
expensive failed probe. Retain failed subproblems only under their
complete boundary conditions. Compare the cost of constructing them
with the number of subsequent requests they actually serve.

There is a concrete diagnostic for a proposed backward abstraction.
Compare what it admits from blank with what it admits from arbitrary
continuation, then measure the difference on expensive forward probes.
If those sets coincide, the representation has lost the benefit of
knowing the end. Widen the shared context before running a deeper
iteration of the same abstraction.

This approach can remain exhaustive. Discard a prefix only under
a proved necessary condition. Reaching a cost limit keeps the
unresolved prefix. An existential witness answers a probe and does
not commit the search to that extension. Keep enough history to
reconstruct a solution, and verify actual returns by physical evolution.

## Repeating the measurements

These are standalone experiments. Run from the repository root. The
raw trial and parent files are local, native little-endian scratch
files. The two text seeds contain the block and record numbers, depth,
16 past rows, the lower bound and five domains. Each list starts with
its length. No cloud machine or full search is needed for these runs.

```sh
set -e
src=experiments/frontier
inputs=$src/search-results/engine/late
d=build/late
mkdir -p "$d"
for name in late_futures late_queue late_replay phase_graph phase_lift \
            phase_words phase_diagram edge_return edge_pairs
do
  g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -Isrc \
      "$src/$name.cpp" -o "$d/$name"
done
python3 -B "$src/ships.py" "$d"
ref=$d/b36s245-3c8-w20even-span2120.rows
for k in 7986-54 7927-243
do
  seed="$inputs/$k.txt"
  "$d/late_replay" "$seed" "$d/$k.trials"
  "$d/phase_graph" "$seed"
  "$d/phase_graph" --pairs --size "$seed"
  "$d/phase_graph" --pairs --four --save "$d/$k.bin" "$seed"
  "$d/phase_lift" "$seed" "$d/$k.trials" "$d/$k.bin"
  "$d/phase_words" "$d/$k.trials" "$k"
  "$d/phase_diagram" "$d/$k.trials" "$k" > "$d/$k-orders.csv"
  "$d/late_queue" "$d/$k.trials" "$k" > "$d/$k-cuts.csv"
done
set -- "$d/7986-54.trials" "$d/7927-243.trials"
for w in 2 3
do
  "$d/edge_return" --reference "$ref" "$w" "$@"
  "$d/edge_return" --phase --reference "$ref" "$w" "$@"
done
"$d/edge_return" --dense outer
"$d/edge_return" --dense mirror
for w in 2 3 4 5
do
  "$d/edge_pairs" "$w" "$ref" "$@"
done
```

For the comparison with one link omitted, add `--defer 5` (or another
slot from 3 to 7) to `phase_graph --pairs`. Use `--four --save FILE`
to write the sorted parents for a byte comparison with the explicit
run. An optional final argument after the seed checks a reference
ship along the way. Use it only on 7986-54. A graph budget stop
returns status 2. In the edge experiments `incomplete` means the
diagram or work budget was reached before convergence.

The following additional checks need the original full checkpoint.
Its SHA-256 is
`56b04a814bc7ee9cd147547047a317084bf8691be2f003db265c97403fa65eba`.

```sh
cpfile=build/wave/newarm/build/pilot-a30/s1874-580103509020
"$d/late_queue" "$cpfile" > "$d/queue.csv"
for h in 1874 1898
do
  "$d/late_futures" "$cpfile" "$h" 16
  "$d/late_futures" "$cpfile" "$h" 40
done
"$d/late_replay" --extract "$cpfile" 7986 54 | cmp - "$inputs/7986-54.txt"
"$d/late_replay" --extract "$cpfile" 7927 243 | cmp - "$inputs/7927-243.txt"
"$d/late_replay" --sample "$cpfile" 256 128 > "$d/sample.csv"
```
