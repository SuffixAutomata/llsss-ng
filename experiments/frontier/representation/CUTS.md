# Pricing a different cut in every branch

[Geometric derivation](GEOMETRY.md) · [Families and languages](LANGUAGES.md) ·
[Reproduction](README.md)

The geometric result permits many orders at the same literal width.
Does any order keep both the number of decisions and the number of
alternatives small? The answer depends heavily on what a decision
is allowed to know. Here **all trials are already recorded**. No
missing sibling is expanded.

## Three prices for a twenty-four-row block

Use the late B36/S245 3c/8 even-20 families A and B. The main tables
refer to T, all paths at entry to the 40-row probes. The CSVs also
cover L, the physical paths admitting sixteen additional rows, and
K, paths retained by the probes. The path sets, lexical restrictions
and censoring are described in [the data notes](README.md). A label
in this experiment is the value supplied by one row decision on
a branch with at least one recorded continuation.

* **Decisions** counts the number of supplied rows along one path
  under a common order. A forced output needs no decision.
* **Labels** counts the arcs of the resulting tree of *observed*
  choices. Each prefix is charged once. A chain resolving five rows
  has a single label. This favors long chains.
* **Candidates** counts all values satisfying the local physical
  constraints specified below, at prefixes of those observed paths.
  A candidate without a recorded continuation is charged once and has
  no recursive cost. This is optimistic. It omits the work of discovering
  that a branch is missing. Conversely the actual solver can avoid
  considering many candidates by carrying other information.

Each shape is an eight-vector of heights in 0..3. It indicates
exactly which of the 24 rows are known. Group the records by equality
on these rows, even when the positions have gaps. The [implementation](cuts.hpp)
refines exact integer partitions by one row at a time. A length-one
move at t requires

~~~text
F(y[t−16], y[t−8], x) = y[t−5].
~~~

N₁ is the number of such x including reflection and the exterior. At
t < 5 restrict x to the corresponding incoming list at the root. When
there are at least two pending outputs, t+3 is already known. Count
only x admitting a u with F(y[t−8],x,u) = y[t+3] to obtain N₂. Else
use N₁. The main candidate price uses N₂ wherever available. For q
above two it still tests only two targets. Tests are necessary for an
unbounded continuation. At a bounded end the free variables and
required zeros must also reflect the actual termination condition.

For a chain t, t−5, …, a given first x determines all the other rows.
Pull the inverse set of the last row back through each function in
turn. Distinct outputs have disjoint preimages. The last row is
where the N₂ filter applies. [An independent check](fibers.hpp)
tries all 1,024 inputs **forward** on every 4,093rd full record at
every chain length in range and compares the counts. A column in
the CSV also prices all intermediate preimage lists. This still omits
the cost of producing, intersecting and testing them.

## One order for a whole family

There are 1,334 saturated shapes in this box. Restricting to q ≤ 1
leaves 149 and q ≤ 2 leaves 1,021. The current
[period table](../../../src/rlife/frontier_order.hpp) uses only
q ≤ 1, allows at most two consecutive implicit phases, and stays
within a period. The period comparison below enforces those geometric
restrictions. Its cost model does not implement the solver's propagation.

For each shape and outgoing move the [first table](skyline.cpp) and
[chain table](composition.cpp) give the number of groups and local
candidate costs. The [dynamic program](skyline.py) adds each edge
price along the cheapest route to the common chronological endpoint.
It counts 10,831,343,140,103 common single-row schedules at q ≤ 2.
Each line below uses the indicated objective. Cross-prices are charged
to the **same schedule** on that line.

| Schedule and objective | A labels | A candidates | B labels | B candidates |
|---|---:|---:|---:|---:|
| Chronological | 8,407,576 | 77,923,869 | 8,800,538 | 108,672,599 |
| Period, minimize candidates | 8,663,038 | 77,438,479 | 8,706,569 | 107,634,438 |
| q ≤ 2, minimize labels | 7,523,780 | 107,164,150 | 8,135,601 | 161,430,803 |
| q ≤ 2, minimize candidates | 8,836,308 | 75,432,160 | 8,729,835 | 101,764,243 |
| q ≤ 2 with chains, minimize labels | 4,462,580 | 251,968,536 | 5,843,434 | 235,388,092 |
| q ≤ 2 with chains, minimize candidates | 8,834,171 | 75,429,163 | 8,045,494 | 101,731,088 |

Eight decisions per path suffice at the 16-row limit. With q ≤ 4
one can use seven. For example the following A schedule gives the
first row and chain length.

~~~text
3/1  11/3  19/4  22/5  20/5  23/4  21/2
~~~

The supplied positions are 3, 11 and 19 through 23. This realizes
the earlier [70-bit determining set](../FRAGMENTS.md#the-rule-gives-a-principled-set-of-places-to-ask).
It costs 256,296,651 final preimages or 440,555,106 including the
intermediate lists in A. Thus the attractive description of a record
does not give a cheap generator. The long-run result in
[Geometry](GEOMETRY.md) has neither the specified start nor the
specified end of this finite box.

[All schedules](../search-results/representation/orders.csv).
The columns 'inverse' and 'two' charge a scan of 1,024 for a compound
move, with N₁ and N₂ respectively for singles. 'possible' and 'limited'
charge the composed preimages with the two respective filters.
'generated' and 'filtered' include all intermediate lists. 'contacts'
counts observed arcs weighted by the number of resolved rows.

## Allowing different orders below different answers

At every observed partial assignment a move separates the records
into groups by their chosen value. Its price is the immediate cost
plus the sum of the optimum future prices of those groups. A fixed
shape with different assigned rows can therefore use different orders.
The [backward induction](adaptive.cpp) computes this exactly for each
objective. A cost may include alternatives missing from the roster.
Only the represented children have a future price. This is an oracle
on a fixed sample, with no estimate of the time to prove failure.

| Restriction | A minimum labels | A minimum candidates | B minimum labels | B minimum candidates |
|---|---:|---:|---:|---:|
| Period | 6,151,984 | 56,207,347 | 6,465,180 | 76,878,719 |
| q ≤ 1 | 5,982,041 | 55,349,784 | 6,370,611 | 75,772,541 |
| q ≤ 2 | 5,377,916 | 45,389,965 | 5,747,818 | 60,837,077 |
| q ≤ 2 with chains | 3,998,593 | 43,809,505 | 4,862,300 | 59,116,862 |

These are separate minima. With single rows and q ≤ 2 the analogous
minimum candidates on L are 56,734,225 and 77,410,751. The substantial
hindsight advantage persists when using the physical paths.

Picking the smallest immediate N₂ with chronological tie breaking
costs **127,955,031 and 201,736,600** on T. Even requiring a fourfold
reduction before deviating costs 113,577,257 and 133,127,877. Choosing
the largest instead costs 121,438,010 and 139,250,609. The actual
solver uses stronger lists, so this does not measure its policy.

For two independent adjacent decisions with fixed local counts nᵢ,nⱼ
and observed branching counts gᵢ,gⱼ, the prices through their common
cut are nᵢ + gᵢ nⱼ and nⱼ + gⱼ nᵢ. Choose i first if
(gᵢ−1)/nᵢ ≤ (gⱼ−1)/nⱼ. A wide list with just one surviving value
can be worth doing first. When a decision also creates a second
pending target or shrinks a relation, its effect on the subsequent
counts enters this comparison too.

[Adaptive A](../search-results/representation/A.all.adaptive.csv) ·
[Adaptive B](../search-results/representation/B.all.adaptive.csv).
Rows 0, 1, 2 denote period, q ≤ 1 and q ≤ 2. The 'folded' and
'limited' columns allow chains.

## What can be known at decision time?

A [policy table](planner.cpp) uses only the shape and the counts of
the earliest available decision and of one alternative. Fit it backwards
on A and freeze it for B, then swap. Each table entry averages the
difference between the two costs, continuing with the same policy
already fitted on the next layer. Pick the largest positive advantage
over the earliest row. Bins are 1, 2, 3, 4–5, 6–8, 9–15, 16–31,
32–63, 64–127, and 128 or more. Add 16 observations of zero improvement.
The cautious rule uses 128, requires 64 real observations and a 5%
average saving in that bin. Empty or rejected bins give zero. With
no eligible improvement the earliest row wins. Use single rows and
q ≤ 2. All prices below use N₂, including models that decide by N₁.

| Frozen policy | A candidates | A labels | B candidates | B labels |
|---|---:|---:|---:|---:|
| Earliest | 77,923,869 | 8,407,576 | 108,672,599 | 8,800,538 |
| Shape only | 78,233,356 | 8,453,427 | 113,723,313 | 9,008,885 |
| Pair of N₁ | 77,660,432 | 8,100,383 | 109,609,874 | 7,863,660 |
| Pair of N₂ | 76,337,854 | 7,929,735 | 110,938,602 | 8,043,252 |
| Relative gain using N₂ | 84,626,630 | 7,595,017 | 119,669,447 | 7,553,254 |
| Cautious using N₁ | **74,515,816** | **7,880,537** | **105,475,577** | **8,100,993** |
| Pair of N₁ only from row count 16 | 76,168,954 | 7,914,280 | 110,393,798 | 7,811,860 |

The cautious rule saves 4.37% and 2.94% of modeled candidate work.
Inspecting the other counts at every decision would require 6,654,314
and 5,544,495 extra counts. A single computation might already be
more expensive than the average saving per additional count. Some can
be skipped if the table never recommends an alternative. The same
frozen rule costs 94,975,083 and 139,913,534 on L versus 100,151,503
and 145,742,030 in chronological order. The two families come from
one width, rule and checkpoint. These are exploratory comparisons.

[All transfer, fit and sensitivity results](../search-results/representation/planner.csv).
The relative rule divides the cost difference by the sum of both costs.
Rows whose train and test columns coincide are **in-sample**.
The shape-only rule uses the unregularized mean.

## Is information already in the five projected lists enough?

At chronological depths 4, 9, 14 and 19 in T, restore the actual
lists on every distinct prefix by replaying only its saved choices.
This tiles the last 20 rows with four five-row blocks. Freeze the five
visible lists and all five binary links of the projected ring at the
start of a block. Check every observed block against them. Let R be
the set of cycles satisfying these links. This is a necessary relaxation
of the rest of a continuation. Middle rows hidden on different links
are witnesses to their individual links.

The [ring calculation](section.hpp) forms Boolean reachability matrices
along every segment of the ring. To count a projection onto any nonempty
subset of the five sites, bridge the omitted sites by those Boolean
matrices and count closed walks on the retained sites by ordinary
integer matrix products. With some sites pinned, candidate values at
an unknown site are the intersection of the two reachable sets from
the nearest pins on either side. With no pins use the diagonal of the
full Boolean product. These formulas count each projected assignment
once, regardless of how many completions it has.

The [block experiment](sections.cpp) compares ordering policies at
each observed partial assignment, charging all local candidates as
before. In particular the best **common** order for fully enumerating R
minimizes the sum of its successive projection sizes. A different
oracle can see which groups occur in T. Only the second one gets to
choose its next question separately on every observed branch.

| Last block only | A | B |
|---|---:|---:|
| Prefixes at row 19 | 358,905 | 245,596 |
| Distinct observed blocks | 2,993,096 | 3,506,360 |
| All admissible cycles R | 39,088,456 | 109,100,800 |
| Pair tests to build R | 22,928,031 | 36,306,432 |
| Chronological with R frozen | 14,953,040 | 20,979,625 |
| Smallest initial list | 14,042,739 | 22,100,106 |
| Best common order for R at each prefix | 13,968,169 | 21,998,345 |
| Smallest conditional support | 13,875,784 | 21,532,789 |
| Oracle using R and the observed groups | 10,764,394 | 14,831,749 |
| Actual advancing lists, before first direct test | 10,765,585 | 13,845,391 |
| Advancing lists, after first direct test | **10,721,708** | **13,250,410** |
| After that test and membership in R given earlier pins | 10,711,898 | 13,207,714 |

The last three lines count list entries. Restore
the real solver's smaller lists on the chronological path and charge
the list **once per distinct parent**. Test all its entries against
the current successor list. This omits work on prefixes with no
observed continuation, lexical skips and the cost of the test itself.
The next row is never actually extended unless present in T.

At this cut exploiting the old ring *in addition* removes 9,810 and
42,696 remaining entries, 0.09% and 0.32%. Maintaining the moving
lookahead matters more here than optimizing the order over a fixed
block. The oracle comparison is local to this question. For the
previous block in A the frozen oracle costs 1,588,120 versus 1,844,290
after the moving direct test. The advantage varies with position.

[All A blocks](../search-results/representation/A.sections.csv) ·
[All B blocks](../search-results/representation/B.sections.csv).
'marginals' orders the initial cycle-supported counts, 'split' breaks
ties in the conditional minimum by minimizing the larger unpinned gap.
'retained' intersects the moving lists with the conditional ring before
the direct test. 'both' uses both restrictions.

## How to preserve exhaustiveness

Each permitted choice fixes a previously unknown row. The chain
determines the same outputs that the original rule requires. Exact
preimages form a disjoint cover indexed by the value of that first row.
A row on any actual continuation passes the one- and two-target tests.
A projected filter may exclude a value only if it is necessary under
the current incoming restrictions. A missed heuristic prediction can
therefore change the traversal order without omitting a solution.

To implement such an order, retain outstanding target rows, the known
input pairs, all pending list or joint restrictions and a correct
description of unfinished work. Comparing a lexical lower bound in
the new choice order would be incorrect. Maintain it in chronological
coordinates until the first unequal position is settled. Restore
chronological order at the common cut. Check nonemptiness, symmetry,
permitted start, required blank end, period or preference flags and
any depth limit with the correct original semantics. Permit a terminal
witness before the common cut, for example by explicitly considering
accepted zero padding and checking the earliest legal end. Preserve
one predecessor for reconstruction. The offline prices do not
implement those solver obligations.

The next fair comparison would allow the second pending output
while updating real support as the cut moves. The measured menus
give no reason to retain a five-row block unchanged or to replace
the current engine with an unconditional minimum-list scheduler.
