# Which conditional relations have to be different?

[Approximate rank and simultaneous width bounds](APPROX_RANK.md) ·
[Choosing different cuts in different children](CUTS.md)

The same legal path can be represented in many ways. Fix the
[phase coordinates](../LATE.md#a-direct-construction-using-physical-time-phases)
of the late even-20 experiment to expose the effect of *order* and
of changing the *question*. One symbol consists of rows s, s+8,
s+16 packed in that order, least significant first. The five s
values are 5, 3, 6, 4, 7. The remaining nine rows are determined
by the rule and the common past. A bit mask or order below indexes
the five slots starting at zero.

| Finite language | A | B |
|---|---:|---:|
| T, paths entering a 40-row probe | 2,993,096 | 3,506,360 |
| L, physical paths with 16 more rows | 3,976,656 | 4,622,525 |
| T ∩ L | 2,712,575 | 3,060,374 |
| K, retained by the probe including budget stops | 30,632 | 15,216 |

L comes from an independent construction that omits the inherited
lexical bound. T can contain paths outside L because its projections
test different necessary conditions. K ⊆ T ∩ L was verified directly
here. The 280,521 and 445,986 T members outside L incurred just
361,172 and 595,832 probe choices. Rejecting them at no cost saves
only 0.30% and 0.76% of the original probe work.

## Exact enumeration with a free choice of order

After assigning a subset M of slots, collect the set R of remaining
tuples. All contexts with this same M and R can use the same node.
For any next slot j there is one arc per present value leading to
the corresponding new residual. The [catalogue](language.hpp) builds
these nodes for all 32 subsets. It compares the actual sorted sets,
checks the child cardinalities for every available next slot and
checks injectivity at full assignment.

A useful lower bound allows **a separate decision at every node**.
Let f(M,R) count all distinct partial assignments on M whose residual
is R. A deterministic enumeration tree can reach a given partial
assignment at most once. At every earlier branch the assignment
fixes the answer uniquely. Thus an arc out of this node can be
traversed in at most f(M,R) contexts when unfolding a shared diagram.
Charge each encounter with the outgoing list its length divided by
f. Total charge cannot exceed the stored arc count. A lower bound
on that charge is the following dynamic program, with zero at the
empty suffix.

~~~text
B(M,R) = min over remaining slots j of
         [number of values at j / f(M,R)
          + sum over those values x of B(M∪{j}, R conditioned on j=x)].
~~~

Induction on remaining slots proves the inequality even if occurrences
of the same residual use different orders. This is a bound for
deterministic explicit arcs, one per present value, reading each slot
once to enumerate full tuples. It permits sharing only for equal
residual relations on the same remaining slots. New coordinates,
set-valued arcs, arithmetic circuits, relational joins and a decision
about a promised input can escape the bound.

The [order experiment](free.cpp) first checks all 120 fixed orders.
For an adaptive starting order use the minimizers above, plain tree
cost, an intermediate charge using √f, or the best fixed order.
Then try changing one decision at a time. Exact reference counts
charge additions to the active DAG and subtract subgraphs that would
lose their last incoming arc. Accept strict improvements and sweep
in alternating directions until stable. Verify membership of every
original tuple on each new best result. Counts below are stored arcs.
The displayed lower bounds are rounded down.

| Language | Fixed | Best found | Lower bound | Saving vs fixed |
|---|---:|---:|---:|---:|
| A, L | 2,988,529 | 2,647,112 | 2,494,665 | 11.42% |
| B, L | 3,599,048 | 3,360,966 | 3,114,269 | 6.62% |
| A, T | 2,283,492 | 2,038,532 | 1,935,778 | 10.73% |
| B, T | 2,778,743 | 2,532,693 | 2,345,519 | 8.85% |
| A, K | 39,581 | 38,411 | 36,658 | 2.96% |
| B, K | 23,342 | 22,848 | 21,846 | 2.12% |

The sharing-aware initialization gave the best final count on all
six sets. Minimizing unshared tree size can be actively misleading.
For example A, L initially needs 3,892,160 arcs under the tree
policy and 2,719,274 under the sharing-aware one. The gap between
the best known diagram and the lower bound for A, L leaves at most
another 5.8% of its arcs available through order alone.

### A different storage unit

Group values with the same destination at one node and intern equal
sets across nodes testing the same slot. Charge 32-bit words. Assume
one word per node for an offset and slot, two per interior arc and
one per terminal arc. A nontrivial shared set costs its length plus
one word, with two per use. Keep explicit arcs whenever cheaper.
This gives a storage estimate with no allocation, alignment or lookup
cost. The best estimates among all visited orders on T fall from
4,810,820 and 5,744,277 words for the ordinary best fixed diagrams
to 3,805,129 and 4,818,927 with set sharing and order changes. The
best order by arc count need not be best by size. A plain five-word
list costs 14,965,480 and 17,531,800 words.

[Fixed and free orders on A, T](../search-results/representation/A.all.free.csv) ·
[B, T](../search-results/representation/B.all.free.csv) ·
[A, L](../search-results/representation/A.lag.free.csv) ·
[B, L](../search-results/representation/B.lag.free.csv) ·
[A, K](../search-results/representation/A.kept.free.csv) ·
[B, K](../search-results/representation/B.kept.free.csv)

## What if the input is already legal?

A generator may guarantee that its output belongs to T. A filter
then needs to distinguish a target only from the other members of
T. It can answer arbitrarily outside the promised universe. Three
tests use exactly this distinction.

* **physical** uses T ∪ L, targeting T minus L. Every projection
  certifying failure here is absent from all of L.
* **in16** targets the same failures, promising only T. A signature
  that works here might rule out an element of L outside T.
* **keep** distinguishes K from T minus K. It includes caps on the
  safe side. This is specific to the saved seeds and their bounds.

Two controls shuffle the 16-row and retention labels within T. They
preserve the target count. They illustrate how easily a rare
assignment can look informative on a sparse input population.

### Certificates in hindsight

A certificate specifies the exact values of some slots. It is pure
if every promised tuple with those values has the same label.
[All 31 nonempty subsets](partial.cpp) were tried. At size k, a tuple
is settled if *some* subset of at most k slots is pure for that tuple.
This grants free knowledge of which slots to inspect.

| In T, distinguishing K | A | B |
|---|---:|---:|
| Failed probes settled with one slot | 1,292,837 | 1,512,518 |
| Failed probes settled with at most two | 2,871,453 | 3,426,400 |
| Failed probes requiring all five | 113 | 35 |
| Retained probes requiring all five | 7,268 | 6,367 |
| Same last line after shuffling | 2,720 | 2,618 |

The two-slot negatives cover 63,705,345 and 50,424,382 choices.
The counts of required five-slot positive certificates show a
different kind of difficulty. Many of the retained paths have at
least one failed neighbor agreeing with them on **each** selection
of four slots. Those neighbors can be different for different slots.

Suppose a positive classifier is the union of pure signatures and
everything else gets the other label. For target t let b(t) be the
largest number of targets covered by any pure signature containing t.
Any such signature covers total weight at most one when t has weight
1/b(t). The sum gives a lower bound on the number of terms. Charging
the smallest ratio of signature length to covered targets yields
a corresponding lower bound on the number of words. As a constructive
upper bound choose a largest signature per target and take the union.

| Target | A lower / constructed terms | B lower / constructed terms |
|---|---:|---:|
| Physical failures, T ∪ L | 200,704 / 206,678 | 274,315 / 288,965 |
| Same failures, T only | 192,873 / 200,064 | 261,088 / 278,945 |
| Retained probes, T only | 28,011 / 28,150 | 14,707 / 14,718 |

The integer bounds here round up the fractional weights. For the
retained path sets this particular type of positive motif cover
needs almost one term per retained path even with all illegal
queries ignored.

### What can the solver ask before seeing the answer?

[Optimize the decision tree](legal.cpp) on the promised universe.
A pure node is terminal. Otherwise choose a next slot j and pay the
number of tuples at that node plus the sum of optimal costs in its
children. Minimize over j. Replacing tuple counts by the sum of
observed trial costs optimizes work-weighted reads. This is an exact
optimum in each stated model. It gives the solver the whole trained
tree in advance, including all its labels.

| K on T | Fixed reads | Adaptive reads | Fixed, work-weighted | Adaptive, work-weighted |
|---|---:|---:|---:|---:|
| A | 1.989 | 1.954 | 3.228 | 3.025 |
| B | 1.988 | 1.971 | 3.035 | 2.892 |

A separate dynamic program gives each mixed node one constant default
label. It stores an explicit edge for each mixed child and for the
less frequent of the two types of pure child, counting **values**.
The minimum tree sizes for K are 51,291 and 30,812 explicit edges.
Interning identical tests after this optimization gives 40,074 and
24,193 edges, with 12,905 and 10,328 nonterminal nodes. Every output
was checked on the promised inputs. An already known, indexed T would
also permit a bitmap or a sorted list of positive ordinals. These are
results about the labels. Producing T and obtaining its labels are
still real costs.

[A purity](../search-results/representation/A.pure.csv) ·
[B purity](../search-results/representation/B.pure.csv) ·
[A covers](../search-results/representation/A.covers.csv) ·
[B covers](../search-results/representation/B.covers.csv) ·
[A promised decisions](../search-results/representation/A.legal.csv) ·
[B promised decisions](../search-results/representation/B.legal.csv)

## How much extra work buys a smaller outer relation?

The [product experiment](rectangular.cpp) allows a node to stop and
replace its residual by the Cartesian product of all remaining unary
projections. The exact language is contained in the result. Incoming
paths of the DAG are disjoint, so the extra tuples can be counted by
summing child cardinalities through the actual policy. For a product
the local surplus is the product of list sizes minus the residual size.
This includes combinations a real generator might never produce.

Use the same cost per explicit arc as above, with a node header,
lengths and literal lists for a product. For an exact variant charge
one word per remaining coordinate of each omitted tuple as a hole.
This counts the correction table without constructing it. For an
outer estimate, add λ times the number of extra tuples, with the
penalty paid **per occurrence**. Optimize the sharing-aware charge
and report actual reachable node costs. The menu omits product nodes
of cardinality at least 2³²−1. The price is in nominal words.
Check every promised input against the resulting uncorrected product.

| Language | Ordinary words | Exact with holes | λ = 1/128 words | Extra combinations | Extra on T | Old work under these T extras |
|---|---:|---:|---:|---:|---:|---:|
| A, L | 5,252,143 | 5,248,527 | 3,080,634 | 59,924,299 | 191,591 | 251,005 |
| B, L | 6,666,343 | 6,663,528 | 3,790,076 | 72,376,338 | 342,281 | 465,760 |
| A, K | 87,653 | 87,536 | 64,927 | 959,608 | 82,992 | 21,664,718 |
| B, K | 55,069 | 54,756 | 41,134 | 490,800 | 60,410 | 12,805,784 |

The small exact savings matter less than the difference in
**how the structure is used**. Enumerating the approximate L would
emit tens of millions of extra tuples. Testing the exact outputs of
T against the same structure encounters far fewer, and those failures
were cheap anyway. On K, a comparatively small number of incorrect
admissions entails a large fallback bill. A product node must retain
its exact parent restrictions, or be tested again on refinement.
An approximate prefix with no possible predecessor can never serve
as a witness.

[A, L](../search-results/representation/A.lag.rectangular.csv) ·
[B, L](../search-results/representation/B.lag.rectangular.csv) ·
[A, K](../search-results/representation/A.kept.rectangular.csv) ·
[B, K](../search-results/representation/B.kept.rectangular.csv)
