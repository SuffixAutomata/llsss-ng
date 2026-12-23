# Using the multiplicity of hidden rows to choose where to look

The projected engine often asks whether **some** missing row can
satisfy a local relation. Two choices can both pass that test while
one has hundreds of ways to work and the other has one. Counting
those ways gives a useful distribution on the **next row**.

In a late B36/S245 3c/8 even-20 job, the 24 rows of the supplied ship
rank **41st of 2,993,096** by a product of these local probabilities.
They appear 817,250th in lexical order. A bounded pass using squared
weights and at most 1,024 prefixes at a depth also keeps that path.
It would visit 114 recorded trials in this job. But with the same
settings only 353 of 2,081 overlapping 24-row windows on the whole
ship pass. The first result shows a real local signal. The second
explains why I would always retain the deferred work.

[Interactive budget and path plot](../search-results/representation/explorer.html#weights) ·
[Integer bounds](../search-results/representation/mass_tickets.csv) ·
[Across jobs](VOLUME.md) · [Shifted intervals](GRID.md) ·
[Reproduction guide](README.md) · [Previous stopping experiment](TRIAGE.md)

Everything here is calculated from known paths, including the
negative results of their recorded probes. No new path was searched.
The 24 rows in this example are an intermediate stretch of a known
solution. A probe success means that 40 more rows were witnessed,
with no guarantee of an eventual ship. A budget stop remains open.
These are choices and probabilities. They do not measure a speedup
in an exhaustive run.

## A local distribution with a precise meaning

At the first unassigned row 0 let y be the known past and use the
following assumptions.

* The speed is coprime k/p, 0 < 2k < p, with d = p−k. Use the actual
  mirror or open edges and the quiescent exterior in every F.
* The d current lists Dᵢ contain values of the next rows Xᵢ, indexed
  from zero. Each value already satisfies its defining equation
  F(y[i−2p], y[i−p], Xᵢ) = y[i−d].
* Count physically allowed extensions of H rows starting inside
  these lists. Each distinct assignment counts once. The count
  ignores the solver's future pruning and any later lexical bound.
  Restrict to the currently eligible part of D₀ when choosing x.
  The live job still has to enforce its full bound and all other
  restrictions.

For fixed H, let Z(x) be the number of these extensions beginning
with x. Normalize Z over the eligible next rows. This is exactly
the first-row marginal of a uniform distribution on this finite set
when it is nonempty. Applying the same rule at the next decision
moves the horizon forward. The product of those probabilities is
a **proposal for a long path**. It need not be uniform on long
paths or calibrated to the probability of ultimately finding a ship.

### From p to p+d rows

For H = p, each of the k omitted rows m = X[d+j] can be chosen
independently once Xⱼ is fixed. For 0 ≤ j < k set

~~~text
Iⱼ(v) = { m | F(y[d+j−2p], y[d+j−p], m) = v }
Nⱼ(v) = |Iⱼ(v)|.
~~~

Only N₀(x) affects the relative weights of different x. With H = p+r,
0 ≤ r ≤ d, the extra inputs Uᵢ at p+i for i < r must also obey

~~~text
F(y[i−p], Xᵢ, Uᵢ) = X[i+k].
~~~

If i+k < d, this is an edge from Xᵢ to X[i+k]. Weight it by the
number of Uᵢ producing that target. Otherwise it reaches an omitted
m. Give the edge from Xᵢ to X[i+k−d] the number of Uᵢ producing any
m in I[i+k−d] of that target. This **replaces** that target's N factor.
Every U determines one m, so multiplying by N again would count it
twice. The U inputs on different edges are distinct.

At r = d there is a single cycle, with successor i+k modulo d. A
product of edge weights counts the assignments of the extra inputs
for a fixed tuple X. Sum over the other X to obtain the weights at
X₀. Condition on each value of a smallest layer and propagate counts
from there to X₀ along both arcs of the cycle. Multiply the two
answers for the same starting value before summing. If the smallest
layer is X₀, use one whole circuit back to that value.

At r < d the active edges form disjoint paths. The components away
from X₀ contribute a common factor. If one of them is impossible
there is no physical extension on this horizon. Otherwise it cancels
in the marginal. Only one path needs to be counted. Starting at the
two endpoints, pass the counts toward X₀, including any remaining
unary N there or upstream. Multiply where the two passes meet.

### Two neighbors suffice at 3c/8

Assume 2k < p < 3k. Let j = d−k = p−2k. At r = j+1 the edge
arriving at slot zero becomes active for the first time. The
component is precisely j → 0 → k. There is no incoming active edge
at j, since its predecessor is 2j > j. The outgoing edge of k is
inactive since k > j. Therefore the following score is proportional
to the number of **2d+1 physical rows** for this choice.

~~~text
C(a,b,v) = number of u such that F(a,b,u) = v

O(x) = sum over v in Dₖ of C(y[−p], x, v)
J(x) = sum over z in Dⱼ of
         Nⱼ(z) × sum over m in I₀(x) of C(y[−2k], z, m)

W(x) = J(x) × O(x).
~~~

This uses an 11-row horizon at 3c/8, nine at 3c/7 and seven at
2c/5. At 3c/8 the component uses slots 2, 0 and 3. Slots 1 and 4
form the other component. The [implementation](row_mass.hpp)
can enumerate just those m with at least one incoming support. The
other terms would be zero. Across the supplied paths it agrees on
all **64,086** next-row values checked against the longer graph
calculation for the three eligible speeds, including the second
start from archived job A.

There is an important distinction between an **exact zero** and a
small probability rounded down to zero. A zero in either necessary
factor rules out a word on this horizon, if the domain assumptions
hold. A ship can be extended by blank rows in these quiescent rules.
On all 3,779 measured cuts at the three eligible speeds, 2,590 of
64,086 options have W = 0. Every one already has O = 0, which the
first outgoing test in [the projected extension](../../../src/rlife/row_support.hpp)
detects. Requiring support around the complete cycle rules out 256
more options across 56 cuts. Later checks in the ordinary extension
can already catch some of those. The short count's new information
here is the relative weight of positive options. These totals include
the boundary padding and both starts of even 20.

For k = 1 the arriving edge closes the ring. Use the full cycle at
the same horizon 2d+1 = p+d. For other speeds the open component
may include more than two edges. The two-neighbor shortcut assumes
the inequality above.

### A worked decision

At the [saved A cut](../search-results/engine/late/7986-54.txt) the
last 16 rows are

~~~text
192 16 164 264 48 48 0 120 48 16 44 16 48 0 40 56
~~~

Each integer represents ten cells, bit zero nearest the even mirror.
D₂ contains 104 and 136. D₃ contains 48, 49, 50, 104, 105, 176,
177, 178, 304, 305 and 306. For each possible X₀ the first counts
are as follows. The projected count in the last column counts just
the five explicit rows when they have a common cycle of support.

| x | N₀(x) | Distinct supported m | O(x) | J(x) | W(x) | Projected count |
|---:|---:|---:|---:|---:|---:|---:|
| **32** | 50 | 22 | 96 | 6,536 | **627,456** | 1,590 |
| 33 | 8 | 4 | 77 | 992 | 76,384 | 2,576 |
| 36 | 7 | 4 | 86 | 560 | 48,160 | **3,016** |
| 200 | 3 | 2 | 24 | 140 | 3,360 | 2,380 |
| 201 | 1 | 1 | 19 | 76 | 1,444 | 1,190 |

The ship chooses 32. The projected counts put it fourth. The new
weight gives it 627,456 / 756,804, about 83%. The
[independent checker](verify_mass.py) evaluates the cells including
the halo, enumerates all 65,340 tuples of the supplied lists and
checks the marginal at every horizon from eight through thirteen.
It also checks the projected counts, including the effect of keeping
or dropping the multiplicity of hidden inputs.

One earlier decision illustrates the failure mode. At height 1,863
the ship needs row 800. It has weight 80 out of 4,544, **last of
twelve**. Counting all thirteen rows still puts it last. The
[examples table](../search-results/representation/mass_examples.csv)
includes every alternative at these cuts and at 1,922.

At height 1,898 the chronological replay from blank has list lengths
5, 9, 2, 11, 57. The checkpoint has 5, 9, 2, 11, 66 with the same
physical past. The projected counts total 10,439 and 10,752.
The 11-row score coincides at this cut because it does not use D₄.
Later scores can differ. The archived comparisons below use the
actual saved lists and inclusive bound. The ship follows the first
bound symbol 32 and then chooses 32 above the next bound symbol 20.

## A bounded first pass that can be resumed

Assign the root M = 2⁴⁴ integer units. At a node with m units,
score **every** eligible value in the current list. For one option
give it the whole amount. Otherwise use W or W².

~~~text
child(x) = floor(m × score(x) / sum of scores)
~~~

An all-zero list can be handed to the ordinary exact procedure.
This situation never arose on a scored prefix of the archived trials.
A zero share carries no inference about death. At a threshold s > 0
continue only through choices with at least s units. The solver may
do this depth first. No priority queue is necessary. The shares
never increase along a path, so the selected trials are exactly
those meeting the final threshold. Rounding loses less than one
unit per step along each path, hence less than 24 units relative
to its exact probability times M for a trial.

**Width bound.** The sum of child amounts is at most the parent's.
At most floor(M/s) attempts at a given depth can meet the threshold,
including attempts that fail immediately. This bounds the number of
generation choices through 24 rows by 24 floor(M/s). It does not
bound the number of values that must be scored, the cost of probing
a selected trial or the number of choices after a full fallback.
The [interval variant](GRID.md#one-integer-per-end-of-the-interval)
keeps this width limit for power-of-two budgets and also selects
some smaller shares. Its [restart test](receipts.hpp) uses the
same archived trials.

**Using the trace to tighten the bound.** The
[original recorder](../late_replay.cpp) tried every eligible letter
in order from these two inputs through 24 rows, applying Standard
joins. Every prefix that made it to row 24 is in T. At a proper
prefix of T all incoming lists and the remaining lower bound are
recoverable. Score every option. Count one generation choice for
each selected edge. Recurse only along recorded edges. A selected
edge into an absent subtree with share a after h rows costs at least
that one choice and at most

~~~text
1 + (24−h) floor(a/s).
~~~

This subtree contains no 24-row trial under that same transition
rule, so no probe is charged there. Exits into absent subtrees are
disjoint. Charge every selected trial its complete recorded 40-row
probe, including 8,192 for each cap. The
[integer calculation](mass_tickets.cpp) uses 128-bit products. At
ten bits per row W ≤ 2⁴⁰, since J ≤ 2³⁰ and O ≤ 2¹⁰. Even M W² fits.
The [results](../search-results/representation/mass_tickets.csv)
use b from 0 to 24 with s = M / 2ᵇ. Thus b = 10 allows 1,024 choices
at any generation depth of this job.

| Job | Weight | b | Trials | Confirmed | Caps | Known ship | Total choices in pass |
|---|---|---:|---:|---:|---:|---|---:|
| A | W | 14 | 32 | 19 | 3 | No | 84,148–202,057 |
| A | W | 15 | 132 | 66 | 18 | Yes | 398,243–655,463 |
| A | W² | 9 | 55 | 36 | 7 | No | 172,657–173,477 |
| A | W² | 10 | 114 | 73 | 14 | Yes | 371,167–372,990 |
| B | W | 15 | 236 | 78 | 9 | | 395,884–649,487 |
| B | W² | 10 | 92 | 48 | 1 | | 170,793–172,292 |

The fixed thresholds are a sweep on these data. Job B has no supplied
reference path. A full pass through T cost [142,723,121 / 109,183,958
choices](../search-results/engine/late/replay.csv). The small passes
answer a much smaller question. Even the probes can require future
work if they hit budget. For example, at A with W² and b = 10,
1,301 recorded generation edges and 28 exits meet the threshold.
At most 1,823 further generation choices are possible below the exits.
Probes cost 369,838. At the recorded branching decisions 12,324
options had to be scored. Unobserved parents have an unknown scoring
cost.

For a more direct comparison of **ordering**, set the threshold in
hindsight to the precise share of the known 24-row ship extension.
For W this is 955,004,031. There are 41 trials at or above it,
one at equality. They include 23 confirmations and four caps.
The total bill to expose them is bounded by 110,519–245,266 choices.
For W² the share is 27,141,603,557, with rank 69 and a bill of
211,161–212,221. In lexical order the probes alone up to and
including the ship cost 34,200,611. A solver does not know the
right threshold in advance. Finding the first *arbitrary* positive
can be much easier. In A the first lexical confirmation costs
1,642 probe choices. W needs four trials and 2,044 probe choices
at the best confirmation's threshold. In B that comparison is
5,544 versus 136.

### How to retain exact coverage

Start with an ordinary breadth-first job and its exact remaining
range. At the first low-share edge of a prefix, save that edge as
pending in its original context. Consecutive deferred letters can
share a range. For any postponed trial the first such edge is
unique. Its descendants cannot be charged again at a later low-share
edge since the pass stops there. Every possible answer therefore
stays represented by an attempted branch, a surviving child job,
a pending probe or a deferred range. This relies on the ordinary
soundness of each rejection. The priorities can be arbitrarily bad
without affecting the proof.

One implementation would keep a parent with a mask over untried
letters, its original lists, bound, prefix, remaining depth and
ending state. An alternative would regenerate the same decisions
from the unchanged parent and a frozen policy, taking care to store
an exact cursor if interrupted during either pass. A change in lists
or in the eligible range changes the normalization. Recomputing a
different partition after a restart could skip work. Keep ownership
separate from the score. The [lossless compressor](QUEUE.md) is one
way to retain the old inputs.

For a strict breadth layer, drain the deferred jobs and unresolved
caps before publishing the next complete layer. A first-solution
priority pass can advance selected jobs before that if the rest stay
recoverable and are serviced fairly. A bounded negative result still
requires complete coverage under its specified limit. No claim about
unbounded termination follows from a probability distribution.

## Why use short blocks?

[All trajectories](../search-results/representation/mass_rows.csv) ·
[Scores](../search-results/representation/mass_summary.csv) ·
[Window counts](../search-results/representation/mass_windows.csv)

The [row measurement](mass_rows.cpp) follows all seven
[verified ships](SUPPORT.md) from blank and the late part of even 20
again from job A. Compare each admissible row with the actual ship's
next row. The main summaries use the path from blank, omit the first
2p active rows and stop before the final blank padding. Flattened
height h includes the original 2p leading blank rows.

Measure the total negative log₂ probability of the actual decisions.
This is an ideal code length with a known start and number of rows.
It also measures the difficulty of sampling exactly that path by
independent draws from the indicated conditional distributions. The
figures do not estimate how many different ships a sample could hit.

| Case | Decisions | Uniform D₀ | Projected | Keep hidden rows | H = 2d+1 | All p+d | Strict last at 2d+1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| B36/S125 c/6 odd 15 | 237 | 454 | 376 | 249 | 164 | 164 | 6 |
| B36/S125 c/6 even 16 | 284 | 539 | 442 | 275 | 162 | 162 | 6 |
| B36/S245 2c/5 odd 19 | 392 | 658 | 621 | 401 | 259 | 248 | 9 |
| B36/S245 3c/8 even 20 | 2,104 | 4,136 | 3,722 | 2,251 | 1,456 | 1,387 | 34 |
| Life 3c/7 odd 29 | 945 | 4,321 | 3,758 | 1,702 | 1,059 | 973 | 4 |
| Life c/5 asymmetric 11 | 432 | 980 | 819 | 561 | 407 | 407 | 13 |
| Life c/6 asymmetric 12 | 962 | 2,900 | 2,392 | 1,450 | 927 | 927 | 9 |

The three cycle columns count the same supports. **Projected** counts
each feasible tuple of the d explicit values once. **Keep hidden
rows** counts distinct assignments of all p first rows admitting the
additional d rows. **All p+d** counts every full assignment. A strict
last is a choice with at least one competitor and all other
positive-weight rows strictly preferred. On even 20, W picks the
ship's row uniquely first 1,732 times, including the trivial decisions.
In 53 decisions the ship would lose even with the best tie break
when taking the top half rounded up.

The extra equation at H = 2d+1 matters. On even 20, H from eight to
thirteen costs 2,386, 2,136, 2,136, 1,456, 1,432 and 1,387 bits.
At ten only the other component has changed. At eleven the incoming
factor at zero becomes active. Life odd 29 has the corresponding
drop from 1,610 to 1,059 at nine. A preference for sparse rows
alone, weighting each by 4 to the power of minus its population,
costs 3,330 / 2,715 bits on these two paths. The local counts contain
information beyond this preference.

Start a fresh integer budget independently at every possible position.
Test whether the whole block remains accessible. These windows overlap.
They count chances to follow a particular supplied witness, conditional
on having already reached each start.

| Case | Length | Weight | Windows | Median bits | Worst bits | Kept at b = 10 | b = 16 | b = 24 |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| Even 20 | 8 | W | 2,097 | 5.10 | 17.68 | 1,933 | 2,091 | 2,097 |
| Even 20 | 16 | W | 2,089 | 10.60 | 24.89 | 888 | 1,840 | 2,086 |
| Even 20 | 24 | W | 2,081 | 16.26 | 33.88 | 137 | 983 | 1,928 |
| Even 20 | 24 | W² | 2,081 | 15.44 | 45.07 | 353 | 1,100 | 1,725 |
| Odd 29 | 8 | W | 938 | 8.58 | 22.03 | 607 | 924 | 938 |
| Odd 29 | 16 | W | 930 | 17.23 | 32.68 | 27 | 343 | 820 |
| Odd 29 | 24 | W | 922 | 26.22 | 45.33 | 0 | 2 | 329 |
| Odd 29 | 24 | W² | 922 | 26.69 | 62.45 | 3 | 103 | 358 |

The 24-row window starting at 1,447 is the hardest even-20 case
under both W and W². The slope and tail differ substantially between
the two ships. This suggests checking an eight-row first pass and
measuring the accumulated information cost of each surviving path.
The promise of the late example is highly local. Replenishing a
budget separately for each survivor can still grow an enormous tree.
A global queue and its memory limit remain necessary.

The 5,535 cuts reached from blank also supply a small independent
test of [singleton reconstruction](REBUILD.md). The true row was
present in every relevant list at every cut. Rebuilding removed
29,098 of 1,212,473 stored entries and added none here. The code
also compares the table support test with literal output enumeration
for 209,695,035 candidate pairs on these paths.

## Prediction, ordering and actual work

There are two different populations in the following tests.

### Ordering the recorded trie

[Calculation](mass_order.cpp) · [All prefix depths](../search-results/representation/mass_order.csv)

Consider each prefix with at least two children **in T** and at least
one confirmed trial somewhere below it. There are 79,133 such prefixes
in A and 44,562 in B. A first child scores a hit when it contains a
confirmed trial. Use descending weights and an independent uniform
tie order at every parent. The first column is the fraction of these
forks giving a hit on the first child, averaging ties exactly. The
next columns price an entire first pass through the groups formed
by the first 16 rows, stopping at one confirmation per group. They
charge only the actual 40-row probe choices. The cost of discovering
the trie, scoring it and later visiting the deferred work is omitted.

| Order | Hit A | Hit B | Choices A | Choices B |
|---|---:|---:|---:|---:|
| Lexical | 47.94% | 53.15% | 18,205,832 | 8,751,700 |
| Uniform sibling order | 41.12% | 32.65% | 17,833,587 | 8,539,535 |
| N₀ alone | 56.38% | 58.51% | 17,748,861 | 8,410,483 |
| Child product | 61.38% | 63.56% | 17,972,855 | 8,307,346 |
| Both adjacent counts, omit Nⱼ | 67.52% | 67.96% | 18,141,635 | 8,276,405 |
| W | 67.84% | 68.07% | 18,075,025 | 8,322,056 |

The random comparison shuffles siblings, preserving each subtree.
The [earlier control](TRIAGE.md) shuffled all trials within the group.
For exact tie pricing, take the highest score among successful children.
All higher-scored children fail and are paid for in full. If m
successful children tie at that score each is first with probability
1/m. Each failed child tied with them is paid with probability
1/(m+1). Combine their expected costs from the bottom up.

The lexical and reverse counts agree with the earlier experiment.
The difference between W and lexical on this bill is just 0.72% /
4.91%. At h = 8 the same comparison goes from 628,343 to 538,376 in
A but from 523,695 to 557,240 in B. A fork success does not measure
the cost of reaching that success. Reordering one list at a time
is also different from prioritizing **whole paths** by multiplying
the conditional probabilities, which is what the integer pass does.

### Drawing a path from the original job

[Local probabilities](mass_prefix.cpp) · [Mass by depth](../search-results/representation/mass_prefix.csv) ·
[Summation](mass_outcomes.py) · [All proposals](../search-results/representation/mass_outcomes.csv)

Normalize this time over **every eligible row in the actual list** at
each visited prefix. An option with no recorded descendant still takes
its share. Follow a single draw, stopping if a choice fails to extend.
If it reaches 24 rows, use the unchanged chronological 40-row probe.
We can compute the probabilities of all recorded trials by multiplication
and sum them. No Monte Carlo sampling or continuation of missing branches
is involved. The hit column is unconditional for a single attempt.
Caps are excluded.

| Relative probability per choice | Reach T, A / B | Reach confirmation, A / B | Mean bits for a confirmed trial, A / B |
|---|---:|---:|---:|
| Uniform | 0.0459% / 0.0678% | 0.0000234% / 0.0000400% | 59.2 / 68.9 |
| N₀ | 0.240% / 0.151% | 0.000743% / 0.000686% | 37.5 / 38.3 |
| Both adjacent counts, omit Nⱼ | 6.01% / 4.91% | 0.432% / 0.379% | 26.4 / 26.1 |
| W | 13.16% / 12.35% | 1.54% / 1.48% | 25.2 / 24.7 |
| W to the power 1.5 | 44.21% / 41.96% | 13.62% / 10.94% | 26.2 / 25.3 |
| W² | 66.73% / 62.22% | 30.69% / 23.16% | 29.5 / 28.2 |

The last column averages −log₂ probability uniformly over **all**
confirmed trials. W² puts considerable mass on a small part of them.
With W the reciprocal sum of squared conditional probabilities on
confirmed trials is 655 / 410. With W² it falls to 108 / 42.
Uniform row selection also leads to a very nonuniform distribution
on complete paths. There were many different list sizes on the way
to each one.

One way to judge a proposal is to restart from the same job until a
confirmation. The expected number of generation attempts in **rows**
per draw is at least the sum of the probabilities of still having a
prefix of T at depths 0 through 23, and at most 24. Add the known
probability-weighted probe cost, then divide by the hit probability.
The result follows by conditioning on the first draw, even when
cost and outcome are correlated. With W² the result is 5,061–5,071
choices on A and 4,529–4,542 on B before scoring. A large change
in proposal probability does not imply a large advantage over an
ordinary DFS that reuses prefixes.

### Cost of the count

[Ten-bit counter](mass_count.hpp) · [Comparison](mass_cost.cpp) ·
[Measurements](../search-results/representation/mass_cost.csv)

For each half of the ten-bit even strip, use six input columns and
five output centers. Given two input rows and a target, store four
counts of admissible bottom rows indexed by the two shared bits.
Include the mirror on one end and a dead exterior test on the other.
Their dot product is C. Each count fits in a byte. Two tables of
64 × 64 × 32 × 4 bytes take one MiB altogether. The code still
materializes possible m with the ordinary projected operation.

Compare every option of every nonsingleton first list at the archived
**probe roots** after 24 rows. The two counters agree for all
3,264,904 / 3,146,448 options. Two single-thread passes bracket two
passes of the lookup version in each size bin. Averaging totals gives
466 / 436 ns per option with explicit inverse enumeration and
80 / 81 ns with the table. A fresh rebuild on the same machine
gave 464 / 435 and 79 / 81 ns respectively. The published timing
fields are from the first measurement. These timings include the
preceding N weights, list accesses, accumulation and measurement loops.
They exclude table construction, scoring singleton choices, scheduling
and extension. They concern the late probe roots. The distribution
of lists near the beginning of each job differs. I would avoid
computing these weights throughout ordinary failed DFS work.

## Reading the data

* In `mass_rows.csv` the two starts for even 20 correspond to the
  [cycle census](../search-results/representation/ship.csv). Each
  model has fields for positive alternatives, alternatives strictly
  above the ship, ties including the ship, true weight, total and
  sum of squares. `r0` through `r4` mean H = p through p+4 with
  the horizon capped at p+d. In a disconnected graph the raw
  weights omit common factors. `visible`, `hidden` and `full`
  use the three cycle conventions above.
* `half` and `quarter` weight independent live bits by 1/2 and 1/4
  each. `persist` penalizes bits differing from y[−p] by 1/2.
  `distinct` counts distinct supported m. `in` is J omitting Nⱼ. `out`
  is O. `pair` multiplies in and out. `distinct_out` uses `distinct`
  and `out`. `neighbors` counts pairs of neighboring explicit values
  without multiplicity. The late-trial code calls W `short`.
* In `mass_order.csv` the population for probabilities is the child
  set in T. `bits` is the sum for all confirmed trials of the
  information cost at this one depth. Lexical and reverse use
  positive weights 1,024−x and 1+x to specify their order.
  `child` uses the product of the lists after the recorded extension.
  `first_good` is a count with fractional tie credit.
* In `mass_prefix.csv` probability includes the possibility of failing
  before T. `priced` counts all eligible options when there are at
  least two. `root` is the square root of W. `mixture` uses 90%
  normalized W and 10% uniform. `mass_outcomes.csv` uses these
  probabilities and the original probes. Its `exposure` is mean
  bits over confirmations and `peak` the largest individual share
  conditional on confirmation. `lexical_rank` starts at one and
  `lexical_probes` includes the probe of the ship trial itself.
* In `mass_tickets.csv`, `first` and `ship` are thresholds chosen
  after inspecting the outcomes. `tied` counts all trials at the
  precise threshold. `parents` includes the initial prefix, `known`
  counts selected edges in T, `exits` counts the first unrecorded
  edges, and `unseen` is the further upper charge below them.
  `low` and `high` include the complete recorded probes.

This supplies a candidate for a short priority pass at expensive
parents. Its main risk is overconcentration. The right comparison
would measure time to a complete verified ship and time to the same
bounded negative answer, with queue memory and all deferred work
included. The archived data cannot provide that comparison.
