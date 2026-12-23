# Giving a promising prefix a bounded turn

The [eight-row selection](VOLUME.md#retaining-a-route-inside-each-job)
protected a surprising number of known routes. It also selected the
busiest jobs. If every selected eight-row prefix gets to finish its
remaining sixteen rows, the mean probe bill on two late examples is
still **98.15% and 99.64%** of the original. A width limit for the
first eight rows is a poor limit on subsequent work.

Three experiments separate the possible decisions.

1. Stop using the weights at H and finish the entire selected suffix.
2. At H give each selected prefix a limited turn with the ordinary
   generator, stopping at the first confirmation or a limit on
   attempted rows.
3. Keep the point limit through row 24. Use H only to decide which
   siblings to postpone after a confirmation.

In all three, keep every postponed range. The experiments count
work on already recorded paths and bound costs outside them. They
make no new calls to extend an unrecorded child.

[Interactive comparison](../search-results/representation/explorer.html#siblings) ·
[Point selection](GRID.md) · [Earlier stopping policy](TRIAGE.md) ·
[Source](grid_tape.cpp) · [Reproduction](README.md)

## What is a hit worth?

Use the late B36/S245 3c/8 even-20 jobs A and B, their original
16-row histories, incoming restrictions and inclusive bounds.
Their complete trial tapes T contain 2,993,096 and 3,506,360
extensions through 24 rows. A confirmation means the trial passed
a further 40-row probe without hitting the 8,192-choice cap.
There are 30,303 and 15,054 confirmations. For a particular H,
group trials having exactly the same first H rows. A productive
group has at least one confirmation.

If the confirmation counts per group are cᵢ, define the effective
number of groups to be (Σcᵢ)²/Σcᵢ². This is the reciprocal of the
probability that two independent uniform draws with replacement
from the confirmations share their first H rows. It equals the
group count for equal-sized productive groups.

| H | Productive A / B | Largest group A / B | Effective A / B | Ship rank in its A group |
|---:|---:|---:|---:|---:|
| 0 | 1 / 1 | 30,303 / 15,054 | 1 / 1 | 8,030 of 30,303 |
| 8 | 131 / 112 | 24,454 / 4,004 | 1.53 / 6.04 | 7,100 of 24,454 |
| 12 | 474 / 511 | 19,792 / 3,503 | 2.32 / 10.81 | 7,100 of 19,792 |
| 16 | 3,806 / 1,473 | 3,090 / 1,740 | 63.30 / 39.77 | 160 of 1,075 |
| 20 | 15,627 / 7,448 | 110 / 78 | 4,345.80 / 2,217.92 | 18 of 51 |
| 24 | 30,303 / 15,054 | 1 / 1 | 30,303 / 15,054 | 1 of 1 |

The last column counts **confirmations in lexical order**. The
known ship follows the dominant eight-row family in A. It still
has thousands of confirmed siblings ahead of it. At 16 rows that
family has separated into many groups. A solitary witness would
be evidence for the group's activity. Keeping it as the only
representative would discard the supplied solution.

## Stopping the weights at H

Apply the [grid](GRID.md#one-integer-per-end-of-the-interval) to
the first H rows. Every branch containing a point is followed once.
At H let the ordinary generator take every remaining trial through
row 24. With W and Q = 1,024 points per original job the following
fractions are means over all shifts. Each column uses its own
original total across the complete trial tape.

| H | Job | Groups reached | Productive groups reached | Confirmations reached | Probe choices paid |
|---:|---|---:|---:|---:|---:|
| 4 | A | 79.04% | 95.51% | 99.99% | 99.99% |
| 4 | B | 67.17% | 97.10% | 99.99% | 99.99% |
| 8 | A | 29.48% | 60.35% | 98.03% | **98.15%** |
| 8 | B | 20.39% | 65.02% | 99.58% | **99.64%** |
| 12 | A | 7.05% | 25.38% | 90.51% | 91.40% |
| 12 | B | 3.57% | 18.14% | 83.90% | 86.37% |
| 16 | A | 0.67% | 3.59% | 42.90% | 47.24% |
| 16 | B | 0.45% | 6.51% | 59.29% | 63.12% |

Groups here only include prefixes of T. There may also be reached
prefixes with no trial. To reproduce the means, multiply each
group's totals by min(1,c/s) for its interval length c and spacing s.
No independence assumption is required. Equal weights on the eight
rows pay just 0.35% and 0.01% of the original probe choices, reaching
only 0.36% and 0.01% of confirmations. Concentrating on high-volume
prefixes buys a great deal of activity, with little advantage in
confirmations per probe choice.

There is a different benefit if the question is merely whether
a selected prefix has any confirmation. Under W and the same
eight-row settings, ordinary lexical probes through the first
confirmation cost 371,912 / 363,740 choices on average over all
selected groups combined. Doing that in every group costs 628,343 /
523,695. The expense of generation can now dominate.

[Prefix prices](../search-results/representation/prefix_costs.csv)
use `all` for the original generator, `cutoff` for the hard
length threshold, `fixed` for the standard example shift and `mean`
for the shift average. `prefixes` counts groups represented in T.
`before` counts attempts through H at parents in the trie. `after`
counts attempts at such parents in the unscored suffix.
`known_total` is the sum of those counts for the original full
generator. `priced` counts available options at selected branching
parents before H. `first` is just the cost of ordinary probes to
the first confirmation in each selected group, or through the end
if none confirms. `reference` tracks inclusion of the A ship trial
when finishing every selected suffix.

## A separate limit for the ordinary generator

With the fixed shift, give each selected H-row prefix either C
attempts or C times the number of points in that prefix. Apply the
limit to **generation and probing together** after H. Inspect trials
in the ordinary lexical order. At an ordinary probe cap, keep the
remaining probe as a separate obligation. Stop this turn at its
first confirmation, at exhaustion or after spending its allowance.
An interruption in the middle of a probe requires a resumable
cursor or reassignment of the unfinished test.

The original job makes at most Q(H+C) attempted choices on this
pass, because there are at most Q prefixes and the sum of their
point counts cannot exceed Q. For Q = 1,024, H = 8 and C = 8,192
this is **8,396,800 choices**. This excludes scoring and any later
resumptions. The two allocations can spend quite different amounts
under the same bound.

### Where the uncertainty comes from

At every proper prefix of T the complete list of eligible letters
is recoverable. Count their attempts, including the first edge of
every absent subtree. The [recorded ledger](../search-results/engine/late/replay.csv)
gives total generation by subtracting probes from choices. Subtract
the known generation again to obtain the still unlocated work U.

| Job | Generation | At known parents | U below exits |
|---|---:|---:|---:|
| A | 23,208,063 | 12,736,817 | 10,471,246 |
| B | 30,742,344 | 15,447,240 | 15,295,104 |

A missing edge's descendants produced **no trial** under the
recorded generator. Their exact generation cost is unknown. Use a
[physical upper bound](capacity.hpp) without entering that subtree.

For the exit letter x, count the possible m further rows at the
parent's restrictions, including the possibility that the last
attempt fails its next support test. Every attempted value already
meets its own physical update. The old explicit lists only narrow
until they are consumed. Hence the number of attempts at that layer
is bounded by the number of physical words of length m+1 starting
with x in these lists. An immediate failed outgoing test or empty
incoming materialization has no descendants.

For 3c/8 put nᵢ = |Dᵢ|, N = N₀(x), O = O₀(x) and use
[Aᵢ, R and W](VOLUME.md#restoring-the-absolute-count) at the
recorded parent. The upper counts are

~~~text
m = 1…4     product of nᵢ from 1 to m
m = 5       N n₁ n₂ n₃ n₄
m = 6       N A₁ n₂ n₃ n₄
m = 7       N A₁ A₂ n₃ n₄
m = 8       N A₁ A₂ O n₄
m = 9       N A₂ O R
m = 10      W(x) R.
~~~

For any further row multiply the preceding bound by at most
1,024. Sum up to the remaining length before 24. Saturate at
2³⁰, more than the **entire** original cost of either job.
This estimate is deliberately generous. Each of the first ten
bounds is also checked against all recorded attempts at that
distance below every represented edge of a branching list.

### Bounding the number of first hits

In a group i, let Lᵢ be the generation cost visible at recorded
parents from H through its first confirmation plus the recorded
probes through that confirmation. With no confirmation use the
entire group. Let uᵢ be the sum of the upper bounds for missing
subtrees encountered on the way. The true cost before the turn
limit is between Lᵢ and Lᵢ+uᵢ. The unknown parts of these bills are
disjoint and their sum cannot exceed U.

For a productive group with allowance Bᵢ, a hit is impossible if
Lᵢ > Bᵢ. Otherwise delaying the hit past the limit requires at least

~~~text
Bᵢ − Lᵢ + 1
~~~

unaccounted choices. Discard delays exceeding the corresponding
uᵢ. Sort the remaining required delays and fit as many of the
cheapest as possible into U. Even an adversarial placement of
unseen work cannot suppress more of these confirmations. This
gives a lower bound. The upper bound counts every group with an
affordable Lᵢ. The true constraints on where work can go could
tighten either end.

The lower price adds the visible attempts through H to
Σ min(Bᵢ,Lᵢ). For the upper price add at most min(uᵢ,max(0,Bᵢ−Lᵢ))
per group. An earlier selected exit at depth d ≤ H with n points
can cost at most n(H−d+C) more attempts and is also subject to its
physical bound. Limit all these additions together to U, and the
whole price to Q(H+C).

[Bounds for 1,152 settings](../search-results/representation/turns.csv)
use `possible` for the optimistic hit count, `local` for the
individually guaranteed count and `guaranteed` after using U.
`points` counts points landing in H-prefixes of T. `prefixes` and
`productive` count such groups. `low` and `high` include generation.
The `ref_` columns ask whether the ship's group can get a hit,
must get a hit, or would choose that particular trial first.
The first two are bounds. There are no `ref_first` hits in this
range of H. These are the results at W, Q = 1,024 and C = 8,192.

| Job | H | Allocation | Selected productive groups | Groups getting a hit | Choices |
|---|---:|---|---:|---:|---:|
| A | 8 | Per prefix | 80 | 0–59 | 436,896–3,802,688 |
| B | 8 | Per prefix | 78 | 1–56 | 493,163–4,585,642 |
| A | 8 | Per point | 80 | 0–71 | 537,700–8,390,208 |
| B | 8 | Per point | 78 | 1–70 | 561,651–7,723,178 |
| A | 16 | Per prefix | 122 | 25–87 | 750,812–7,877,859 |
| B | 16 | Per prefix | 100 | 19–63 | 625,886–7,461,200 |
| A | 16 | Per point | 122 | 26–92 | 802,195–8,009,747 |
| B | 16 | Per point | 100 | 23–72 | 735,155–7,726,732 |

The joint bound improves the local one in 74 settings. Most intervals
are too wide to choose a policy from them. A useful future recording
would store the **cumulative generation count** as each 24-row trial
is emitted and at the end of each scheduled prefix. Then we could
charge the missing subtrees to their actual owners.

## Continuing the same grid to 24

Instead keep the point limit through all 24 rows. This time **every
selected trial and probe cost is known**. Group selected trials by
their first H rows and stop each group after its first confirmation.
Two traversal orders are available.

* **One grid** uses all Q points in a single lexical traversal.
* **Doubling** uses one point, then two, then four, up to Q with the
  same shift. Visit newly reached trials in lexical order at each
  level. Skip groups with a previous confirmation for this pass.

Both reach exactly the same set of productive groups. A group with
no selected confirmation must be visited through the end. Otherwise
the two orders can pay for different failed trials, caps and
witnesses. Probe charges below are exact. Upper prices including
generation charge all the [grid's generation work](GRID.md#the-two-complete-lists-of-24-row-trials)
through 24 even where a group can stop early.

Use W², Q = 1,024 and the same fixed shift. H = 24 amounts to
testing all selected trials.

| Job | H | Groups with hits | Largest hit count in one group | Probes, one grid | Probes, doubling | Total upper price, one grid / doubling |
|---|---:|---:|---:|---:|---:|---:|
| A | 8 | 3 | 172 | 8,442 | 7,499 | 16,198 / 25,169 |
| A | 16 | 42 | 23 | 255,727 | 208,019 | 263,483 / 225,689 |
| A | 20 | 119 | 6 | 698,131 | 680,593 | 705,887 / 698,263 |
| A | 24 | 174 | 1 | 942,767 | 942,767 | 950,523 / 960,437 |
| B | 8 | 8 | 67 | 38,411 | 34,474 | 46,035 / 52,286 |
| B | 16 | 34 | 44 | 158,895 | 149,577 | 166,519 / 167,389 |
| B | 20 | 86 | 7 | 384,595 | 407,056 | 392,219 / 424,868 |
| B | 24 | 119 | 1 | 538,076 | 538,076 | 545,700 / 555,888 |

With W the same 1,024-point experiment yields 13 / 15 confirmations
in 2 / 5 eight-row groups and 12 / 11 sixteen-row groups. W² gives
a lot more confirmations per job. In A **172 out of 174** still
share a single eight-row prefix. The effective count is just 1.02
groups.

The A ship trial is in the W² sample. Within its group the following
are the minimum numbers of confirmations one would need to **keep**
to include that trial, using the indicated order.

| Rows shared | Confirmations in its group | One grid | Doubling |
|---:|---:|---:|---:|
| 8 | 172 | 119 | 97 |
| 12 | 172 | 119 | 97 |
| 16 | 11 | 2 | 6 |
| 20 | 2 | 2 | 2 |
| 24 | 1 | 1 | 1 |

The [group study](grid_groups.hpp) writes [all settings](../search-results/representation/grid_groups.csv).
`cost` counts probe choices before stopping any group. `peak` and
`squares` are max cᵢ and Σcᵢ². `fixed_` and `nested_` give the
two orders. Ranks begin at one. A zero rank means the exact ship
trial is absent. `ref_group` can be one even then if a sibling
confirms. For `all` the two orders are both ordinary lexical order.
The [independent checks](verify_turns.py) reconcile the group and
cost tables with the older lexical and full-grid measurements.
They also exhaust 17,589 assignments of missing work on small
synthetic groups to check the delay bound.

## Recommendation

Use the early count to decide **when to schedule a family**. Keep
an independent limit on work after it opens. On the first trial
of this policy I would limit both the number of prefixes and the
turn length. Keep the ordinary generation order available. After a
hit retain a cursor for its siblings and park the group for a later
turn. In particular, a job that got its first witness should remain
eligible for additional witnesses.

Measure the number of distinct productive prefixes at several
depths, the largest group's share and actual cost to first and
subsequent confirmations. If most hits still agree at the chosen
depth, a high confirmation count is weak evidence of diversity.
Those measurements can justify moving the grouping depth for a
particular queue. None of the present examples establishes an
optimal depth or a speedup on full exhaustion.
