# When can we afford an approximate frontier?

There are three different permissions.

1. **Defer a proof.** Keep the actual unresolved prefix with its exact
   incoming restrictions. A false positive uses queue space. A score need
   never justify a rejection.
2. **Overestimate a set.** Every real member must still be representable.
   An empty relaxation proves failure. A hit needs a lift to one consistent
   path with a real predecessor. Check the physical equations, initial
   and terminal conditions and nonempty support on the final witness.
3. **Choose a subset.** Every retained path can be real and every ship
   verifiable. An empty result says nothing about the full problem. For
   completeness, leave the complement as disjoint pending work and give
   it a fair turn. A finite depth bound also belongs in the pending work.

The measurements here concern the first and third choices. See the
[repeated selection study](LINEAGE.md) for what happens across
successive layers, the [rank study](APPROX_RANK.md) for quantitative
error bounds, and the [feedback experiment](REACHABILITY.md) for
the cost of spurious support. A [bounded first pass](WEIGHTS.md)
uses the number of hidden row assignments to decide which paths
to try before the others. The same count can also
[rank whole jobs](VOLUME.md) or assign [nested intervals](GRID.md)
to untried alternatives.

All percentages are empirical. A recorded witness to another 40 rows
can still be a dead end. A budget stop has unknown status.

## A small signal with a physical interpretation

On a known row trajectory y, let N(t) count the possible next rows c
that satisfy just the physical equation

~~~text
F(y[t−2p], y[t−p], c) = y[t+k−p].
~~~

Include the reflection at the axis and the dead exterior. If each
step drew a row uniformly from this list, the probability of the
specified path would be the product of 1/N(t). The mean log N measures
how many alternatives a path traverses. No independence of neighboring
equations is assumed. Many alternatives can evaporate immediately in
the next equation.

The existing inclusive lower bound often discloses most of the first
lookahead path. Use at most its first 24 rows and **omit the last
stored symbol before truncation**. At a budget stop this last symbol
can be the next untried value. Use the average of log₂ N, with each
log rounded to 1/64 bit. [One implementation](history.cpp) enumerates
the physical inverse lists and replays the disclosed E20 path with the
saved domains. An [independent counter](transducer.hpp) passes the
two most recent cell values across the row, in four states, adding
counts for each admissible next bit. It matched the E20 log totals
at every cut for horizons 8, 16, 24 and all disclosed rows. There
were 277,595,610 checked steps in E20, 6,510,726 in O21 and 17,046,917
in O25. No physical mismatch interrupted a disclosed path. This
does not check undisclosed histories.

Use the [archived prefix trees](../fragments/README.md#inputs).
For each distinct literal tip retain the payload of its first
appearance. A positive label means that **some** recorded tip extends
it by at least 64 further rows. The score uses no future archive
label. A missing descendant can mean failure, preemption, selection
or insufficient coverage. In particular, the mixed queues include
entries at different stages of processing. Compare only within a
common depth among at least 5,000 tips and pool the depths with a
positive label. Give ties at the cutoff proportional credit.

The following [transfer test](../search-results/representation/transfer.csv)
restricts both rankings to entries with at least 24 disclosed steps,
so different amounts of missing data cannot explain the comparison.
The baseline is the product of the five current list sizes. Fractions
are of positives falling in the highest-scoring tenth of entries.

| B36/S245 archive | Eligible tips | Positive | Product | Mean log N | Equal ancestor weights, product / log N |
|---|---:|---:|---:|---:|---:|
| 3c/8 even 20 | 6,125,411 | 16,539 | 32.71% | 53.55% | 22.57% / 42.86% |
| 3c/8 odd 21 | 121,360 | 830 | 29.64% | 46.39% | 15.63% / 32.27% |
| 4c/9 odd 25 | 420,234 | 401 | 30.42% | 44.64% | 49.42% / 65.65% |

The last column gives each distinct (depth, ancestor 64 rows back)
with a positive descendant one vote, split equally across its positive
tips. There are 4,332, 322 and **six** such groups respectively. At
shallow depths the ancestor is the root. In O25, 392 of 401 positives
come from depth 28 alone. There log N captures 43.88% against 29.85%.
Most early O25 records have no long bound. There is weak evidence
about later period-nine behavior. All three archives use the same rule.

On all 6,606,821 E20 entries at eligible depths with positives, using
up to 24 steps and ranking missing evidence last gives 51.4% in the
top tenth against 34.1% for the product. For a more usable policy
compare the path score among entries with at least eight disclosed
steps, falling back to the product percentile for shorter ones.
This gives 53.38% (E20) and 47.03% (O21). Averaging the two percentile
scores reduces these to 44.66% and 39.45%. Measuring log N on **past**
rows instead loses much of the effect. The last 64 past rows alone
capture 18.91% in E20, just 2.88% with equal ancestor weights.
[Exploratory comparisons](../search-results/representation/rank.csv)
also include list sizes, density, extent and family size. The 24-row
horizon was identified using E20. These samples are related and
censored. A prospective test would require separate inputs.

### The known ship would disappear

Each entry below is the midrank percentile of the known E20 ship
prefix among archived tips of the same depth. Higher is better. At
842 there is no disclosed step, so the path score falls back to the
product. At 1,898 the archive ends and there is no +64 label.

| Height | 266 | 506 | 842 | 1,130 | 1,394 | 1,514 | 1,682 | 1,898 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Product | 90.5 | 97.0 | 99.6 | 99.9 | 99.7 | 10.5 | 99.8 | 98.6 |
| Path with fallback | 94.2 | 99.4 | 99.5 | 99.2 | 81.8 | 56.3 | 100.0 | 99.8 |
| Past 64 rows | 70.0 | 61.4 | 72.3 | 96.2 | 89.7 | 92.7 | 99.8 | 45.8 |

Rounded 100.0 means near the top. Keeping a top tenth at each
of these cuts loses the path, even though some of its rankings are
exceptional. These are separate tests on the original queues.
Deleting prefixes at an earlier time changes the later populations.

There is also a useful control for the idea of counting whole
cycles. At a cut in E20 take the five current lists and count
closed assignments around 0 → 3 → 1 → 4 → 2 → 0. The two direct
links and three projected links need witnesses. Count each assignment
once regardless of the multiplicity of hidden witnesses. The
[cycle counter](walks.hpp) propagates counts from each value in the
smallest list back to itself. In late family A, the exact ship prefix
at height 1,922 is at percentile **99.9956**, with 21,347 closed
assignments against an all-trial median of four. Across the
[known trajectory](../search-results/representation/ship.csv) from
height 32 through 2,136 using Standard joins from blank, the median is
782 and two cuts have **one** assignment. This large variation occurs
along one verified ship. Counting assignments can be expensive.

### Work can follow the score

Use the three **different**, smaller [matched replays](../REPLAY.md)
with 1,216, 1,152 and 640 input families. For each input measure the
cost of probing its eight-row outputs for 16 rows, then the total
choices of a 16-row step with a 40-row probe on the retained children.
Count the resulting confirmed outputs, excluding caps. Score **before**
either step. The following [shares](../search-results/representation/value.csv)
belong to the top tenth by path score with fallback.

| Replay sample | First probes | Next choices | Confirmed outputs | Families with any confirmation |
|---|---:|---:|---:|---:|
| A at 266 | 34.4% | 67.0% | 69.6% | 23.3% |
| B at 266 | 48.3% | 32.3% | 31.2% | 21.4% |
| C at 1,394 | 29.0% | 22.5% | 14.9% | 17.6% |

A large fraction of later tips can mean a correspondingly large
work bill. The ranking looks more useful for predicting a split
or ordering a first pass than for maximizing output per choice.
The next step's cost is measured for the original solver and order.

## Replacing a group by one real representative

In the two [late families](PROOFS.md), [165 groupings](classes.cpp)
include prefixes, recent rows, subsets of the five lists, stripes of
cells and combinations. Pick the first member, a uniform member
in expectation, the one with largest product, or the one with most
closed assignments. Ignore caps in confirmed counts but keep their
work. Each group is formed independently of the result of its probe.

| Key and representative | A confirmed retained | A work paid | B confirmed retained | B work paid |
|---|---:|---:|---:|---:|
| Last three rows, most cycles | 40.7% | 41.8% | 31.7% | 35.4% |
| Last four, lexical first | 54.3% | 55.5% | 39.4% | 44.6% |
| Last four, most cycles | 66.4% | 69.3% | 51.4% | 55.0% |
| Last five, most cycles | 99.9% | 99.9% | 100.0% | 100.0% |

In A the four-row selection by cycles retains the ship and the
three-row selection loses it. Keeping all the original roots and
merely skipping the lookahead after a previous success in the
four-row class would defer 11,195,515 choices in A and 8,353,845 in
B. It adds 25,305 and 29,520 dead roots to queues originally containing
30,632 and 15,216 entries. A hash collision is harmless for this
second policy if it can only cause more deferrals.

The [ancestor experiment](../search-results/representation/beam.csv)
has a similar problem. Among E20 cohorts with positive labels,
keeping only the highest cycle count per ancestor eight rows back
retains 58.13% of entries and 39.13% of positives. Uniform tie
breaking is used. A productive family can have many useful siblings.

[Late A classes](../search-results/representation/A.classes.csv) ·
[Late B classes](../search-results/representation/B.classes.csv) ·
[Distributions](../search-results/representation/scores.csv)

## Stopping an unfinished probe

At 16, 32, …, 4,096 choices, inspect the state immediately before
the next trial if one is still pending. The [counter](stop.cpp)
tracks the current depth and the number of outstanding row choices,
including untried siblings at every ancestor. A small table uses
eight bins for each. The [decision experiment](budget.py) trains
on one late family and tests on the other, in both directions.
Starting at the last decision, compare stopping now to following
the already fitted later policy. Average the difference in each bin
with 16 additional observations at the overall mean for that budget.
Empty bins continue. No test outcome is a feature.

For **pause**, the nominal reward is remaining probe choices minus
a price for each extra queue entry, i.e. a probe that would have
failed. The retained prefix needs its inclusive bound through the
last nonfirst selection, allowing equality at a budget stop. It must
also preserve any stronger inherited restriction. For **drop**, charge
the price for losing any retained entry including a cap. That policy
is deliberately incomplete. Prices are sensitivity parameters in
units of choices. No conversion to seconds is assumed.

| Policy | A work deferred | Extra A entries | B work deferred | Extra B entries |
|---|---:|---:|---:|---:|
| Fixed 1,024 | 19.81% | 10,838 | 14.73% | 6,092 |
| Fixed 2,048 | 9.26% | 3,230 | 6.97% | 1,800 |
| Stack table, price 2,048 | 13.85% | 2,967 | 20.65% | 5,766 |
| Stack table, price 4,096 | 5.77% | 661 | 11.71% | 1,893 |

In contrast, discarding at a price of 4,096 saves 51.23% and
31.48% of the current probe choices at the expense of 46.63% and
25.79% of the confirmed witnesses. It loses the known A prefix.
At 8,192 the losses fall to 3.92% and 0.52%, and the savings to
7.31% and 2.31%. [All policies](../search-results/representation/budget.csv)
include peak depth, current physical alternatives and root volume.

**Why a pause is chiefly a scheduling change.** Consider resuming
to a longer horizon with identical chronological transitions, no
new pruning or budget stop, and a full traversal of the remaining
breadth layer. The untried dead subtrees of the shorter probe still
have to be explored. The ordinary completed probe would have skipped
these subtrees on resumption by its inclusive lower bound. For a
retained root, at most one old spine of 40 choices can be common
to the two resumptions before the old witness or stop. Under these
conditions the per-root upper estimate for repeated trials avoided is
min(40, deferred choices) for a retained root and zero for a failed
one. The 2,048 stack table gives only 0.223% and 0.301% of total
probe choices on this accounting. This estimate assumes the same
list order, proof semantics and tests through the old horizon.
It does not cover new budget stops, cache hits, finding an answer
elsewhere, a different proof at the next layer or changing the search
order. Such changes are precisely where postponement could matter.

A useful approximation should either avoid work that recurs at a
later depth or give a substantially different way to discharge it.
A smaller first queue or a faster first pass alone is ambiguous.
