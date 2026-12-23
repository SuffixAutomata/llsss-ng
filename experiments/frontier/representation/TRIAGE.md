# How much of a family must we expose now?

The most useful incomplete representation here is a **complete job
with only some of its descendants materialized**. There is a large
difference between deferring a family and keeping just one child.
There is a much smaller opportunity to get provable savings by
reordering siblings inside a successful probe.

[Archive definitions](README.md) · [Probe stopping](APPROX.md) ·
[Ordering by hidden row counts](WEIGHTS.md#prediction-ordering-and-actual-work) ·
[Changing one fragment](MOBILITY.md) · [Family data](../search-results/representation/retention.csv)

For a pass with a limit on generation work even before the first
success, see [integer shares](WEIGHTS.md) and [an interval
implementation](GRID.md). The [follow-up](TURNS.md) prices work in
the unscored suffix and counts the distinct families reached.

## Ask an existence question at an earlier prefix

For each of the two late even-20 inputs at height 1,898, T contains
all recorded 24-row trials. Each has the cost and outcome of a
chronological 40-row probe. Group T by the first h of those 24 rows.
In lexical order spend the recorded probe prices until we get one
confirmed 40-row witness per group, or run out of trials. A budget
stop is still pending. Here is the first pass.

| h | Groups A / B | Groups with a witness A / B | A choices | B choices |
|---:|---:|---:|---:|---:|
| 8 | 532 / 1,059 | 131 / 112 | 628,343 | 523,695 |
| 12 | 3,181 / 8,120 | 474 / 511 | 1,997,268 | 2,991,723 |
| 16 | 46,946 / 51,508 | 3,806 / 1,473 | 18,205,832 | 8,751,700 |
| 19 | 358,905 / 245,596 | 12,376 / 4,409 | 55,795,846 | 27,326,144 |
| 22 | 1,142,340 / 1,212,189 | 20,556 / 10,996 | 90,203,759 | 61,954,763 |
| 24 | 2,993,096 / 3,506,360 | 30,303 / 15,054 | 119,515,058 | 78,441,614 |

At h = 16, groups with neither a success nor a budget exit cost
9,386,294 / 4,817,785 choices just to reject. With hindsight,
always choosing the cheapest confirmed witness first, the total
is 10,783,688 / 5,274,176. A fixed random order costs 17,511,402 /
8,175,335. Trying the largest number of supported cycles first
costs 17,665,383 / 8,065,106. Reversing lexical order costs
17,862,912 / 8,831,865. Most of the change comes from **where the
question is asked**. The lexical first pass costs 15.23% / 11.16%
of the full probe bill. Counting caps as possible successes would
save another 44,391 / 39,551 choices, returning six and five caps
among the selected items. One A group has a cap but no confirmation.

These are [accounting experiments](retention.py) on a known T. They
exclude generating and ordering T, finding which groups exist,
advancing survivors and later reopening the omitted work. The
h = 0 case asks for just one witness in all of T. It makes the
limitation obvious. The first such hit says little about finishing
the search. Even at h = 16 **none of the six tested orders chooses
the supplied ship's own trial** as its representative. The prefix
group containing that trial does get a witness. The lexical choice
coincides with the ship's trial at h = 21 through 24.

### A version that preserves coverage

1. Own an exact prefix, its remaining depth allowance, incoming
   constraints and untried lexical range. A breadth layer can own
   prefixes of a common h even when its probes reach widely varying
   depths. Probe earlier groups until the first witness or a budget.
2. Retain a witness as a priority hint. If it becomes an independent
   child job, remove **only its assigned range** from the parent.
   Keep the complement as a cursor and, where needed, disjoint saved
   subjobs. Earlier budget exits remain separate unless the cursor
   goes back at least that far. A higher cursor cannot cover them.
3. Preferentially advance the observed witnesses, with a fair turn for
   the older unexplored ranges. Only a complete refutation, a sound
   implication from another owned job, or a validated final answer
   discharges work. An earlier proven dead interval may be skipped
   when its proof covers the required objective and horizon.

Inductively every solution extension stays in the union of owned
ranges or has an equivalent representative that can still produce
a witness. With a finite depth bound, fair work on a finite branching
tree suffices. Unbounded search needs a fair depth schedule or a
separate finite-state argument for termination on negative instances.
If nothing is solved sooner and all remaining work uses identical
tests, there is little reason to expect a net saving. This design
lets a later test refute whole groups differently, or lets a ship
finish elsewhere before most groups are unfolded.

## Does the effect survive one actual step?

The following [second comparison](../search-results/representation/later.csv)
uses the [earlier matched replay](../REPLAY.md) and its
[child outcomes](../search-results/engine/replay/next.csv).
**A, B and C here are different samples** at initial heights 266,
266 and 1,394. Charge the entire following step for each tested
child. A hit means at least one uncapped output. Stop the first pass
through siblings at the first such child, in recorded order.

| Sample | Inputs with a hit / inputs | If we took only the first child | All children, choices | Until first hit | Hindsight minimum |
|---|---:|---:|---:|---:|---:|
| A | 270 / 1,216 | 182 | 12,100,173 | 4,404,553 | 3,690,139 |
| B | 266 / 1,152 | 173 | 6,323,715 | 3,650,437 | 2,903,687 |
| C | 51 / 640 | 15 | 1,135,662 | 640,893 | 453,340 |

The first pass now costs 36%, 58% and 56% of the recorded choices.
Keeping only the first child loses 88, 93 and 36 productive inputs.
Even a first hit can still be a dead end later. In this table the
priced task ends at the last archived observation for that child.

## Can we get a safer improvement inside a 40-row probe?

[Successful spines](spine.hpp) expose the winning choice and every
earlier failed sibling at every level. They expose only the visible
row values of later siblings. Price a single possible interruption
per frame. After A attempted choices in that frame, give a selected
sibling at most B choices, then resume the interrupted work. If a
partly tested sibling comes up later, resume at its exact cursor.
All accounting here ignores implementation overhead.

For a successful node let C be the complete work of earlier failed
siblings. Let H be one choice plus the recursively computed upper
cost of the winning child. The default upper cost is C + H.

* Promoting a previously failed branch changes no total when it is
  resumed correctly. Its whole work is already in C.
* If the promotion selects the winner, C > A and H ≤ B, charge A + H.
  Otherwise a partial test of the winner can still be reused.
* If the promotion selects a later sibling and C + H > A, add the
  full B. No outcome of this sibling is assumed.
* For a rule promoting the next sibling after the currently running
  one, credit a win only when A lies strictly inside the final failed
  sibling and H ≤ B. Interrupting the winner can cost B if a later
  sibling exists. At an exact completion boundary this rule continues
  in ordinary order.

This is an upper bound by induction. Complete failed subtrees still
have the same unbudgeted cost. Use the original 8,192 as an upper
bound for old caps and truncate every new upper cost there. A new
cap can require more work later. An unknown sibling that actually
succeeds cheaply could improve on this pessimistic bill.

The [policy test](overtake.cpp) tries eight rules. They select the
second value in a binary list, the second value in any list, the last
value, the next sibling, or an exact or nearest-by-Hamming match to
a pilot at the same depth. Pilot groups share the first 16 or 19
rows. The pilot is the first confirmed success in original order.
Until then that rule changes nothing. Ties go to the earliest value.
Ten ages, nine budgets and three numbers of eligible levels (1, 8,
40) give 2,160 settings per input.

**No setting guaranteed a positive net saving** under this bound.
For example, promoting the next sibling at age 512 with budget 512
at all levels gives gross improvements of 853,195 / 352,076
choices on improved probes. The possible extra charges on other
probes are 19,960,121 / 11,331,024. Exact pilot matching at 16 rows,
age 1, budget 512 in the first eight levels gives 297,151 / 111,921
against 2,224,311 / 1,044,846. Budget is still an upper charge
even if an unseen option would immediately fail. A prospective
performance claim would require observing the other options.

[Results A](../search-results/representation/A.overtake.csv) ·
[Results B](../search-results/representation/B.overtake.csv) ·
[Bound](price.hpp) · [Independent scheduler](price_check.cpp) ·
[Small schedule checks](../search-results/representation/price_check.csv).
The check exhausts widths 1 through 5, costs 1 through 4, every
possible nonempty set of winners, interruption ages through the
old completion plus one, tickets 1 through 5, and child upper costs
with 0, 1 or 4 extra choices.
