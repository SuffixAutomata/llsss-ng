# Which repairs lead to another recorded continuation?

Can a walk between nearby configurations find another useful path?
The test uses a fixed roster and only visits recorded paths.

[Groups T and L](LANGUAGES.md) · [Known ship deletion tests](SUPPORT.md) ·
[Earlier one-bit experiments](../fragments/flips.cpp) · [Implementation](mobility.hpp)

## What counts as nearby?

For each rule below, join records agreeing on every coordinate except
the ones the move may change. One group is a clique. Moves can be
composed along any number of **observed intermediate records**.

* **Literal** changes one of 240 cells. It must be in the last five
  rows. An earlier change on its own would disagree with the unchanged
  inputs to that output.
* **End** changes at most one bit in the last five rows, allowing
  arbitrary repair of the earlier rows. Two records with the same end
  also communicate. This test keeps distinct fillings as distinct
  vertices. Earlier counts on 'ports' identified those vertices.
* **Basis 3** changes a single bit among rows 3, 11, 19, …, 23. All
  other cells must take the determined values. The tables also try
  each of the four other choices of the extra phase.
* **End row** changes one of the final five whole rows. **End column**
  changes one column across those five rows. **End pair** allows two
  adjacent columns. In each case the first 19 rows can change freely.
* **Phase word** changes one of five three-row symbols of the
  [phase representation](LANGUAGES.md) and recomputes its forced
  outputs. **Prefix 19** permits changes only in the last five rows,
  with no limit on the number of changes there.

The two single-bit keys need at most 70 bits for the end or basis.
The implementation verifies basis injectivity and confirms literal
equality of earlier rows even on hash collisions. Whole-word and
strip moves use exact complementary keys. In the CSVs a pair in
several cliques can contribute several pair incidences. The component
counts and the scheduling tests count unique vertices.

## Connectivity is very sensitive to coordinates

Let W be the **confirmed** 40-row successes in T, excluding caps.
Here are the largest connected components using paths entirely inside
each population. One path through a failed trial does not connect
two successes in W.

| Move | A in L | A in T | A in W | B in L | B in T | B in W |
|---|---:|---:|---:|---:|---:|---:|
| Population | 3,976,656 | 2,993,096 | 30,303 | 4,622,525 | 3,506,360 | 15,054 |
| Literal | 633 | 517 | 104 | 3,822 | 3,254 | 37 |
| End | 1,324,816 | 955,013 | 2,507 | 77,701 | 48,261 | 282 |
| Basis 3 | 1,210,371 | 870,474 | 2,144 | 75,212 | 47,032 | 282 |
| End row | 3,666,362 | 2,743,955 | 17,301 | 4,133,518 | 3,097,171 | 2,170 |
| End pair | 3,629,359 | 2,722,260 | 12,218 | 3,988,614 | 3,023,379 | 4,939 |
| Phase word | 114,762 | 98,601 | 2,822 | 307,998 | 261,065 | 1,426 |
| Prefix 19 | 2,231 | 2,120 | 198 | 22,003 | 19,111 | 216 |

With end-row moves the known A prefix is in the largest component
of W. Still, W has **7,796 components in A and 5,392 in B** under
that move. A walk accepting only survivors needs at least that many
successful starting points to cover these rosters. Walking through
failures relaxes this restriction at a price. Changing one end row
is a small proposal in the representation but finding a compatible
filling can require solving much of the original problem.

[A, T and W](../search-results/representation/A.all.mobility.csv) ·
[B, T and W](../search-results/representation/B.all.mobility.csv) ·
[A, L](../search-results/representation/A.lag.mobility.csv) ·
[B, L](../search-results/representation/B.lag.mobility.csv)

## Does following a hit help?

The [offline policy](mobility.cpp) has the unlabelled T roster and
can use it as an index. Take the next unvisited trial in a static
order. After a confirmed success, give all its unvisited neighbors
priority in a FIFO queue. A newly discovered success can add more.
Reveal each status and its actual probe cost only after deciding to
test that trial. A cap supplies no confirmed continuation. The cost
excludes obtaining and indexing T, which a solver would have to do.

Stop for measurement on the trial crossing one tenth of the original
probe bill. The four static pseudorandom orders give the following
means. A family here is a distinct **first 16 rows** of a trial within
the common seed. It is a diversity measure. Distinct families can
still have very similar futures.

| Priority | A confirmed | A families | B confirmed | B families |
|---|---:|---:|---:|---:|
| None | 3,045.0 | 982.75 | 1,514.75 | 384.50 |
| Literal | 3,440.5 | 571.00 | 1,761.50 | 286.75 |
| End | 3,199.5 | 126.00 | 1,904.25 | 201.50 |
| Basis 3 | 3,163.25 | 99.75 | 1,904.00 | 201.25 |
| End row | 3,132.25 | 142.50 | 1,763.50 | 22.50 |
| End pair | 2,861.75 | 225.75 | 1,782.00 | 59.75 |
| Phase word | 3,120.25 | 10.50 | 1,959.00 | 15.75 |
| Prefix 19 | 3,086.00 | 161.75 | 1,725.25 | 52.75 |

One can get many hits and almost no new ancestry. A fair exploration
should periodically leave such a cluster. Even keeping one successful
trial per early prefix can lose the ship. See the
[family tests](TRIAGE.md) for a way to keep the omitted alternatives.

Other static controls use lexical order, product of list sizes,
number of closed assignments, or confirmed outputs per choice as
estimated on the opposite family. The last uses binary magnitude
bins of the cycle count, product, first list size and largest list
size. Each bin gets 4,096 extra choices at the training family's
average rate. The same early A ship prefix costs 34,200,611 choices
to reach in lexical order, 1,133,369 with the largest product first
and 675,883 with the most closed assignments first, without neighbor
priority. There is exactly one such target here, selected by the
supplied solution. The other cuts of the very same ship can rank
[quite poorly](APPROX.md#the-known-ship-would-disappear). The
'calibrated' order reaches it after 59,879,810 choices.

[A budgets and orders](../search-results/representation/A.all.follow.csv) ·
[B budgets and orders](../search-results/representation/B.all.follow.csv).
Every order was continued to 100% to check work and membership totals.

## Can the actual witness be reused?

A trial ends with a 16-row physical state. Each of the 30,303 and
15,054 confirmed probes respectively provides a 40-row continuation.
Take the complete successful spine from the [recorded tape](PROOFS.md).
Check all 40 equations. Then test every such word against **all**
trial states in the same family. This asks how much of the *identical
word* is physically possible from a different trial, disregarding
lexical bounds and any projected restrictions.

The [incidence test](witness.cpp) uses a bit for each trial in
the inverse index for each of the first five row positions. Intersect
the bit vectors for the supplied outputs, then check each remaining
pair by direct evolution through row 16. Subsequent rows have no
dependence on the trial. There are 90,699,788,088 possible ordered
incidences in A and 52,784,743,440 in B, including the actual owners.
The table reports **other** incidences. A second calculation requires
membership of the first five rows in the corresponding stored lists.

| Common word length | A physical | B physical | A with lists | B with lists |
|---|---:|---:|---:|---:|
| 1 | 2,159,951,244 | 732,358,368 | 890,559,311 | 306,222,894 |
| 2 | 46,948,994 | 22,328,551 | 11,292,572 | 3,707,490 |
| 3 | 2,088,651 | 907,910 | 533,415 | 200,385 |
| 4 | 215,209 | 73,897 | 89,457 | 29,913 |
| 5 | 1,713 | 47 | 423 | 7 |
| 6 | 94 | 2 | 15 | 0 |
| 7 | 9 | 0 | 0 | 0 |
| 8–16 | **0** | **0** | **0** | **0** |

There is a structural reason for the drop at five. Suppose two
different trials with a common past also accept the same next five
rows. Every differing site inside the 24-row interval now has a
defining equation. Its output differs, so some input inside the
interval must differ. Following differing predecessors reaches a
directed cycle. Each arc moves one physical phase backwards. The cycle
visits all eight phases. Hence the paths differ in at least eight
cells and cannot agree on a prefix longer than 16 rows. The checker
enforces this last bound for every shared five-row word.

More generally, given a common past and the next p−k rows after
a segment, a common prefix leaving fewer than p rows in question
determines the segment uniquely for a coprime orthogonal velocity.
This is specific to extending the **same word**. Each successful
word is private at the indicated horizon. It does not follow that
all possible future languages are disjoint or that two trials have
different answers to the eventual existence question.

[A incidences](../search-results/representation/A.witness.csv) ·
[B incidences](../search-results/representation/B.witness.csv). The
work columns count pair incidences, so one target can contribute
more than once. A physical prefix that fits a failed trial makes no
claim that it extends to a valid ship.
