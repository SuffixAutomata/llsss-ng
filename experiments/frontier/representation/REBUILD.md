# Recovering useful constraints from the rolling window alone

The last d = p − k assigned rows have **two roles**. They are part
of the current rolling history. They are also every explicit choice
at the cut d rows earlier. Fix all d values there, then run the
ordinary local tests through those known choices. The resulting
lists can be stronger than what was stored. Only the last 2p rows
are needed. This is an instance where forgetting intermediates has
a concrete implementation.

At the Standard join this operation gave a subset of the old lists
at **every one of 21,470,109 tested records**, including both late
trial populations. It excluded 93,693,660 of 1,061,591,620 saved
row values. This is a measured inclusion at these cuts. It is not
an invariant of all join policies or of their later descendants.

[Reconstruction loop and setup](rebuild.hpp) · [All records](../search-results/representation/rebuild.csv) ·
[Checking real bounds](../search-results/representation/semantic.csv) ·
[Changed probes](../search-results/representation/difference.csv) ·
[Lossless archive alternative](QUEUE.md) ·
[Reconstruction on seven complete ships](WEIGHTS.md#why-use-short-blocks)

## Why an ordinary cycle is insufficient

Use the [physical inverse and directed supports](QUEUE.md#encode-a-list-by-predicting-a-superset)
at a cut t. Make one vertex for each (slot, row value) and keep the
legal directed edges. There are d layers with successor i+k mod d.
For each state compare three sets.

* **Forward** repeatedly removes vertices with no remaining incoming
  edge. Every vertex can be reached from some directed cycle, which
  might go around the layers more than once.
* **Arc** also requires a remaining outgoing edge. Starting with
  forward support, deleting a vertex with no outgoing edge never
  destroys the incoming support of a survivor. This computes arc
  consistency on the binary edges.
* **Joint** keeps just the vertices that occur on cycles of exactly
  d edges. Start at a smallest layer and propagate distinct bits
  for up to 64 starting vertices at once. At each other vertex
  require an intersection of the reachable and return bit sets
  for complementary path lengths. Test closure separately at the
  starting layer. Internal witnesses of different edges are
  independent for the equations used in this graph.

Compare each set to D, the saved lists. An extra value belongs to the
fresh set but is absent from D. Old D passed the forward-support
check in every case. In the joint test a single extra vertex certifies
a whole feasible assignment on this horizon that D would exclude.
Conversely, with no extra vertex, every such assignment already uses
only D. Shared constraints beyond this horizon can still refute it.

| Population | Records | Extra values, forward | Extra values, arc | Extra values, joint | Records with extra joint values |
|---|---:|---:|---:|---:|---:|
| E20 sample | 76,960 | 175,893 | 64,569 | 64,197 | 30,532 |
| O21 sample | 17,280 | 84,447 | 48,173 | 47,904 | 13,266 |
| A12 sample | 8,329 | 48,774 | 31,530 | 31,176 | 6,728 |
| L27 sample | 12,832 | 24,517 | 0 | 0 | 0 |
| O25 sample | 11,945 | 39,237 | 0 | 0 | 0 |
| Late A, all T | 2,993,096 | 22,704,855 | 9,531,439 | 9,515,797 | 2,436,811 |
| Late B, all T | 3,506,360 | 25,605,775 | 9,519,813 | 9,491,044 | 2,696,187 |

[Graph implementation](domain_graph.hpp) · [Counting code](residue.cpp) ·
[Data](../search-results/representation/residue.csv).
The samples use the strata in [the storage study](QUEUE.md).
`relaxed_records` compares with the same reduction starting from D.
The counts for A and B agree with the independent closed-walk census
on whether a length-d cycle exists inside D. **Every trial root in
both populations already has one.** Even so, nearly all these roots
fail their 40-row probe. Dropping the saved restrictions and demanding
a closed cycle does very little to recover the extra information of
the 3c/8 joins. The stronger filters relate witnesses over several
successive layers below the projected rows.

### What would exact correction of the forward result require?

Suppose we can name exclusions individually and ask forward
propagation to do the rest. Let P be the forward-supported vertices
and D the desired subset, itself forward-supported.

1. Every vertex in P outside D with an incoming edge from D **must**
   be explicitly forbidden. Otherwise a member of D keeps it alive.
2. Delete those vertices and set D aside. The remaining extras survive
   if and only if they are reachable from a residual directed cycle.
   Additional forbidden vertices must intersect every such cycle.
   Deleting a directed feedback vertex set is sufficient because
   the remaining directed acyclic graph peels away from its sources.
3. For a cheap bound remove unsupported vertices in both directions
   in the residual graph, then delete a smallest remaining layer.
   Every cycle meets that layer by coprimality. This can overpay,
   since the layer can include vertices between two cycles.
   The implementation runs forward propagation again and checks
   that D is recovered exactly.

Of the 22,704,855 extra A vertices, 20,676,601 are mandatory.
Only 1,005 A records need any further correction and 1,007 more
exclusions suffice. B needs 23,151,522 mandatory exclusions and
between 2,510 and 2,537 additional ones. The number of individually
named exclusions is a lower bound for **that operation**, with no
bound on the bit cost of describing a large set by a shared rule.

## Fix the earlier cut before propagating

At a contiguous cut use a coprime orthogonal speed with 2k < p,
fixed width and background boundary. Take the current first unknown
row to be 0. With d = p − k, the previous cut at −d has explicit
slots −d through −1. Today's history supplies every one.

~~~text
load a projected frame at −d with singleton domains y[−d], …, y[−1]
for x = −d, …, −1 in chronological order
    extend using the known y[x], with the ordinary support tests
    if this fails, reject the current prefix
return the d domains now starting at row 0
~~~

At 3c/8 this fixes five stored ten-bit rows at once. There is no
additional branching. In relative slot order the initial slots are
3,4,5,6,7. The successive newly materialized rows are 0,1,2,3,4.
The first step has to form row 0 from y[−16], y[−8], output y[−5]
and the incoming link from y[−3]. Even the earliest row needed for
that materialization is still in the ordinary rolling window.

More generally, on a step x the new inverse is for j = x+d ≥ 0 and
reads j−2p, j−p and x. The direct test reads x−p. For an outgoing
projected link with implicit row v, v ≥ x+d, so its oldest input is
at least −2p. Ordinary middle rows of other links are no earlier than
x−p. The extra 2k < p < 3k join uses terms including x−3k and
x+p−4k, both at least −2p at x = −d. See the offsets in
[ProjectedCycle](../../../src/rlife/row_support.hpp) and the
[replay](rebuild.hpp). The implementation supplies precisely a
2p-row history in an 18-row buffer. There is no lookup by full
old prefix, probe outcome or archived domain during reconstruction.

### Why the construction is exhaustive

Assume the prefix is already physically valid through the cut.
Consider any full solution through it, extended with the quiescent
background past its end. At −d every explicit value of that solution
is in the singleton list. Every omitted value has its actual row as
a possible witness. On each replay step the chosen row is forced
by the prefix. Direct evolution, inverse materialization, projected
edge checks and the extra shared-row checks are necessary equations.
The full solution supplies the same witnesses whenever a join
requires an input to be shared. Induction over these tests and the
d steps retains all its values. A failed reconstruction therefore
refutes the prefix under these hypotheses.

This argument needs sound local tests. It needs neither monotonicity
with respect to another implementation's domain lists nor equality of
two lookahead trees. It also does not make a stronger rejection a valid
answer to every **short finite-horizon** enumeration question. A short
partial need not extend far enough to satisfy those equations. A real
ship has the required continuation into blank rows. For an exact depth
limit, carry its remaining allowance and ending conditions separately.

Physical equivalence does not discharge **ownership**. An input can
be a donated range, a split seed, part of an unfinished round or a
suffix under a lexical bound. Preserve the bound, depth and termination
state. Keep whichever restrictions separate this job from others.
One general way to do that is to intersect regenerated R with each old
D, transmitting a bitmap over R only when it has a value outside D.
Any solution owned before the operation still belongs to R ∩ D.
An empty intersection may close that job. The physical path must
remain recoverable for output. A transposition table also needs to
distinguish different remaining ranges, allowances and start or end
conditions whenever one cannot prove containment.

## Full comparisons

Each number below counts records, including repeated occurrences in
different files. The [full test](rebuild.cpp) includes every record
of the [21 snapshots](../fragments/sources.tsv) and both complete
late trial sets, before their probes. Entries with a failed replay
have empty lists. Standard reconstructed lists had **zero additional
values** in all seven rows of this table.

| Population | Records | Identical full lists | Empty replay | Old values | Removed |
|---|---:|---:|---:|---:|---:|
| E20 | 8,607,433 | 3,703,382 | 1,480 | 152,816,465 | 18,381,978 |
| O21 | 205,390 | 177,925 | 6 | 3,596,667 | 74,367 |
| A12 | 32,989 | 27,077 | 29 | 750,620 | 18,809 |
| L27 | 102,487 | 58,590 | 0 | 8,452,944 | 685,157 |
| O25 | 6,022,354 | 4,091,420 | 0 | 829,544,466 | 63,852,268 |
| Late A | 2,993,096 | 2,197,273 | 262,031 | 31,809,817 | 4,189,814 |
| Late B | 3,506,360 | 2,418,316 | 427,643 | 34,620,641 | 6,491,267 |

Join choice matters. Standard uses the early shared-row test on
3c/8. Scaled can skip it depending on the product size and enables
it on other eligible speeds. Delayed asks a related question when
another row is assigned. Over the 14,970,653 checkpoint records,
Scaled has 2,470,422 extra values at 979,616 records and Delayed
has 6,421,800 at 2,907,944. Conversely, at O25 the Scaled and
Delayed tests reject 247,684 and 172,457 entries, including repeated
records. Neither adds any values there.

[Cross-checking the hints](semantic.cpp) verified each known row of
each bound by the physical equation. Exclude the potentially untried
last symbol. There are 9,602,356 records with at least one disclosed
step and 318,718,461 such steps. Check the available first d values
against each regenerated list. All three variants passed every
membership check, including short hints. **All empty replays were on
records with no disclosed step.** That group includes 5,174,679 O25
records alone. A stored step count of zero says nothing about how
much work an input would have needed later.

### Space against reconstruction cost

Count the [phase and prefix code](QUEUE.md), one extra bit per record
and a flat bitmap over all regenerated values when needed. Include
unchanged metadata and word alignment per block. The Standard estimate
for the 21 files together is 283,745,411 bytes. This is a model of a
**different search state**. The standalone wrapper is lossless.

| File | Old MB | Exact incoming MB | Exact ring MB | Standard with intersection MB | Standard rebuild µs / record |
|---|---:|---:|---:|---:|---:|
| E20 h1874 | 410.18 | 62.59 | 59.02 | 55.67 | 4.22 |
| L27 h24 | 21.64 | 2.01 | 1.38 | 1.28 | 4.58 |
| O25 h28 | 825.76 | 60.61 | 15.02 | 13.20 | 15.47 |
| O25 h28b | 186.41 | 25.02 | 14.32 | 13.40 | 7.10 |
| O25 h442 | 6.61 | 0.86 | 0.73 | 0.69 | 1.89 |

Build time sums one elapsed measurement per reconstruction across
workers. It includes the window copy. It excludes path decoding,
intersection, I/O and controller work. The implementation is a direct
test of the idea with no cache of intermediate calculations between
records. A real implementation could avoid rebuilding on write if
the only constraints that must be preserved were explicit ownership
metadata. Rebuilding at both ends to decide whether to send a bitmap
could be more expensive than saving the old lists.

## Following the old probes until their work differs

[Comparison](difference.cpp) · [Full accounting](../search-results/representation/difference.csv)

Replace only the initial domains at each of the late 24-row trials.
Follow the original chronological Standard 40-row probe, lower bound
and cap. If all lists become identical on the same prefix, charge
the rest of the original subtree exactly. Skip an original child
when its row was eliminated or its extension now fails. Count newly
eligible choices before the old endpoint, or old direct failures that
would now have children, without exploring those alternatives. If
the old witness disappears, or any unseen work is needed, conservatively
charge the full cap to that probe. Charge old caps 8,192 as well.

| Standard reconstruction | A | B |
|---|---:|---:|
| Records with changed initial lists | 795,823 | 1,088,044 |
| Old choices below identical cuts | 116,263,762 | 74,379,893 |
| Old witnesses preserved | 30,303 / 30,303 | 15,054 / 15,054 |
| Noncap probes needing unknown work | 0 | 1 |
| Old cap count | 329 | 162 |
| Original choices | 119,515,058 | 78,441,614 |
| Upper charge after reconstruction | 118,162,322 | 76,481,844 |
| Reduction on this bill | 1.13% | 2.50% |

This measures choices, before the cost of even a single reconstruction.
The 689,674 immediately rejected trials had cost only 1,275,420 choices.
The changed lists usually stop mattering quickly. Treat this as evidence
for **compacting cold jobs**. It gives a poor case for repeatedly doing
the whole reconstruction inside a hot DFS.

For comparison, suppose we just discard saved exclusions, recompute
the physical forward result and optionally restore some exact lists
before saturating again. The following counts show **noncap probes
with new or unresolved work**. An extra row could fail immediately.
The trace cannot price that row.

| Preserved lists | A | B |
|---|---:|---:|
| None | 2,002,340 | 2,314,415 |
| D0 only | 1,291,824 | 1,479,421 |
| D0 through D2 | 373,169 | 324,812 |
| D0 through D3 | 182,371 | 179,869 |
| D1 through D4 | 1,117,467 | 1,255,265 |
| All five | 0 | 0 |

The modes in the CSV are a bit mask of preserved lists. Mode −1
uses the fixed earlier cut. These tests count unobserved choices
on the old skeleton even if an earlier new branch might already
have ended a real probe.

## A counterexample to monotonicity

[Reproducer with no external data](nonmonotone.cpp) ·
[Counts](../search-results/representation/nonmonotone.csv)

Take A trial 266,885, zero-based, and choose row 96. Compare the old
lists with their larger forward closure. In the code's notation the
new row M is projected toward Y. Y starts with 9 or 10 values, above
the threshold of 8 for opportunistic reverse filtering. Both first
passes reduce Y to four values. The old M list stays at 18 values
in the conditional join. The larger version goes from 26 to 24.
This change triggers a second pass. Now Y has four values, so the
reverse test also runs. It reduces M from 24 to 17, dropping value
220 which the smaller input had retained. A direct test confirms
that 220 has no support at the remaining Y values.

Both decisions are sound for a physical ship. An optional test can
change the **pattern of work** as well as the number of list entries.
This is why later inclusion was checked explicitly on the traces and
why the coverage argument uses a physical witness.
