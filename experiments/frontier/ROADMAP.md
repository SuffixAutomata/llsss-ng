# What do the saved searches tell us about the next boundary?

Keep the current queue. Use the size of a family to distribute work.
Use measured time saved on the expensive descendants to choose a
different representation. On the first sample a stronger consistency
test rules out 14.4% of the projected outputs but saves at most 1.9%
of the next probe's trials at that cut. The rejected prefixes were
cheap. Neither a large family nor many cache hits is enough to make an
operation worthwhile.

The [measurement procedure and data](REPLAY.md) cover 3,008 input
prefixes and 11,602 surviving records from two depths of one search.
These are tests of mechanisms in B36/S245 3c/8 even width 20. They
cannot establish universal thresholds for other speeds and widths.
The [later checkpoint](LATE.md) adds tests on the full queue and a
direct construction of relations over several periods for two large
families at depth 1,898.

## 1. Keep breadth layers and bounded probes

The [blind even-20 run](search-results/engine/README.md#3c8-even-width-20-in-b36s245)
recovered the supplied ship in B36/S245 at W = 2,152. A previous row
search on the same problem was interrupted after reaching 4,558
without finding it. The frontier used more trials on different
hardware. The result supports spreading work over depth when a
single branch can remain alive for hours.

The [same partition](search-results/engine/probing.csv) at h = 1,394
in B36/S245 3c/8 even width 20 reached h = 1,490 with 2,476,558
prefixes in 22.90 s without probing. With 40 rows of probing it kept
11,993 in 25.17 s. Peak RSS fell from 498 to 79 MiB. The largest benefit
here is the cost of carrying that queue into later rounds. A 56-row
probe kept only 4,385 entries but hardly changed peak memory again.
Use observed queue bytes, cap hits and expected work at the next cut
when choosing how much to probe. Short
[exhaustions](search-results/engine/README.md#short-comparisons)
can still favor the row engine.

One useful refinement emerged from [period-nine probes](REPLAY.md#keeping-work-from-an-incomplete-probe).
If a chronological probe hits its budget, it can still have exhausted
earlier siblings. Save the **first untried** choice as an inclusive
lower bound along that path. On 32 selected input prefixes this reduced
the work through exhaustion from 328.7 to 294.2 million trials. The
solver now does this without changing the checkpoint format. A single
large input contributed over half of those trials.

The [lineage measurements](search-results/engine/lineage.csv) separate
two kinds of redundancy. In the h = 1,514–1,538 checkpoint, 1,518,193
of the 2,265,999 entries agreed through h = 1,394. Among 39,320,475
distinct prefixes from h = 24 onward, **zero** had a 16-row window
equal to that of another prefix, even at a different depth. That
comparison includes prefixes between stored cuts. It excludes dead
branches, discarded probes and work lost before the checkpoint.
Large shared ancestry supports packing common history and sharing
calculations near a fork. It gives little reason to build a global
visited table for this surviving population. Keep exact loop checks
and retain a way to reconstruct a witness.

There is a [concrete exchange](search-results/engine/README.md#comparing-windows-at-different-depths)
in the next checkpoint. Two histories agree on the first 1,521 rows,
differ within three independent columns for 39 rows, then agree for
122 rows. This one convergence accounts for all 107 repeated windows
among 45,627,629 prefixes. A separate search using only the first
or the last shared 16-row window rules out any continuation past
h = 1,733 in either case. Here an exact merge could have saved
some work on a dead end. For a general substitution one must recheck
every affected neighborhood, keep the start and terminal conditions,
and have a consistent rule such as decreasing lexicographic order if
several substitutions overlap. These observations give little evidence
for the frequency of profitable substitutions in rejected work.
The next snapshot, at 1,874–1,898, contained another 37,115,194
distinct prefixes with no repeated window within that snapshot.
The snapshots share history, so their counts cannot be added.

For scheduling, group records by their ancestor one short step back.
In [three prospective tests](search-results/engine/replay/next.csv)
the largest tenth of families accounted for 69%, 49% and 78% of the
**following** round's trials. But when choosing the same number of
individual records, those with the most siblings accounted for 46%,
8% and 19% of the work. Size helps decide where to split a job.
It is unreliable for deciding whether a particular child deserves
an expensive solver. In the second sample, children in families of
16 or more averaged 1,113 trials each, versus 1,811 for singletons.

## 2 and 3. Compare decisions through a common later cut

The [matched replay](search-results/engine/policy-266.csv) starts
from two partitions of one complete even-20 queue. Each arm gets
exactly the same 1,216 input records, including their domains and probe
information. Choose a method for 16 rows and a 16-row probe. From
h = 282 switch every arm to projected order, automatic lower joins,
16 rows and a 40-row probe. Compare the **multisets of full
histories** at h = 298, ignoring packing and order. Domains and proof
lengths can still differ. Every arm returned the same 1,181 histories.
The common second step encountered two capped probes per arm. A capped
probe keeps the unresolved prefix.

| First method | First trials | Kept at 282 | First s | Following trials | Total s |
|---|---:|---:|---:|---:|---:|
| Projected, auto | 3,727,549 | 9,154 | 1.80 | 11,894,740 | 7.65 |
| Chronological, auto | 3,727,549 | 9,154 | 1.81 | 11,894,740 | 7.69 |
| Irregular, auto | 7,570,863 | 14,007 | 2.84 | 13,065,897 | 9.21 |
| Whole cycle, auto | 10,506,124 | 15,712 | 2.31 | 13,092,554 | 8.69 |
| Projected, full join | 2,733,542 | 8,984 | 2.22 | 11,853,162 | 8.00 |
| Projected, carry 16 | 2,780,169 | 9,061 | 2.69 | 11,865,800 | 8.52 |

Each time sums the two parts, averaged over two runs in opposite
orders on one Intel efficiency core. Times cover solver rounds,
excluding checkpoint I/O. Other cores were busy. This is a small
paired test at a single depth. Differences of a few percent are weak
evidence. Trials include probes and the unit of work changes across
methods.

The [repeat and two additional samples](search-results/engine/replay/decisions.csv)
also compared domains and probe bounds. All six methods matched at
the common cut in each sample, including 595 outputs from a second
set of 1,152 records at 266 and 73 from 640 records at 1,394.
The projected and chronological policies remained the fastest pair.

**Two consecutive wraps.** The [legal cut table](../../src/rlife/frontier_order.hpp)
already permits them. Projected and chronological orders made the same
choices on these inputs. Irregular order made 2,550,290 out-of-order
advances. The current heuristic compares the sizes of the available
row domains. Taking a small domain can open a gap that costs more to
close, interrupt a lexicographic proof, or bypass a useful lower-row
test. This is a test of the whole policy. It does not isolate the cost
of a second wrap. In [six separate short exhaustions](REPLAY.md#isolating-the-second-wrap)
where p = 2k+1, a second wrap is necessary for **any** reordering.
Allowing it cut the number of trials but increased round times by
30–54% with the ordinary 2× threshold. Delaying the work until an
adjacent gap closed largely removed the penalty. I would keep the
general capability and require a measured gain over a complete
sequence that closes the gap before using it automatically.

**Shared phase variables.** The full join saved 26.7% of first-stage
trials and 0.35% of subsequent trials. The
[carried relation](../../src/rlife/frontier_pairs.hpp) recorded
3,535,575 lookups of complete earlier tables, yet it was slower. That
table travels down one path for k assignments. It can be a strict
superset after other domains shrink. It tests a different idea from
amortizing a product over many sibling assignments.

At one parent, the middle row M already determines the chosen row x.
Distinct choices of x cannot repeat an exact (Z,M) request. In the
[first census](search-results/engine/replay/queries.csv) the existing
V cache answered 5.52 million requests. Of 8.56 million Q requests,
zero were repeated at the same parent. The U calculation, independent
of Z for fixed M, saw 1.69 million local repeats out of 6.38 million.
Three variants caching U gave [no consistent gain](search-results/engine/replay/implementations.csv).
The [20-bit guided test](search-results/engine/README.md#checking-solutions)
gives one positive control. Lazy pair words reduced a step from 17.00
to 3.10 seconds with the same 8,776 histories. The
[narrower ARM tests](search-results/engine/joins-arm.csv) favor the
current cheap threshold over always joining.

The [4c/9 replays](REPLAY.md#charging-a-shared-row-test-for-its-product-size)
give a second positive example. On 32 B36/S245 odd-25 inputs,
ordinary projection, a selective join, a full join and carrying a
table took 54.76, 40.67, 43.30 and 48.60 s through exhaustion.
At a later cut the selective join lost the first step but left a
smaller queue and finished slightly ahead. There is value in sharing
the physical witnesses. A table carried down the path has an additional
cost that needs its own justification.
On [32 neighboring rules](REPLAY.md#changing-the-rule) with smaller
strips at the same speed, the selective join saved 57% of the trials
but less than 1% of aggregate time. Keep it selectable by workload.

There is real information in enforcing agreement around the entire
cycle. On the first sample, require a first period X to have some
second period U. For a third period, testing adjacent phase constraints
with separate U witnesses left 68,995 X assignments. Requiring the
same U around the cycle left 37,012. The current projected solver
retained 34,441 X assignments, of which 29,465 passed this exact test.
Neither set contains the other. The exact test covers a fixed horizon,
and projected propagation can impose constraints farther ahead.

| Sample | Projected X | Fail exact test | Share of prefixes | Share of probe trials spent on them |
|---|---:|---:|---:|---:|
| A at 266 | 34,441 | 4,976 | 14.45% | 1.87% |
| B at 266 | 54,197 | 8,930 | 16.48% | 2.97% |
| C at 1,394 | 22,543 | 2,925 | 12.98% | 2.40% |

These [traces](search-results/engine/replay/consistency.csv) give an
upper bound on the probe trials saved by *only* rejecting those X at
the eight-row cut. A persistent relation could save work earlier,
or help with later questions on a surviving X. The practical target
is a calculation that is both expensive and repeated before choosing
all eight rows. Testing for an empty cycle at every probe start in
a separate 16-row experiment cost 7–9% more wall time.

## 4. Look inside a prolific family

For a fixed two-column separator, group left contexts by identical
sets of right contexts. A class with a left and b right contexts costs
min(ab, a+b) entries. The [mixed queue](search-results/engine/windows-1346.csv)
saved 33.69% by this measure at h = 1,333 and 0.51% in the finished
outputs at h = 1,346. These populations differ. Neither number is a
speedup. The [original local measurements](README.md#what-was-measured)
show why independently joining both sides on the separator alone can
admit many spurious pairs.

The more useful question is how many **future queries** can be
answered by the same side transfer. A prolific family can have a
large population, a cheap short proof, and almost no costly queries.
Measure setup and reuse before spending search time constructing the
factorization. Begin with a single fixed central separator. The old
four-row predictor had only a small advantage over a good fixed cut.

A two-column split is exact for the physical equations inside a band
with a fixed starting window. Every radius-one neighborhood lies
entirely on one side plus the shared pair. But dropping forward support
to get that independence exposes 1,166,196,332 physical eight-row
continuations in sample A. Keeping the saved unary lists and the
lexical lower bound still leaves 235,577,489. Joining through one
additional period leaves 463,812. The projected search generated
34,441. These are logical counts. The first number can be represented
by five independent factors per family with 92,250 total tuples.

On actual [eight-row families](search-results/engine/replay/families.csv)
the central separator saved 5.1%, 8.2% and 6.3% of entries in A, B
and C. A 16-row probe reduced those figures to 1.5%, 0.5% and 0.2%.
Keep the support filters. Test a local transfer inside an expensive
factor before attempting to separate complete surviving prefixes.

## 5. Generalize the boundary after measuring the alternatives

Treat a local operation as a way of taking a particular group of
prefixes to another contiguous cut. The comparable cost is preparation
plus expansion, probe, packing, and the cost of the surviving work at
a common later cut. Under memory pressure also charge the peak live
bytes and any spills. An early decision can change the quality of
saved domains or lower bounds, so equal queue lengths are insufficient.
Compare on held-out families and separate width, speed, symmetry,
depth and probe policy. A useful decision rule must be cheap enough
to apply before the work it predicts.

For a reusable table, let B be construction time, n the number of
future requests before its inputs change, c the average time to answer
one from scratch and q the lookup and validation time. Build when
n(c−q) exceeds B, allowing for uncertainty and memory. Estimate n from
recent requests with the **same key**, and c from the product sizes
and actual elapsed time. The number of descendants is only an upper
bound if each descendant can issue at most one such request. A
stronger test also earns credit for work avoided on later cuts.

A simple way to bound an exploratory cache's cost is to let each unit
of ordinary work earn ε units of time for optional construction and
lookup. Spend only that balance, aborting an incomplete build and
falling back to ordinary support tests. If the cache gives exactly the
same answers, traversal and output as the baseline, the added work is
at most ε times baseline work, plus any final uninterruptible operation.
This argument requires accounting for all overhead and a fixed work
model. It does not bound elapsed time under contention. It also stops
applying as soon as an operation changes the search order or the probe
outcome. That is where the paired replays matter.

**Correctness contract.** Every operation must cover every possible
completion of its input, or keep another prefix with the same future
and a reconstructible witness. Exact relations can replace enumeration.
A superset can rule out a branch only when it has no support. Missing
or incomplete work, including a budget hit, falls back to enumeration
or stays on the queue. A gap must either close or be saved with every
unresolved constraint needed to resume. Check a proposed return by
physical evolution. No sampling score is a reason to discard work.
Agreement of replay histories is a useful implementation check. The
[small physical oracles](search-results/engine/README.md#checking-solutions)
and independent strip exhaustions test existence and absence separately.

## Repeating the paired test

Use the completed h = 266 checkpoint of the
[second even-20 run](search-results/engine/README.md#3c8-even-width-20-in-b36s245).
Part numbers refer to the packed blocks of that particular file.
Other schedules can pack different records together.

```sh
taskset -c 19 python3 -B experiments/frontier/replay_policy.py ./rlife \
  build/wave/newarm/build/verify-a30/frontier_latest build/policy.csv \
  --parts 512 --part 197 315 --repeats 2
```
