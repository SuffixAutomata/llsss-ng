# Matched replays of saved frontiers

These experiments support the [roadmap assessment](ROADMAP.md).
Samples A, B and C use B36/S245 3c/8 even width 20. A and B come from
the second open search, C from one partition of the original search.
They are samples of work present at particular depths. They are neither
independent draws from all searches nor random samples of all partials.
The inputs already survived the generating run's probes.

| Sample | Input depth | Input records | Partition count | Selected parts |
|---|---:|---:|---:|---|
| A | 266 | 1,216 | 512 | 197, 315 |
| B | 266 | 1,152 | 2,048 | 43, 309, 696, 1010, 1119, 1427, 1678, 2015 |
| C | 1,394 | 640 | 1,024 | 43, 309, 696, 911 |

Each input record defines a family. The key in the per-family CSVs is
the sample, part and zero-based record index within the materialized
partition. The [input checksums](search-results/engine/replay/inputs.sha256)
identify the exact packed files. The [decision timings](search-results/engine/replay/decisions.csv)
use solver seconds on one Intel efficiency core, excluding checkpoint
I/O. Each part was run in both orders. Other cores were busy. Differences
of a few percent warrant further testing.

## Same cut, different decisions

Advance 16 rows with a 16-row probe, then another 16 with a 40-row
probe. Use projected order and automatic joins on the second step.
The [driver](replay_policy.py) compares multisets of full histories
and also multisets including the five explicit domains and probe bounds.
It ignores packing and the order of the records. All comparisons
matched the first projected run for the same part.

| First policy | A seconds | B seconds | C seconds |
|---|---:|---:|---:|
| Projected | 7.769 | 4.662 | 0.912 |
| Chronological | 7.766 | 4.642 | 0.913 |
| Irregular | 9.376 | 6.284 | 1.200 |
| Whole cycle | 8.793 | 5.515 | 1.064 |
| Full join | 8.142 | 5.002 | 1.020 |
| Carry 16 | 8.690 | 5.442 | 1.144 |

The [implementation trials](search-results/engine/replay/implementations.csv)
use the **first step only**. Each alternative was tested in a separate
development build against a baseline compiled for the same width.
All output payloads matched within each group. The solver defaults
were left unchanged by these trials.

* For a fixed M, enumerate and store the eligible U values as successive
  Y values are requested, reusing them on the next Z. Clear the list
  when M changes. The three cases are always, when the parent has
  multiple Z values, or when it has at least three Z values and at most
  four Y candidates. None gave a repeatable improvement across samples.
* Just before probing, use [BandCycleFor](../../src/rlife/frontier_band.hpp)
  on the current domains. Reject an empty cycle, continue the ordinary
  probe on a nonempty cycle or an overflow. Restrict to interior cuts.
  Doing this everywhere increased time by 8.6%, 7.2% and 6.7%. A
  minimum of four or eight candidates for the next row largely removed
  the extra work and most of the trial savings.

## How much information does a phase relation preserve?

For one input, call the previous two periods A and B and the next
three X, U and V. F computes one physical Life row, including the
exterior halo. For j = 0 through 4 the equation for X is
`F(A[j], B[j], X[j]) = B[j+3]`. For j = 0 through 2 we also need
`F(A[j+5], B[j+5], X[j+5]) = X[j]`. This gives five independent
components. Component j contains X[j] and, where applicable, X[j+5].

The [family replay](replay_families.py) counts the product exactly
with and without the saved unary restrictions, then applies the
chronological lower bound. It also counts the physical two-column
factorization without listing that product. For each seam value the
left and right context counts multiply across the five components.
For positive a,b, min(ab,a+b) equals a+b less one if a=1 or b=1.
This lets us sum the entry cost by counting the singleton sides.
The [family table](search-results/engine/replay/families.csv) stores
these counts and the exact context-list costs at real solver cuts.
For example, `d8p16` means an eight-row advance and a 16-row probe.

To admit U, connect component j to component (j+3) mod 5. Its edge
contains the possible U[j] satisfying
`F(B[j], X[j], U[j]) = X[j+3]`. For j below three also require
`F(B[j+5], X[j+5], U[j+5]) = U[j]`. The sets of U variables on
different edges are disjoint. A [closed path](phase_cost.py) is
therefore necessary and sufficient for these 16 equations.

For V, adjacent edges have to agree on their U witnesses. Testing
each adjacent pair separately allows one edge to make different
choices of U on the two sides. The [three-period oracle](third_period.py)
requires one closed assignment. For each X, compose five Boolean
relations on the U witnesses and test the diagonal for a return.
It counts X once regardless of how many U or V assignments work.
The test is exact for those 24 equations with the given starting lists
and lower bound on X. It does not enforce an inherited lower bound
on later periods or certify arbitrary continuation.

| Count | A | B | C |
|---|---:|---:|---:|
| Physical X | 1,166,196,332 | 1,860,020,884 | 186,813,259 |
| With saved lists and bound on X | 235,577,489 | 366,721,037 | 25,481,033 |
| With U | 463,812 | 805,149 | 260,509 |
| With locally supported V | 68,995 | 118,543 | 42,948 |
| With a common U for V | 37,012 | 57,491 | 24,838 |
| Ordinary projected X | 34,441 | 54,197 | 22,543 |
| Projected X with a common U for V | 29,465 | 45,267 | 19,618 |
| Projected X surviving a 16-row probe | 4,484 | 4,871 | 2,247 |

The [consistency table](search-results/engine/replay/consistency.csv)
also counts requests for adjacent relations and distinct keys within
each family. The cost trace counts actual trials in the automatic
probe for each X. It agrees on every X and its survival outcome.
No probe capped in this eight-row experiment. All surviving X and
all X observed in an unprobed 16-row advance passed the exact test.

Projecting the *observed* X back onto adjacent pairs of components
is a separate test. Rejoining those pairs and applying the bound
gives 75,990 combinations in A, versus 34,441 observed. Taking
independent component lists without the bound gives 4,491,453.
An edge relation is a useful filter, but an observed pairwise
projection alone cannot replace a queue of supported paths.

## Reuse and future work

The [query census](search-results/engine/replay/queries.csv) uses the
full lower-row join on a 16-row step with a 16-row probe. The
[observer](audit_joins.cpp) keys V by the complete W list and the
fixed input rows, Q by that key and its remaining inputs, U by the
five materialization inputs. It distinguishes a Q existence test from
a complete query. It counts repeats at equal depth within one family
by the distance to the most recent matching request's shared ancestor.
The buckets are the same parent, 1–3, 4–8, 9–16 and farther. V hits
already served by the parent cache appear separately. These are
identical input keys, so different inputs with identical answers
can still escape detection.

For a [prospective check](replay_work.py), advance eight rows and
probe 16. From those actual survivors advance 16 more rows in
chronological order with automatic joins and probe 40. Count trials
per child and check the totals against the solver for each partition.
The [next-round data](search-results/engine/replay/next.csv) identify
the originating family by `parent`. These trials include probes.
Some questions are repeated under a longer horizon. This measures
the work actually done on resumption.

The table reports the percentage of next-round trials concentrated in
the highest-scoring tenth. Give ties at the cutoff proportional weight.
The populations in the top and bottom groups differ.

| Population and score | A | B | C |
|---|---:|---:|---:|
| Families by initial next-list size | 6.3 | 10.6 | 4.6 |
| Families by unprobed eight-row outputs | 56.9 | 32.5 | 58.6 |
| Families by surviving eight-row outputs | 69.1 | 49.2 | 77.8 |
| Families ranked in hindsight | 85.9 | 72.3 | 84.2 |
| Individual survivors by family size | 46.3 | 8.0 | 18.8 |
| Individual survivors by next-list size | 8.5 | 12.3 | 9.6 |
| Individual survivors by next choices after applying bound | 47.1 | 14.3 | 21.2 |
| Individual survivors by sum of five domain sizes | 57.9 | 16.1 | 19.9 |
| Individual survivors ranked in hindsight | 84.4 | 74.3 | 70.9 |

## Isolating the second wrap

For a coprime speed with p = 2k+1, projecting only isolated wraps
forces chronological order. At a contiguous cut the wrapping phases
are k+1 through 2k. Only offsets 0 through k−1 have a wrapping
predecessor. Picking any i from 1 through k−1 moves a wrap to i,
whose successor i+k is still a wrap. This family gives a clean test
of enabling two wraps. In particular the automatic 3c/8 join is absent.

The [order trials](search-results/engine/replay/wraps.csv) start from
blank, with step 2p, no probe, no cache and one Intel efficiency core.
Each line sums round times and the table averages two runs in opposite
orders. All 108 runs exhausted. The single-wrap control used the same
irregular-order code with adjacent wraps forbidden. It made exactly
the chronological choices. The double-wrap variants permit a change
when the alternative domain is at least 2, 4, 8 or 16 times smaller
than the current best. The 2× variant is the usual irregular policy.

| Rule and strip | Chronological s | Single s | Double 2× s | Double 8× s | Delayed 4× s | Full join s |
|---|---:|---:|---:|---:|---:|---:|
| Life 4c/9 odd 15 | 1.036 | 1.048 | 1.396 | 1.103 | 1.038 | 0.959 |
| Life 4c/9 even 16 | 1.020 | 1.024 | 1.330 | 1.077 | 1.016 | 0.921 |
| Life 4c/9 asymmetric 9 | 2.325 | 2.343 | 3.445 | 2.508 | 2.335 | 2.285 |
| HighLife 3c/7 odd 17 | 1.463 | 1.479 | 2.240 | 1.577 | 1.475 | 1.730 |
| HighLife 3c/7 even 18 | 1.578 | 1.595 | 2.423 | 1.715 | 1.604 | 1.838 |
| B36/S245 2c/5 odd 17 | 0.222 | 0.227 | 0.302 | 0.231 | 0.225 | 0.341 |

The delayed prototype permits only the order 1,0, at a 4× ratio.
When assigning 1 it materializes the incoming list and leaves the
two hidden rows alone. On choosing 0 it checks its outgoing edge,
materializes the possible middle rows for that choice, tests the
remaining link and resumes ordinary propagation. This avoids testing
the same three-link composition before and after committing 0. It
breaks even here. A gap with more than one unresolved choice could
have a different tradeoff.

The full join uses chronological choices with `--frontier-pairs 0`.
For Life odd 15 it reduced trials from 6,356,578 to 1,098,263. For
HighLife odd 17 it reduced trials from 7,884,855 to 1,861,746. Only
the first of these saved time. Carrying tables with a threshold of
16 was slower than performing the join afresh on all six strips.
These tests isolate the operation on small exhaustions. A probe can
already do some of this work, and changing order affects what part of
its proof can be reused.

## Keeping work from an incomplete probe

The [period-nine trial](search-results/engine/replay/probe-bounds.csv)
uses an early queue in B36/S245 4c/9 odd width 25. Run from blank
with one worker, no cache, 45 probe rows, step 18 and a stop at h = 20.
The original solver took 29,910,316 trials to produce 3,290 records.
The checkpoint before the change has SHA-256
`2b003bf76096460d4517b44a6f303c70ff9b34b44f38c8e3e425b6aafdd62ff3`.
Split into 3,290 parts and take the 32 evenly spaced part indices in
the CSV. Use the same inputs for every arm, including their bounds.
These tests use 13-bit specializations on the same Intel efficiency
core, one worker, no cache and a 45-row probe.

| Step | Final h | Save at cap | Trials | Cap hits | Kept | Round seconds |
|---:|---:|:---|---:|---:|---:|---:|
| 1 | 24 | No | 261,617,045 | 11,178 | 4,129 | 44.73 |
| 1 | 24 | Yes | 210,293,269 | 10,071 | 3,322 | 35.71 |
| 4 | 28 | No | 323,996,461 | 4,213 | 228 | 58.54, 58.57 |
| 4 | 28 | Yes | 290,775,641 | 4,191 | 206 | 51.87, 51.92 |

The four-row comparison was repeated with the arms reversed. Counts
matched exactly. Resuming each of the seven nonempty parts per arm
from the first comparison with the same original solver exhausted them
all, costing a further 4,698,495 and 3,419,609 trials respectively.
Part 244 alone contributed 178 million baseline trials before resuming.
This is a sample of a difficult early layer, not a prediction for an
entire run. The [even-20 replays](#same-cut-different-decisions) above
predate this change.

Both versions retain an unresolved prefix after 8,192 trials. Previously
only a probe that reached its horizon could preserve the fact that it
had searched earlier siblings. The new version also saves that fact at
a budget stop, only along the contiguous chronological part of the
path. In either case **equality with the saved bound remains legal**.
At a budget stop we may have read the next row without trying it.
The [regression](../../tests/frontier.py) reloads a capped checkpoint,
checks that the known ship remains possible and compares the entire
next layer with an unprobed expansion filtered by the inclusive bounds.

## Charging a shared-row test for its product size

Use the [same 32 parts](search-results/engine/replay/odd25-inputs.csv)
at h = 20 and three groups from an in-progress B36/S245 4c/9 odd-25
round. The latter checkpoint contains 1,010,692 unprocessed records at
h = 28, 114,885 intermediate donations at h = 29–42 and 99,717 outputs
at h = 46. Its cumulative choice count is 243,556,012,900 and its
SHA-256 is
`5abd6ec22dd9c0df9333111a51ea2d76b365ad4d475c2c3536b13e8c7817efe3`.
These three groups were sampled separately, taking a partition near
the middle of each of twelve equally spaced ranges of packed blocks.
Packing and donation depend on the original thread schedule. The sample
of finished outputs can favor earlier or cheaper work.

Use projected order, one worker, an 18-row step, a 45-row probe and no
window cache. At h = 20 the warmup policy clips the next two steps to
four rows each. At h = 28 or at a donated cut, finish the pending
round at 46. At h = 46 advance to 64. Switch every nonempty result
to `auto` and keep searching that part until exhaustion. This charges
each method for the work its survivors still require. Every sampled
part exhausted. This is a conclusion about those parts only.

The first stage compares four values of `--frontier-pairs`. At this
speed `auto` skips the optional test. The new `scaled` mode skips it
when the product of the Z and M domain sizes exceeds four times the
next chronological domain size. Mode `0` always attempts it within
the size limits. Mode `16` can additionally save small complete
tables for later use. All four keep the regular support propagation
and the inclusive probe bounds. Only complete tests can reject work.

The [per-part measurements](search-results/engine/replay/odd25-joins.csv)
include the first decision and the common follow-up separately.
The table gives mean round seconds through exhaustion over two runs
with the order reversed within each pair of policies. Each repetition
gave identical counters for its part and mode.

| Starting group | Records | Auto | Scaled | Full | Carry 16 |
|---|---:|---:|---:|---:|---:|
| h = 20 | 32 | 54.759 | 40.674 | 43.300 | 48.599 |
| h = 28 | 1,536 | 15.593 | 12.331 | 13.196 | 15.004 |
| Donated | 1,552 | 0.550 | 0.408 | 0.447 | 0.503 |
| h = 46 | 1,594 | 23.323 | 22.131 | 23.496 | 26.512 |

Two rankings would change with a different metric. In the first
group the full join needed 60.36 million trials and the scaled one
needed 70.08 million, yet the latter finished sooner. At h = 46 the
scaled join lost the first step 14.18 s to 13.84 s. It left 357
records at 64 versus 797 and required 7.95 s to finish them versus
9.49 s. The difference at that depth is small. For a durable
improvement the reduced work must pay for both the test and the
cost of moving its survivors through the queue.

The [driver](replay_joins.py) checks each file against the manifest.
The inputs are local benchmark files. The archived tables and the
score checker can be used without those binary files.

```sh
python3 -B experiments/frontier/replay_joins.py ./rlife benchmarks/frontier/p9 \
  build/odd25.csv --mode auto scaled 0 16 --repeats 2
```

## Changing the rule

The [cross-rule test](replay_rules.py) takes all single-entry changes
of B3/S23 and B36/S245 in the outer-totalistic rule table, leaving B0
and B1 alone. Run all 32 rules from blank at 4c/9 odd width 15. Use
an 18-row probe, an 18-row step and no cache. At h = 54, switch both
arms to ordinary projection for one more step. Compare the entire
multiset of histories, domains and lower bounds at h = 72. Some rules
already exhausted. A surviving queue at 72 is inconclusive.

The [two runs per policy](search-results/engine/replay/rules.csv)
matched on all 39,270 surviving records across the 32 rules.
The scaled policy reduced 233,762,740 trials to 100,249,619.
It had a lower mean time in 27 cases, including some very small
examples, but the sum of the means barely changed, from 35.964 to
35.821 seconds. In B346/S245, the most expensive rule, time increased
from 13.21 to 14.16 s. Both arms ended with the same 26,794 records.
Counting wins alone or counting trials alone overstates the utility.

```sh
python3 -B experiments/frontier/replay_rules.py ./rlife build/rules.csv
```

## Reproduction

The CSVs and checksums are in the source tree. The 14 even-20 and 68
odd-25 binary inputs are local benchmark artifacts under
`benchmarks/frontier/even20` and `benchmarks/frontier/p9`.
The [score checker](score_replays.py) needs only the checked-in
tables. The [small independent tests](check_replays.py) compare
inverse images to literal neighborhoods and the graph counts to
exhaustive products and binary vertical rules.

```sh
python3 -B experiments/frontier/score_replays.py
python3 -B experiments/frontier/check_replays.py
```

For a fresh run use an empty output directory. Set the parts as in
the sample table. The example uses A. To use a full checkpoint as
the source, set `inputs` to its file path. Pass `--archive DIRECTORY`
to the policy driver to save the chosen parts.

```bash
set -eu
exp=experiments/frontier
inputs=benchmarks/frontier/even20
out=build/replay-A
mkdir -p "$out"
parts=(--parts 512 --part 197 315)
g++ -std=c++20 -O3 -march=native -Isrc "$exp/audit_joins.cpp" -o "$out/audit"
python3 -B "$exp/replay_policy.py" ./rlife "$inputs" "$out/decisions.csv" "${parts[@]}"
python3 -B "$exp/replay_families.py" ./rlife "$inputs" "$out/families.csv" "${parts[@]}"
python3 -B "$exp/replay_families.py" ./rlife "$inputs" "$out/seeds" "${parts[@]}" --export
"$out/audit" <"$out/seeds" >"$out/queries.csv"
"$out/audit" --trace "$out/trials" <"$out/seeds" >"$out/probes.csv"
python3 -B "$exp/third_period.py" ./rlife "$inputs" "$out/consistency.csv" \
  "${parts[@]}" --trace "$out/trials"
python3 -B "$exp/replay_work.py" ./rlife "$inputs" "$out/next.csv" \
  "${parts[@]}" --trace "$out/trials" --audit "$out/audit"
```

The timing variants were temporary builds. These commands reproduce
the measurements on the regular solver and the independent oracles.
