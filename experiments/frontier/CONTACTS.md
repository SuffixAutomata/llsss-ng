# When a temporary seam pays

**Use the seam for the duration of one existential question.** Keep
the queue entry, its row lists and its path as they are. When a check
already has all its inputs and needs just one yes or no, it can split
the calculation into halves and discard both halves immediately. On
the two archived late even-20 families the cheapest policy I found
was to do that at one fixed place in the code. There is no shape
search or per-node policy in the production change.

[Earlier cell experiments](FRAGMENTS.md) ·
[Bounds on reusing work across siblings](TEMPORARY_SEAMS.md) ·
[Which overlap bits matter](representation/STRIPS.md) ·
[General representations](REPRESENTATION.md) ·
[Recorded results](search-results/contacts/) · [Programs](contacts/)

## One place where the answer gets cheaper

The projected engine already tests some small products of candidate
lists more thoroughly. Inside that check, it sometimes asks whether

```text
F(a,b,T) = N       F(c,d,N) = U       F(e,f,U) = y
```

holds for some b in an explicit list Q, y in an explicit list Y, and
hidden rows T, N and U. The old inner loop enumerated eligible whole
U rows for each y and then tried the available b values. The engine
already had an exact three-transfer operation for other joins. I used
it here and sped up its ten-bit AVX2 implementation.

For each y, split the ten output columns into 0–4 and 5–9. The two
halves of each input need columns 4 and 5 in common. Fix those two
bits of U. On each side, take the set of U fragments producing its
part of y and pull that set back through the middle equation. Group
the resulting N fragments by their two shared bits. For **one common
b**, intersect these possibilities with the outputs of the first
equation, keeping the two shared bits of T too. The 16 combinations
of T and N overlaps each occupy one SIMD lane. Return success as soon as
one lane has support on both sides.

Any physical witness selects exactly such overlaps and survives.
Conversely a matching lane joins two local witnesses with the same
b, y and all six shared bits. Their union satisfies every output
column and the original boundary conditions. The unions within a
side are safe because only existence is requested. When the caller
needs the surviving tuples for later reuse, the original collection
path still runs. This preserves the old predicate exactly, including
its limitations as a test of long-term survival.

The [dispatch](../../src/rlife/row_support.hpp) is limited to ten
independent bits on AVX2. The [transfer](../../src/rlife/row_projection.hpp)
uses existing tables. There are no new worker caches, queue fields,
options or changes to branching, depth limits or checkpoint data.

### Replaying the same work

A and B are deliberately selected B36/S245 3c/8 even-20 subtrees at
depth 1,898. [Their provenance](fragments/README.md#inputs) matters.
A follows a known ship. B was expensive. Each trace supplies a 24-row
path, the number of choices spent probing another 40 rows, and the
outcome. Rebuild those paths, sharing adjacent prefixes, then replay
each bounded probe with the archived order and lower bound. Check
each cost, survival flag and cap flag, with an immediate error on
overspending. A cap at 8,192 means unresolved. No new frontier was
generated. Witness identity was outside the recorded data.

| Family | Paths | Probe choices | Kept incl. capped | Capped | Nested seconds | Joint seconds |
|---|---:|---:|---:|---:|---:|---:|
| [A](search-results/contacts/A.full.csv) | 2,993,096 | 119,515,058 | 30,632 | 329 | 58.61, 55.07 | 54.53, 54.56 |
| [B](search-results/contacts/B.full.csv) | 3,506,360 | 78,441,614 | 15,216 | 162 | 37.50, 38.53 | 36.87, 36.87 |

Method order reversed in the second round. A's first baseline
overlapped compilation. Discounting that pair leaves reductions of
0.9%, 1.7% and 4.3%. A separate block sample with three rotating
methods gave median reductions of **2.7% and 1.8%**. Treat this as
a small improvement. The samples use chronological order and the
archived Standard join. The automatic E20 frontier uses Scaled,
which can skip this check. Full search speed and ARM performance
remain unmeasured.

The isolated comparison captured 2,156,523 and 1,039,443 calls.
Group them by Q length (1, 2–3, 4–7, 8–15, 16+) and Y length
(1, 2–3, 4+). An independent implementation of the joint test won
all 30 bins by median time over five passes, checking every result.
That made a size-dependent switch within this operation unnecessary.
These measurements include only the calls. Most replay time is
spent elsewhere.

## Why repeated fragments alone are a poor trigger

The [temporary seam bounds](TEMPORARY_SEAMS.md) concern possible
sharing of much larger calculations. Here the smaller concrete test
caches a two-transfer enumeration with one source row. A whole cache
stores up to four returned rows per entry. The split cache stores
each half's relation with its dependence on both shared pairs of
bits. Its right side runs first and can avoid the left lookup.
All hits use full keys. The counters were collected separately.

| Alternative inside the old nested method | Hit rate A / B | Median seconds A / B |
|---|---:|---:|
| Original | — | 1.874 / 1.010 |
| Whole, 16,384 slots | 58.5% / 58.8% | 1.853 / 1.000 |
| Whole, 1,024 slots | 52.9% / 53.0% | 1.852 / 0.999 |
| Specialized split, uncached | — | 1.878 / 1.013 |
| Split, 1,024 slots each | L 78.9% / 83.1%, R 79.1% / 75.5% | 2.137 / 1.160 |

Splitting exposed more reuse. Reconstructing the answer from two
cached relations still cost 14–15% more overall than the original.
A whole cache saved about 1% here. These results say little about
caching a considerably more expensive calculation at a common
ancestor.

## Would it be worth choosing again in each part of the tree?

Test a third, disjoint set of consecutive blocks of 1,024 probes.
For each block measure four methods in rotating order. They are the
old nested loop, the joint transfer alone, and the joint transfer
with either the small whole cache or the two side caches. Each method
gets its own worker and carries its caches across sampled blocks.
Start fresh on each pass. Cache and table construction are excluded.

Split six passes into two groups of three. Within each group use
the median time for each block and method. In the table, **hindsight**
chooses the cheapest method separately on each block using the same
timings it is scored on. **Repeat** uses the choice made on the other
three passes over exactly that block. Average the two directions,
summing times over blocks so expensive blocks count appropriately.

| Family | Blocks | Best fixed method | Best fixed time | Hindsight saves | Repeat saves |
|---|---:|---|---:|---:|---:|
| [A](search-results/contacts/A.batches.csv) | 46 | Joint + small whole cache | 759.68 ms | 0.38% | −0.32% |
| [B](search-results/contacts/B.batches.csv) | 54 | Joint | 625.43 ms | 0.83% | −0.15% |

Even hindsight leaves just **61 and 94 ns per input** to pay for
a selector and switching. It also profits from timing noise. The
split cache won zero of 200 block comparisons across both folds.
The whole cache improved on joint alone by about 0.7% in A and
essentially tied in B. I left both caches out of the shared engine.
The experiment assumes separate warm workers for free and uses
contiguous blocks as a proxy for locality. A change of representation
with a different lifetime or much larger savings could behave
differently.

## What happened to the local constraint field?

The [previous experiment](FRAGMENTS.md#the-strongest-observation)
supplied both ends of a recorded interval. I implemented a compact
version of that propagation for E20. Each update has a 3×3 input
and one output. It exchanges the possible six-bit patterns on each
horizontal and vertical overlap, the possible center value with the
update that produces it, and three adjacent bits with each applicable
initial row list. A shrinking contact wakes the affected neighbor.
The mirror and exterior birth check are included. A consistent
assignment always retains its own pattern at every contact, so an
empty contact proves failure. Nonempty contacts can still disagree
around a cycle.

On the historical 2,048 inputs per family it reproduced the earlier
totals of unknown cells and fully reconstructed intervals at **all 17
pin counts**. The new question starts at the *end* of an archived
path, supplies the actual rolling history and the five cut domains,
and leaves the future completely open. This drops the optional
lexical restriction in the grid. Sample 65,536 systematic midpoints
of the probe inputs per family. Each horizon starts from scratch.

| Horizon | Inputs rejected A / B | Share of probe choices A / B | Time per input A / B |
|---|---:|---:|---:|
| 16 | 7.13% / 9.15% | 0.20% / 0.51% | 8.18 / 8.40 µs |
| 24 | 38.52% / 43.88% | 2.54% / 5.32% | 13.36 / 13.47 µs |
| 40 | 41.12% / 46.70% | 2.99% / 6.14% | 17.77 / 17.53 µs |

The timing here includes initialization and counting unknown cells,
excluding recovery of input domains. The final line accounts for
80,949 of 2,704,864 choices in A and 86,657 of 1,412,044 in B.
Capped probes are included in total work. No sampled confirmed
survivor failed the test.

### Give the decision procedure perfect information

Time each input three times and keep the median separately for the
ordinary nested probe and for each grid horizon. Time the grid only
through rejection or closure, omitting the unknown-cell census. For
each input i with probe time Pᵢ, give the policy the true outcome and
measured time Gᵢₕ for every horizon h at zero cost. Skip propagation
unless it can reject more cheaply than running the probe. The largest
saving in this cost model is

```text
sum over inputs i of max(0, Pᵢ − min Gᵢₕ over rejecting horizons h).
```

An empty minimum gives zero saving. Divide by the sum of Pᵢ.

| Assumed grid price | A selected | A saving | B selected | B saving |
|---|---:|---:|---:|---:|
| Measured | 46 | 0.032% | 42 | 0.075% |
| One quarter | 1,058 | 0.268% | 759 | 0.392% |
| One sixteenth | 10,758 | 1.164% | 9,893 | 1.810% |

At measured cost, the entire budget for a real decision is about
**6 ns per input in A and 7 ns in B**, averaged over all inputs.
The last two rows simply rescale each measured grid cost. These
are optimistic bounds for a *fresh rejection test* on these samples.
Short timings have noise. This excludes incremental reuse, learning
from failures and using a nonempty closure to speed a subsequent
probe. Each could change the calculation substantially.

## Implication for the next design

Ask what must cross a boundary **after** an operation finishes.
For a yes/no test on fixed lists, the interface is one bit. A dozen
different internal decompositions can implement that same interface
without a queue conversion. For a test whose result must constrain
several future choices, the interface includes their correlation.
Forcing it through narrow local projections can create spurious
combinations and repeated work.

A more ambitious experiment would target the costly probes that
survive propagation. On a failed subtree, record the input facts
actually used to prove it dead. Index the proof by a cheap necessary
key and check all remaining dependencies only on a hit. Price it
by **later choices avoided per proof checked**, including failed
lookups. Geometric shape would follow the proof. A small separator
can still help compute one proof. To prune safely, the guards must
imply the same failure, including any relevant domain restrictions,
bounds and horizon. A cap or a missing witness supplies no such
proof. No learning or new pruning was added here.

## Reproduction

From the repository root, the first two commands only read saved
CSVs. The last one replays the original local binary traces listed
in [the input manifest](fragments/INPUTS.sha256) and writes under
`build/contact/reproduced/`. It requires an AVX2 x86-64 build and
the two local `build/wave/check-*.trials` files. Choose an available
performance core in place of 6 if needed.

```sh
python3 -B experiments/frontier/contacts/report.py
python3 -B experiments/frontier/fragments/temporary_seams.py
taskset -c 6 bash experiments/frontier/contacts/run.sh
```

Single-worker measurements used an i7-12700, GCC 16.2, C++20,
`-O3 -DNDEBUG -march=native`. Timings omit disk reads and worker
construction. The [script](contacts/run.sh) fixes sample offsets,
rotation counts and methods. For block samples, number successive
groups of 1,024 records from zero. Keep indices equal to the offset
modulo the stride.

| Files | Stride, offset | What is measured |
|---|---|---|
| `measure`, `prices` | systematic midpoints | Closure, recovered bits and measured selection costs |
| `profile`, `memo` | 32, 11 | Actual cache hits and five rotating timed passes |
| `requests` | 128, 11 | Isolated transfer calls in size bins |
| `chain` | 32, 17 | Three rotating timed passes, including independent tables |
| `batches` | 64, 29 | Two sets of three passes per sampled block |
| `full` | all | Two paired passes over the original probes |

`standard` is the old nested loop. `native` is the new implementation
using the engine's own tables. `joint` uses independently constructed
tables for the same calculation. In `memo`, `whole` and `small` cache
16,384 and 1,024 whole results respectively. In `batches`, `whole`
always means 1,024 slots on top of `native`. The `best` rows in
`prices` sum all three horizons for `grid_s`, while
`selected_grid_s` charges only the chosen one.

[Transfer tests](../../tests/frontier_projection.cpp) compare the
production predicate with forward row enumeration. The
[gate test](contacts/check_grid.cpp) checks all 512 literal inputs
and random restrictions against direct enumeration at each edge and
in the interior. Both tests also passed with the corresponding x86
acceleration disabled.
