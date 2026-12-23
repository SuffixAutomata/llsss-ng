# A bounded first pass that can spend the small shares

The [integer cutoff](WEIGHTS.md#a-bounded-first-pass-that-can-be-resumed)
occasionally gives no work at the target depth. In both late jobs,
with the ordinary physical count W and a limit of 1,024 choices at
each depth, **no 24-row trial** has a large enough share. Give each
branch an interval of the same length as its share. Visit those
containing a point of an equally spaced grid. At the same limit
**every shift** of that grid reaches at least one recorded 40-row
witness in each job. Which witnesses it reaches can vary greatly.

This gives a bounded, interruptible way to prioritize a subset of a
large job. The rest still belongs to the original job. The reference
ship itself is missed by one of these passes. Neither the minimum
yield on other jobs nor the elapsed time follows from this example.

[Local count W](WEIGHTS.md) · [Tests on multiple cuts](VOLUME.md) ·
[How much work follows a hit?](TURNS.md) ·
[Change the settings in the viewer](../search-results/representation/explorer.html#archive)

## One integer per end of the interval

Start with the actual job and its remaining lexical range. Use
M = 2⁴⁴ and initial interval [0,M). At a prefix with interval
[L,L+m), price all eligible next rows in their original order,
after applying the inclusive lower bound. Use equal weights, W or
W². For a single option just give it the whole interval. With
positive total weight S, allocate consecutive intervals starting at L.

~~~text
size(x)  = floor(m × weight(x) / S)
start(x) = L + sum of size(u) for eligible u before x
~~~

The unused tail stays vacant. Some children may receive zero.
An empty physical list gets its usual exact treatment. An unpriced
or all-zero split can defer the whole prefix. No weight, including
zero, serves as a proof of failure.

Choose Q = 2ᵇ points, spacing s = M/Q, and keep one fixed integer
R for this job through all refinements. For a repeatable example
the tables use `0x9e3779b97f4`. The points are

~~~text
r = R mod s
r + i s       for 0 ≤ i < Q.
~~~

Visit a child [a,a+c) once if it contains a point. In unsigned
arithmetic on these powers of two the test is
`((R - a) & (s - 1)) < c`. Visit no descendants if it misses.
Three facts follow immediately.

* **Bound.** Intervals at one depth are disjoint. There are at most
  Q attempted row choices per generation depth, including failures.
  Descendants can only lose points. Through H rows this costs at most
  HQ generation choices. Looking up eligible options, computing W,
  testing the selected endpoints and pursuing later survivors cost
  extra.
* **Coverage.** Every interval of length at least s is hit. For
  uniform R the chance of hitting a given interval is min(1,c/s).
  This recovers everything the length cutoff selects and gives
  shorter intervals a chance. A zero allocation is always deferred.
* **Nesting.** Halving s keeps all the previous points. A word
  selected at one level stays selected. At b > 0 a completed
  earlier round has already handled exactly the selected endpoints
  containing a point at spacing 2s. Skip those endpoints. Their
  prefixes may still lead to new work. Replaying generation from
  b = 0 through B therefore costs at most H(2Q−1) choices for
  Q = 2ᴮ, before an ordinary exhaustive remainder.

A four-way example with M = 16, sizes 7, 3, 3, 2 and one vacant
unit illustrates the difference. At Q = 4 only the first child
passes the length cutoff. At r = 2 the points 2, 6, 10, 14 visit
the first, third and fourth. The two points in the first child
can diverge at the next split.

[Integer operations](grid.hpp) include a long division fallback
when the numerator would exceed 128 bits. The fallback assumes a
normalizer below 2¹²⁰. For a wider implementation, check the bounds
on the scores as well as the quotient before choosing integer types.

## Where the rest of the search lives

Take a fixed generation depth H for a breadth-first job. Ordinary
row checks and every ending test remain active, including before H.
A priority pass can use depth-first traversal. The following is a
specification for an integration. The measurements below replay
archived paths only.

~~~text
for each chosen grid level in increasing order
    walk the original job down to depth H in lexical order
        descend only into intervals hit at this level
        check any earlier terminal condition in the original context
        at H, handle each newly hit endpoint once
            discharge a proved failure, or
            transfer a survivor or pending probe to its next owner
    mark the level complete only after all its transfers are durable
resume the original generator on the outstanding range
    handle every remaining endpoint, including all zero shares
    keep responsibility for earlier terminal tests
~~~

At the last completed level the first missed edge of any missed
word is unique. Its whole subtree is available to the ordinary
generator. This partitions the unvisited work into disjoint ranges.
One can enumerate these ranges by regenerating the selected prefixes,
taking all missed children with the ordinary unscored generator.
Alternatively use an ordinary traversal with an **exact list of
handled endpoints** as described below. A negative result still
requires discharging every remaining range, survivor and cap under
the original stopping rule. A valid reconstructed ship can end an
existence search early. For strict breadth first, finish the whole
layer before publishing the next complete layer.

### A cursor or a partition

The ordinal range of the points in [a,a+c) is

~~~text
[ceil((a−r)/s), ceil((a+c−r)/s)).
~~~

Worker partitions can be consecutive ordinal ranges. Descend into
an interval only if these ranges overlap. At a shared terminal the
worker owning the **first** point handles it. At a particular depth
each worker boundary cuts at most one nonempty point range in two.
With J workers this adds at most J−1 duplicate prefix visits per
depth. Total visits across the ranges are still at most Q per depth
since each visit has a distinct point at that depth. The work can
be very uneven. A point can fail immediately or lead to an expensive
probe.

A restart needs the job identity and context, interval policy and
version, R, level, assigned range and next unhandled ordinal.
Keep the original lists or a reproducible reconstruction, lexical
bounds, terminal flags and depth allowance. Save the state of any
interrupted test or return responsibility for it to the job.
A cursor can pass a terminal only after the result or new owner is
durable. A child with several points should be handled only at its
first ordinal, even after a restart in the middle of that interval.
Do not silently change normalizations or reorder lists between
levels. If abandoning an unfinished pass without a precise record of
the work done, retain the unfinished range for ordinary processing.

### Finishing without a second scoring pass

An ordinary chronological traversal can skip an already handled
probe by matching its exact endpoint against a list in **traversal
order**. It still regenerates that path. For the two 24-row jobs
the past is fixed. [Seven rows](QUEUE.md#encode-a-path-by-direct-physical-evolution)
at offsets 3, 11 and 19–23 determine the entire endpoint by forward
evolution. Thus at ten bits per row the identifiers alone need
70 bits each, at most **8,960 packed bytes** for Q = 1,024. This
excludes the parent, list lengths, cursors, interrupted tests, saved
witnesses and ownership records. At other lengths use the appropriate
decoding plan. Retain literal identifiers for any exceptional path
that fails the reconstruction check.

A completed single pass emits those identifiers in traversal order.
For several passes, use one cursor per ordered stream or merge by
decoded word. Numeric order of the seven rows alone need not agree
with traversal order. Skip only a full match under the same job,
probe and stopping conditions. A cap matches only if its remaining
work has an owner. If policy changes invalidate the correspondence,
leave work pending. A Bloom filter positive would be insufficient.

The [endpoint check](receipts.hpp) reconstructs all 6,499,456
archived trial words by this method. For each job and each of the
three weights, pack the words hit at b = 10 in a single stream.
Also pack them separately by the level that first reached them.
Comparing all archived trials against these streams skipped exactly
the selected trials once in both implementations. At levels 0–10
the test restarts the ordinal walk at every possible cursor,
including the end, and compares with direct containment of the
individual points. All 2,058 positions per case matched. The test
assumes an exact transfer for pending probes. It checks no disk
transactions.

## The two complete lists of 24-row trials

[Replay](grid_tape.cpp) · [All levels](../search-results/representation/grid_tape.csv) ·
[Meaning of the inputs](README.md#data-and-scope)

Jobs A and B are the late 3c/8 even-20 examples with the Standard
join. The data contain every generated 24-row trial in their ranges,
the full cost of its subsequent probe and the outcome. A confirmation
is a witnessed extension by another 40 rows. Budget stops at 8,192
probe choices are charged in full and remain unresolved.

At each known proper prefix the replay reconstructs **every** eligible
option. The child may be absent from the recorded trie. Such an exit
at depth h was unable to make it to 24 under the same generator. If
its interval contains n points, charge one attempted choice, between
zero and (24−h)n additional generation choices and no probe. There
is no need to run that branch. Exits are disjoint. For the mean upper
bound an interval of length c has c/s points in expectation, even
when this exceeds one. A known prefix or trial is charged once with
probability min(1,c/s).

To get the probability of at least one confirmation, project every
confirmed trial interval modulo s, split at wraparound and measure
the **union** divided by s. All siblings use the same offset. Their
events can coincide or exclude one another. Multiplying individual
miss probabilities would give the wrong result.

### How much work at Q = 1,024?

These means integrate over all integer shifts. The final column
bounds the mean of generation plus probe choices, rounded outwards.
It excludes scoring and the ordinary fallback.

| Job | Weight | Mean trials | Mean confirmed | Mean caps | Chance of any confirmation | Mean choices |
|---|---|---:|---:|---:|---:|---:|
| A | Equal | 0.47 | 0.00024 | <0.01 | 0.024% | 555–21,899 |
| B | Equal | 0.69 | 0.00041 | <0.01 | 0.041% | 508–22,724 |
| A | W | 134.72 | 15.74 | 2.31 | 100% | 87,618–98,673 |
| B | W | 126.44 | 15.19 | 1.21 | 100% | 75,795–87,256 |
| A | W² | 492.51 | 181.83 | 34.91 | 100% | 979,070–982,357 |
| B | W² | 463.23 | 121.07 | 9.43 | 100% | 561,222–564,321 |

The first level at which **every shift** hits a confirmed trial
uses 1,024 points in both jobs for W. For W² it uses just 16 in A
and 32 in B. For equal weights these limits are 2²³ and 2²². This
is about the particular recorded sets of confirmations. A lexical
traversal can find one much sooner than completing the pass. Its
first confirmation cost just 1,642 / 5,544 probe choices.

The next table uses the fixed R above. Generation bounds in the
last column are cumulative for levels 0 through 10, including
revisits. Newly reached trials need only be probed once.

| Job | Weight | Trials | Confirmed | Caps | Known options priced at b = 10 | Generation through b = 10 |
|---|---|---:|---:|---:|---:|---:|
| A | W | 132 | 13 | 8 | 33,089 | 11,312–33,516 |
| B | W | 128 | 15 | 1 | 31,661 | 12,052–35,152 |
| A | W² | 481 | 174 | 33 | 31,154 | 11,120–17,670 |
| B | W² | 465 | 119 | 11 | 35,468 | 11,698–17,812 |

The A ship path occurs with W² at this setting. With W its
interval has length 955,004,031 and s is 17,179,869,184. Only
5.56% of shifts select it. The chosen R misses it. A guarantee
about some confirmation gives very little protection to a
particular valuable confirmation.

**Cost of falling back.** If the original generator is run again
and the recorded probes are reused exactly, the last column bounds
the extra row generation. For W these upper charges are 0.024% and
0.033% or less of the original generation plus probe totals
142,723,121 and 109,183,958. The 132 / 128 endpoint identifiers
would occupy 1,155 / 1,120 bytes packed. Neither calculation bounds
total CPU overhead. For example, in A, W at level 10, beyond the
33,089 known options there are 751 exits and up to 11,165 further
attempts. A very loose extra bound on pricing is 1,024 times
their sum, since each additional visited parent can have up to
1,024 row values. The [measured cost](WEIGHTS.md#cost-of-the-count)
depends on the lists. Full exhaustion by the same generator and
probe has no source of savings here. An improvement needs a
different stopping point, a cheaper later proof or better use of
memory or parallel resources.

### Reading the columns

* `guaranteed`, `guaranteed_good` and `guaranteed_ship` count
  trials whose own interval is long enough to guarantee inclusion.
  `known` and `exits` count selected recorded edges and the first
  missing ones. `unseen` is the upper charge below those exits.
  `priced` counts all eligible letters at known selected parents
  with more than one option, including those without a selected
  child. For equal weights it is the same count of available
  letters, without a physical counting cost.
* `trials`, `confirmed`, `caps`, `probes` and `reference` describe
  the endpoints at this level including earlier endpoints.
  `repeat_low` and `repeat_high` are generation costs through every
  level up to this one. These columns use the fixed shift.
* Divide each `mean_` column **and** `hit_phases` by `step` to
  obtain the expected counts, additional generation bound and hit
  probability. All these numerators are integers.

## Across the breadth-first queue

The [saved routes](VOLUME.md#retaining-a-route-inside-each-job)
supply a different question. For each distinct tip with evidence
of at least 64 more rows in a later record, is any of its witnessed
paths hit? Use the actual incoming restrictions and Scaled join.
The [measurement](descendant.cpp) again charges the interval of
every eligible alternative, even those without a saved continuation.

Here are the results for W through **eight** rows, Q = 1,024 per
tip. The cutoff column requires an individually guaranteed path.
The next allows several paths to cover the whole range of offsets
between them.

| Series | Tips tested | Cutoff | Every shift | Fixed shift | Mean |
|---|---:|---:|---:|---:|---:|
| E20 | 18,242 | 17,079 | 17,086 | 17,529 | 17,548.13 |
| O21 | 912 | 844 | 845 | 874 | 875.63 |
| O25 | 1,812 | 1,029 | 1,031 | 1,164 | 1,165.25 |

[All tip results](../search-results/representation/grid_tips.csv)
use `always` for the union covering every shift and `extra` for
the part of that count without an individually guaranteed path.
`selected` counts hit tips, `kept` counts hit routes. Divide the
two mean columns by `step` again. Cohorts match the earlier
[coverage table](VOLUME.md#retaining-a-route-inside-each-job).

### Repeating the restriction after each saved cut

Use exactly the [linked paths](VOLUME.md#following-a-particular-descendant-across-multiple-cuts)
to the final saved band. No job ranking is applied. At each
transition test the first H rows of the **required** path. Leave
the rest of the gap entirely free. E20 has seven transitions, O21
has one. O25 does not have the required separation of its bands.

Suppose each job uses an independent uniform R, common to its own
children. The [analysis](grid_archive.py) works from the final tips
backwards. Group final tips sharing the same 24-row route, carrying
their multiplicity. For the children of one job let Iᵢ(r) indicate
a hit, pᵢ be its mean, and eᵢ, vᵢ and qᵢ be the child's expected
number of accessible final tips, variance and chance of at least
one, conditional on entry. The parent's quantities are

~~~text
e = sum pᵢ eᵢ
v = sum pᵢ vᵢ + variance over r of (sum Iᵢ(r) eᵢ)
q = mean over r of (1 − product of (1−qᵢ) over hit children).
~~~

Conditional on the current offset the child jobs are independent.
The second variance term accounts for siblings sharing an offset.
For each interval between consecutive modular endpoints the set of
hit children is constant. A [sweep](moments.py) takes these sums,
the failure product and the sums of child minima and maxima. Minimize
or maximize the latter sums over offsets. These extremes are
attainable because different child jobs can choose their offsets
independently. They give retrospective bounds, with no cheap way to
choose the maximizing offsets in advance.

The chance for one specified ship path is simply the product of the
inclusion probabilities at its successive jobs. As a cross-check,
summing such products for every final tip, with shared routes counted
by multiplicity, gave the same means for all 450 settings. Direct
path tests also matched the fixed and guaranteed counts.
As a separate check, [direct integration](grid_integral.py)
rebuilds the set of active siblings at each modular interval. It
uses exact integer first and second moments with common denominators
and 96 decimal digits for the product of miss probabilities. Across
all 450 settings the maximum relative discrepancy in the mean,
standard deviation or chance of any hit was below 5 × 10⁻¹⁶ on
the test machine.

| Series | H | Weight | Q | Individually guaranteed | Minimum | Fixed | Mean | Standard deviation | Maximum |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| E20 | 8 | W | 256 | 11 | 11 | 707 | 250,393 | 494,725 | 1,973,694 |
| E20 | 8 | W | 1,024 | 1,306,984 | 1,307,549 | 1,331,150 | 1,599,792 | 277,860 | 1,981,233 |
| E20 | 8 | W | 4,096 | 1,909,841 | 1,909,868 | 1,972,610 | 1,956,604 | 19,649 | 1,984,488 |
| E20 | 8 | W² | 1,024 | 707 | 707 | 1,129,869 | 472,359 | 565,505 | 1,980,359 |
| E20 | 16 | W | 1,024 | 0 | 0 | 0 | 35.40 | 4,268.62 | 1,862,745 |
| O21 | 8 | W | 1,024 | 66,918 | 66,930 | 69,131 | 68,852 | 746 | 72,595 |

[All settings](../search-results/representation/grid_archive.csv)
use `fixed` for the same constant R in every job. The columns
`mean`, `sd` and `chance` use independent offsets per job.
`ref_chance` is the probability of retaining the supplied E20
prefix. It is 100% with W through eight rows and 1,024 points,
41.14% with W² and only **0.00285%** with W through sixteen rows.
In the last case even the chance of *any* accessible final tip is
just 19.45%. Occasional hits on a very large family dominate the
mean. The extrema allow a different offset at each job.

Seven eight-row tests constrain only 56 rows on a route spanning
well over a thousand rows. These results say nothing about reaching
every intervening row with similar restrictions. Indeed, on the
[whole supplied E20 ship](WEIGHTS.md#why-use-short-blocks), 164
of 2,097 eight-row windows fail the length cutoff with W at this
limit. The seven transitions are highly correlated and were
already found by a real search. The reference prefix itself is
only part of the solution.

## Checks and implementation decision

The [small integer tests](grid_check.cpp) exercise intervals and
worker partitions through 64 unit cells, every subset of grids
through 16 cells, 67,328 restart positions and 65,536 synthetic
terminal words including zero lengths and rounding gaps. Wide
quotients were compared with scaled narrow ones in 65,536 cases,
37,380 using the fallback. [Results](../search-results/representation/grid_check.csv)

The [table checks](verify_volume.py) reconcile the cutoff and the
point selection, compare the first level to independent floating
probability sums, check monotonicity and exhaust 18,720 triples of
offsets on small two-stage trees. These test the mathematics and
the offline code. A production controller would also need forced
interruptions during donation, probe caps and durable publication.

I would try a **single** eight-row pass using W on unusually large
jobs, with a [separate limit after row eight](TURNS.md), the
ordinary unscored remainder and fair scheduling.
Measure time to a verified solution, memory held by the remainder,
total options scored and wall time to the same bounded negative
answer. Use the grid only where actually spending the small shares
helps enough to pay for those extra visits. It is safe to stop
using the scores if they become expensive and the job can still be
recovered exactly.
