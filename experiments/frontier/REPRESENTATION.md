# What should a spaceship search remember?

**Implementation follow-up.** The [live experiments](live/README.md)
run the [roadmap](#what-i-would-build-and-what-would-change-my-mind)
on real jobs and complete searches. [Compare the measurements](live/results/explorer.html)
locally. The survey below describes the earlier offline evidence.

**Keep a breadth-first queue of exact jobs. Reconstruct more of each
job when it becomes active. Inside a job, choose a representation for
the next calculation, and discard it when that calculation ends.**
This is the design I would try next. A single compressed object that
both represents all past histories and cheaply exposes every useful
future operation has little support in the data.

Four results led to this recommendation.

1. **Storage has a large, recoverable redundancy.** One offline
   encoding restored 3,533.65 MB of checkpoints byte for byte from
   422.72 MB. A different operation, using the rolling history to
   reconstruct restrictions, excluded 93.69 million stored alternatives
   without adding one under the Standard join on the measured cuts.
2. **Ordering changes the work, even at the minimum literal boundary.**
   At 3c/8 two choices can determine eleven rows in steady state.
   On a real 24-row family the eight-choice order cost over three
   times as many local candidates as the ordinary 24 choices.
   Branch-specific ordering still has a substantial *hindsight*
   advantage. An inexpensive decision rule remains the missing piece.
3. **A good family and a good representative are different predictions.**
   On seven saved breadth layers, priority by a whole family's best
   member protected the known ship at one budget where individual
   priority lost it. At a smaller budget the same grouping lost
   almost all the late population. Leave the lower-priority work
   recoverable.
4. **Counting the hidden rows helps decide where to look first.**
   Two other lists suffice to compute the relative counts of 11-row
   continuations at 3c/8. In one saved job, multiplying the conditional
   shares moved the known ship's next 24 rows from 817,250th in
   lexical order to **41st of 2,993,096 trials**. On the full ship,
   some individual correct rows ranked last even with a longer count.
   Applying a short first pass at seven saved cuts retained the
   known ship's route. The selected families still account for
   almost all of the later probe cost in the two late jobs. Keep
   a separate limit on the length of each family's turn.

[Open the interactive experiments locally](search-results/representation/explorer.html)
to step through the phase changes, price a fixed order, or change the
budget and watch which paths remain accessible. The
[ship panel](search-results/representation/explorer.html#weights)
shows where local counts lose a real ship. The
[saved routes panel](search-results/representation/explorer.html#archive)
shows the effect of repeating a choice across cuts. The
[sibling groups panel](search-results/representation/explorer.html#siblings)
shows how selected trials cluster. All data are embedded.

[Reproduction and file guide](representation/README.md) ·
[Raw tables](search-results/representation/) ·
[Original questions](more.md) · [Related experiments](README.md)

## What the evidence covers

This study reuses archived paths and the supplied ships. It launches
no new spaceship search. Two large branches A and B come from the same
B36/S245 3c/8 even-20 checkpoint. A contains a known ship. B was an
expensive outlier. Each branch supplies 24-row extensions and the
observed results of probing 40 more rows. Call the 24-row trials T
and the subset retained by the probe K. Together the two jobs give
6,499,456 trials, 197,956,672 attempted probe choices, 45,357 confirmed
40-row witnesses and 491 unresolved budget stops. A confirmed probe
can still die later.

Other measurements use [21 saved checkpoints](fragments/README.md#inputs)
across five configurations, including Life 3c/7 and B36/S245 4c/9.
Counts include repeated records where the snapshots overlap. This
evidence is strongest for wide, late branches of one even-20 example.
The original five optimization cases, the small earlier replays and
these five checkpoint series are different samples. No result below
establishes a whole-search speedup.

## The object that must survive

For a prefix h, let A(h) be the set of all finite continuations which
the job still owns and which complete a nonempty, physically valid
ship. Include the assigned start, state of the ending test, any depth
allowance and the still-unsearched interval. A split h → h₁,…,hₖ is
complete if every possible answer through h has a recoverable witness
through at least one child. For existence one can also redirect a job
to another that provably suffices whenever the first could succeed.
Matching all intermediate candidates is unnecessary. A redirect must
still lead to work or an answer. A circular list of promises does not
discharge a job.

The [original rolling formulation](https://arxiv.org/abs/cs/0004003)
gives an immediate sufficient state for the local equations. For a
coprime orthogonal speed k/p, let y[t] be the next flattened row of w
independent bits, with the appropriate symmetry and dead exterior.
The physical test is

~~~text
F(y[t−2p], y[t−p], y[t]) = y[t+k−p].
~~~

If the last 2p rows agree, the same row sequence passes the same
physical tests. Different allowed suffixes or endpoint conditions
can still require separate jobs. A complete, unrestricted search
with only finitely many such flags can treat an earlier equivalent
state as visited independently of depth. A partial exploration of a
range requires a corresponding proof about the range it covered.

There are also [historical searches with other phase organizations](https://ics.uci.edu/~eppstein/ca/search.html)
and [experience combining local and longer lookahead](https://cp4space.hatsya.com/2018/03/11/a-rather-satisfying-winter/).
The measurements here ask how much information is useful **at a
particular operation**. The answer depends on which variables the
rest of the calculation can still observe.

The [original boundary experiment](../../BOUNDARY_RELATIONS.md)
found 1,497 relations among 117,956 observed keys. This justifies
sharing an internal operation. At a cut separating left and right
histories, replacing a union of compatible pairs by the product of
both projections can admit a left side from one witness and a right
side from another. The [four-row counterexample](../../BOUNDARY_SEARCH.md#a-four-row-counterexample-to-local-merging)
shows how this can change even the existence answer. Every proposed
merge needs an explicit account of that joint information.

## What can be forgotten?

| Operation | Finding | Consequence |
|---|---|---|
| Revisit a history | Neither late probe forest repeated even a ten-row suffix, across 131,208,675 frames in two separate comparisons. [Evidence](representation/PROOFS.md) | Exact rolling deduplication remains appropriate on [cyclic problems](../../BOUNDARY_SEARCH.md). Its lookup cost has little chance to pay inside these probes. |
| Reuse a refutation | Even with free lookup, prior proofs with sufficient guards covered 0.94% / 1.09% of the choices. Ignoring list restrictions would hit almost every successful probe. [Guards](representation/PROOFS.md) | Cache only if the test and its guard are substantially cheaper than the operation they avoid. |
| Share a future | No other trial in its family accepts even the first eight rows of any of the 45,357 recorded successful probe words. [Incidences](representation/MOBILITY.md) | Nearby states may help order a search. A witnessed continuation generally has to be checked again. |
| Encode a path | With a known past, transmitting the terminal p−k rows and the least populated remaining phase is optimal for reconstruction by direct evolution alone. [Proof](representation/QUEUE.md) | A 24-row segment at 3c/8 needs seven supplied rows. The rest can be re-created from them. |
| Rebuild restrictions | Fix all the explicit values at the cut p−k rows earlier to the rows now known. Replay those choices with ordinary necessary tests. [Method and proof](representation/REBUILD.md) | This can recover restrictions missed by recomputing just the current phase ring. |
| Recover the whole witness | No tested ship contained a proper nonempty valid subset of its live spacetime sites at the same period and displacement, even with reflection released. [Seven examples](representation/SUPPORT.md) | A repair method must allow new births. Restricting a repair to deleting parts of one support can leave no room to move. |

### The most practical change

For cold checkpoints the [standalone wrapper](representation/QUEUE.md#running-the-offline-archive-tool)
has three verified lossless modes. `incoming` predicts each saved list
using the physical inverse and incoming support. `ring` spends more
work predicting from the full cycle. Both encode exceptions. The
strongest method for a file depends on what fills it.

| Stored data | Original MB | Incoming MB | Ring MB | Incoming then Zstandard 9 MB |
|---|---:|---:|---:|---:|
| Even 20 near h1,874 | 410.18 | 62.59 | 59.02 | 46.80 |
| Odd 25 near h28 | 825.76 | 60.61 | 15.02 | 32.00 |
| All 21 snapshots | 3,533.65 | 422.72 | 306.18 | 304.08 |

On the local machine, unpacking the incoming representation of
odd 25 took 3.31 s in memory. Ring took 46.87 s. The [ordinary
compression controls](representation/QUEUE.md#how-much-can-an-ordinary-compressor-recover)
show why I would test inexpensive generic compression first for
frequent reads. The wrapper is experimental. Restore the original
checkpoint before resuming. It makes no change to the solver format.

There is a separate option when preserving the **answer** is enough.
At the earlier cut the d = p−k explicit unknowns now have known
values. Give them singleton domains together before advancing.
A genuine ship supplies witnesses for all necessary checks at every
step. This reconstructs a usable set of lists from just the current
2p rows. Preserve the old job's ownership, intersecting with its old
restrictions when necessary. Keep the lexical bound, depth, terminal
flags and a way to recover a complete path.

At all 21,470,109 records tested the Standard reconstruction was
contained in the old lists. A [counterexample](representation/REBUILD.md#a-counterexample-to-monotonicity)
shows why one cannot assume later inclusion or generalize this to
other joins. All confirmed probe witnesses survived. With conservative
charges for unknown work, the old probe choice bill fell by only
1.13% / 2.50% **before** reconstruction cost. The chief opportunity
is to make inactive jobs cheap enough to retain, including parents
whose less promising children have been deferred.

## Where should the boundary move?

A change of order is useful when it creates information that will
remain valuable after the next few decisions.

**Geometry.** In the original constraint graph, count every assigned
cell that shares a still-incomplete update with an unknown cell.
Any cut separating the distant past from the distant future needs
at least 2pw such cells. Equality forces equal heights across the
columns of each phase. It still permits different phases to lead
or lag. The [proof](representation/GEOMETRY.md) allows holes. It does
not bound the size of a derived relation, implication or partial sum
standing in for those cells.

**Phase choice.** Keep a count qᵢ of already known targets pending for
each phase. A zero permits the supplied row's output to determine
another row immediately. A positive count ends the chain with an
inverse constraint. At 3c/8 a minimum-width cut admits 63 shapes at
a given depth. There is an optimal periodic schedule of five then six
resolved rows per decision pair, up to rotation. The [general formulas
and certificates](representation/GEOMETRY.md#how-few-independent-row-choices-can-suffice)
cover both a peak cap and a total storage cap. The finite checks
include every coprime orthogonal speed through period nine.

**Cost.** On T, count values that satisfy the local inverse and a
second target when available. Charge them at every distinct observed
partial assignment. An unrecorded branch incurs no subsequent work.
This deliberately separates the geometry from the effects of carrying
stronger moving lists or proving an entire branch impossible.

| Order for 24 rows | A candidates | B candidates |
|---|---:|---:|
| Chronological | 77,923,869 | 108,672,599 |
| One order minimizing these candidates at minimum width, allowing chains | 75,429,163 | 101,731,088 |
| Independent orders in different children, hindsight minimum | 43,809,505 | 59,116,862 |
| Smallest immediate list, single rows | 127,955,031 | 201,736,600 |
| Cautious single-row policy fitted to the other family | 74,515,816 | 105,475,577 |

In A a schedule minimizing decisions with the same storage uses
eight, costing 251,968,536 candidates. The cautious policy's savings
of 4.37% / 2.94% omit the cost of obtaining millions of alternative
counts. At the last five rows, adding the entire earlier ring to
the moving lists and their next direct test removes just 0.09% /
0.32%. [Details and limitations](representation/CUTS.md)

A useful scheduling signal would estimate the **number of surviving
children per unit of work**, and the reduction in cost at a common
later cut. For two commuting decisions let nᵢ and nⱼ be the test
counts and gᵢ and gⱼ the respective numbers of children. If these
costs and counts survive the other decision, doing i first costs
nᵢ + gᵢ nⱼ. Prefer i first when (gᵢ−1)/nᵢ is smaller.
This gives a testable reason a larger list can be preferable. The
g values are precisely what the solver does not know in advance.
A useful selector needs them cheaply enough to beat its own cost.

**Temporary spatial cuts.** One cheap existential question in the
[earlier seam experiment](CONTACTS.md) benefits from a fixed split.
The six overlap bits for three hidden rows fit in one 64-bit word.
Across the archived questions, every label occurs as a sole witness
and every pair of labels has a conflict. No fixed smaller alphabet
is exact for that split. Short refutations transfer to some other
questions. Prefiltering the already available masks with a cheaper
code lost time. [Interval and coding tests](representation/STRIPS.md)
I would continue to allow branch-specific spatial work at expensive
operations, retaining the usual state at the next breadth boundary.
A universal per-node search over boundary shapes needs much stronger
evidence.

## How approximate can we be?

Choose which error the **consumer** of a representation can tolerate.

| Use | Permitted error | How to remain exhaustive |
|---|---|---|
| Prove there is no support | Extra possible paths | Include every original possibility. Discharge only after the superset is empty. |
| Find a quick witness | Omitted paths | Validate an actual complete history. Keep all untried alternatives separately for a negative answer. |
| Order or partition work | Wrong scores or size estimates | Leave the eligibility and stopping conditions unchanged. Give every pending range a fair turn. |
| Restore an old search exactly | None | Use a reversible representation and verify reconstruction. |

**Approximating the set.** In a five-symbol diagram optimizing the
next variable separately at each residual saves about 11% / 9% of
the best fixed-order arc count on T. The [free-order bound and
product approximations](representation/LANGUAGES.md) show why it
matters whether the result will be enumerated or only queried.
Expanding a relaxed product can create tens of millions of words
that never occur in a stream of legal queries.

The [approximate rank experiment](representation/APPROX_RANK.md)
also allows real coefficients, missed paths and extra pairings,
under separate error budgets. For A, T, seven determining rows,
one reduced diagram cuts peak width from 46,874 to 11,599. It still
uses 2,753,580 transitions and drops 1,062 confirmed witnesses.
That removes only 3.42% of the original probe choices. On K, even
a best common order has a cut requiring about 1,353 / 1,654 real
channels at 10% squared error. A rare solution can account for
much less than that error. These limits apply to one fixed reading
order through the chosen coordinates.

**Approximating reachability.** A table of possibly good states can
reject on a miss only after accounting for all real exits. Inserting
a false positive can keep its predecessors alive too. In the
[feedback experiment](representation/REACHABILITY.md) on A, six
hash lanes and 0.3125 bits per visited frame produced 827 extra roots
in static lookup but 2,962,460 at closure. At 0.375 bits the closed
count fell to 9,423. The failed subtree size distribution predicts
the transition surprisingly well. This is a property of the tapes,
with all edges and exits already known. A collision-prone table of
*dead* states would have the dangerous error direction.

**Approximating priority.** An existing bound can disclose a partial
trajectory. Omit its last symbol, which may still be untried. For
up to 24 earlier steps, measure the mean log₂ number of candidate
rows satisfying just the physical update. Among records with 24
disclosed steps the top tenth by this score captured 53.55%, 46.39%
and 44.64% of observed tips with at least 64 more recorded rows in
E20, O21 and O25 respectively. List-size product got 32.71%, 29.64%
and 30.42%. [Controls, censoring and work](representation/APPROX.md)
matter. These are observations of descendants under the old search,
and the period-nine positives are highly concentrated.

At 20% per E20 snapshot, filling gaps with eligible tips, individual
scores kept 1,391,807 late tips accessible and lost the ship. Keeping
entire families 16 rows back, ordered by their best score, kept
1,442,377 and the ship. It reached only 2,322 of the 4,726 distinct
immediate parents, against 2,774 individually. At 10% that same
family rule reached just **714** late tips. A single early ancestor
accounts for 1,983,792 of 1,984,517 final tips. This is a warning
about counting descendants as independent successes.
[Repeated selection and tie bounds](representation/LINEAGE.md)

**Counting what the projection hides.** The usual existential test
can conceal a big difference in the number of ways to satisfy it.
At the first cut of A, five eligible rows have 1,590, 2,576, 3,016,
2,380 and 1,190 supporting tuples of the five explicit rows. Counting
the physical possibilities over eleven rows gives the first choice
83% of the total. The ship takes that choice. The
[derivation and independent check](representation/WEIGHTS.md)
explain how to count just two adjacent factors, including the
multiplicity of the hidden inputs.

Give a parent a fixed integer budget. Divide it among all eligible
children in proportion to these weights W, rounding down. Defer
work below a threshold in its original context. At threshold
1/1,024 of the initial budget, at most 1,024
choices per depth can be attempted in this pass. The first deferred
edge on a path identifies the job that still owns it.

Using W² to concentrate this pass on 24 rows reaches 114 trials in
A, including the ship, 73 confirmed probes and 14 unresolved stops.
In B it reaches 92 trials, 48 confirmations and one stop. But
starting afresh at each position on the supplied ships, it retains
only **353 of 2,081** even-20 windows and **3 of 922** Life 3c/7
odd-29 windows. Using W on eight rows retains 1,933 of 2,097 and
607 of 938 respectively. These are conditional measurements on
overlapping windows. They favor short priority passes with an
exact remainder. They give no license to delete a low-scoring row.

**Choosing which job to open.** The common factor that cancels
when comparing the options inside one job becomes important across
jobs. Recover the total number Z of physical extensions through
eleven rows inside the current lists. Average log₂ Z over the 24
steps already disclosed by a saved bound. On the same depth cohorts
as above the highest tenth catches 58.20%, 53.86% and 50.12% of
the tips with observed descendants. Choosing the most probable
disclosed path instead catches only 2.44%, 2.53% and 5.49%.
A forced path can be very probable in a nearly empty tree.
The [count derivation and repeated tests](representation/VOLUME.md)
also show how a strong ranking on one layer can lose almost all
the later work at a single early cut.

**Spending the small shares.** Place the children's shares side
by side as subintervals of their parent. Try branches containing
any of Q equally spaced points with one common shift. This
[interval policy](representation/GRID.md) retains the same limit
of Q choices per generation depth as the cutoff and includes
everything passing it. Doubling Q preserves the old points. With
W and Q = 1,024, the simple cutoff reaches zero 24-row trials in
both A and B. Every shift of the grid reaches a confirmed 40-row
witness in both jobs. A confirmed witness can still fail later.

Apply this policy inside each saved job at each of seven E20 cuts,
with a fresh independent shift per job. Test only the first few
rows at each transition and leave the rest of each gap unrestricted.
The result is the number of final saved tips whose own routes stay
accessible, out of 1,984,517.

| Rows per cut | Weight | Points | Mean accessible | Chance of retaining the known ship prefix |
|---:|---|---:|---:|---:|
| 8 | W | 1,024 | 1,599,792 | 100% |
| 8 | W² | 1,024 | 472,359 | 41.14% |
| 16 | W | 1,024 | 35.40 | 0.00285% |

The first row tests just 56 positions across a much longer path.
All three rows reuse the same observed tree and depend strongly on
its few common ancestors. The figures measure a proposed scheduling
decision conditional on reaching those jobs. They cannot estimate a
whole search's probability of success.

**A width limit can still leave most of the work.** Use W and
1,024 points for the first eight rows in A and B. On average over
shifts this reaches 29.48% / 20.39% of the distinct eight-row
prefixes of T. Giving those prefixes an unrestricted turn through
row 24 spends **98.15% / 99.64%** of the original probe choices.
The [turn limits and group counts](representation/TURNS.md)
explain why I would separately limit the work a survivor can cause.

Keep the grid active through row 24 instead. With W², 1,024
points and a fixed shift, 172 of the 174 confirmed trials in A
share one eight-row prefix. With 16 rows they separate into many
smaller groups. In the one containing the known ship extension,
that extension is the second confirmation of eleven in lexical
order. It would be lost by keeping only the first. In the original
unfiltered job it was the 7,100th confirmation among 24,454 under
its eight-row prefix.

**Stopping after one hit.** In T, stopping each group at depth 16
after a first confirmed 40-row witness charges only 15.23% / 11.16%
of the old probe choices. None of six orders selects the known ship
itself. On other, smaller replays with one further observed step
the cost shares are 36%, 58% and 56%. Work left for later has to be
paid eventually in an exhaustive negative run unless a different
proof intervenes. [Scheduling and interruption bounds](representation/TRIAGE.md)

## What I would build and what would change my mind

The [live follow-up](live/README.md) implements these four steps.
It reports [time, CPU and peak resident memory](live/results/costs.md)
through a common cut and through complete answers. On 4c/9 odd-23
through W = 120, selective joins and compressed blocks together
reduced elapsed time from 486 to 355 seconds and peak RSS from 332
to 209 MB. The join policy took longer on the adjacent 2c/5 odd-19
positive and bounded negative. The shifted grid broadened early
coverage but reached the known ship later. Its route was the
7,100th confirmation in its eight-row family. The [independent
extension checks](live/EXTENSIONS.md) show why histories surviving
the probe can still be dead ends.
These results support leaving the new policies opt-in.

I would keep the existing [breadth-first controller](../../ADAPTIVE_SEARCH.md#breadth-first-frontier).
Use one chronological publication depth for each round. A worker
may take many irregular steps between cuts. It owns an exact, bounded
job throughout. A different child can make a different choice of
representation.

1. **Cold work.** Store inactive jobs in independently decodable
   blocks. Start with reversible bytes. Compare the cost of encoding,
   reading and restoring against the time and memory already spent on
   partitioning. Test the semantic reconstruction on an inactive
   partition only after its ownership and cursor are explicit. Require
   that interruption before, during and after rebuilding cannot lose
   a range.
2. **Active work.** Keep the moving projected lists and chronological
   fallback. Price an alternative order or transfer only when at least
   some of the required statistics already exist. Charge selector,
   construction and fallback costs. Compare at the same later
   chronological depth, including all failed siblings and every
   temporary. Merely visiting fewer decisions is insufficient.
3. **Existence first.** For exceptionally prolific jobs, try an
   [eight-row pass weighted by hidden completions](representation/WEIGHTS.md#why-use-short-blocks).
   Start with W and compare the cutoff and the shifted grid at
   the same budget. Give each selected prefix a
   [bounded turn](representation/TURNS.md#a-separate-limit-for-the-ordinary-generator)
   and leave a cursor for its siblings even after a hit. Record
   generation work up to each trial and the concentration of hits
   at several prefix lengths. Keep the exact remainder. An
   [ordered list of handled endpoints](representation/GRID.md#finishing-without-a-second-scoring-pass)
   lets the original generator cover it without recomputing scores.
   Charge the cost of scoring even the rows never attempted. Give
   older jobs a fair turn. In a strict breadth-first round, drain
   all owned ranges before advancing the common cut. A bounded
   first pass may run ahead if reported as such. A donated range
   must have exactly one owner after checkpoint and resume.
4. **Certification.** Resolve pending jobs only by a sound contradiction,
   a proof that another job covers the same goal, or a reconstructed
   complete ship checked by direct evolution and displacement. A cap
   or a memory spill leaves unfinished work. For unbounded negative
   search, fair scheduling alone does not prove termination.

The largest uncertainty is the work outside the recorded paths.
The ordering and scheduling experiments explicitly cannot price it.
A future comparison should include one known positive, a bounded
negative and a cyclic instance, stratified by rule and speed, with
peak resident bytes, total CPU and elapsed time to the same answer.
Hold out complete searches, since splitting siblings across training
and test can be nearly equivalent to testing on the training case.

I would stop extending the offline catalogue here. It has tested
literal and derived boundaries, existence and enumeration, exact and
relaxed interfaces, local proofs, ordering, scheduling and storage
on the available evidence. It does not rule out a new invariant of
the rule, a nonlocal proof of failure, or a cheap predictor of which
branches will collapse. The best way to discriminate the remaining
engineering choices is an instrumented comparison that actually
pays for discovering unseen branches. No production change or new
search is part of this survey.
