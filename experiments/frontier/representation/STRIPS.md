# How local is a failed physical transfer?

The [temporary transfer](../CONTACTS.md) asks whether there is a
b in Q and a y in Y with

~~~text
F(a,b,T) = N        F(c,d,N) = U        F(e,f,U) = y.
~~~

Here the three unknown rows T, N, U each have ten cells. The
left edge reflects between columns −1 and 0. Column 10 is a required
dead output as well as a dead input. These questions occur inside
the small-product test, after earlier filters. A failed question
can remove a pair from a relation and still leave the branch alive.

The sample matches [the earlier timing experiment](../contacts/requests.cpp).
Use 1,024 consecutive trials in every 128th block starting at block
11, zero based. Include queries when restoring the path as well as
inside its 40-row probe. The replay must agree with all saved costs
and outcomes. There are 2,156,523 questions in A and 1,039,443 in
B. Of these 537,468 and 260,591 fail, with 1,146,551 and 547,875
individual (b,y) pairs respectively in those failed questions.

## A physical, finite alphabet

For a fixed b,y represent column j by three four-bit masks.

* The first gives N at j for each sum of the three nearby bits of T.
* The second gives U at j for each sum of the three nearby bits of N.
* The third specifies which sums of U make the required y at j.

Only the local rule, the fixed inputs and the boundary convention
enter this alphabet. Two different histories with the same masks
ask the same local question. The left edge, last live-capable column
and exterior have distinct boundary marks.

A vertical column of T,N,U is a three-bit symbol. A set of pairs
of consecutive columns fits in one word. Given previous pair (l,r),
append any s that satisfies all three masks at r and keep (r,s).
At the mirror initialize with all pairs (r,r). At columns 9 and 10
append a zero. At 10 require the center zero too. This
[transfer](strip.hpp) implements an independent check of the original
tables. It precomputes allowed extensions as a function of three
two-neighbor sum masks, after conditioning on the central symbol.
The implementation checked the recorded answer on every question.
It also checked agreement between the absolute and the split
calculation on all 8,407,649 and 3,999,224 pairs, including pairs
after a successful answer.

## Short certificates

A subinterval can refute a pair if it has no assignment even with
both ends free except for any real boundaries present. For each left
endpoint, scan to the first impossible right endpoint. Adding
constraints cannot restore a solution. To refute a whole question
at the same interval, take the maximum of those first failures across
its pairs, then the shortest interval over left endpoints. A weaker
length requirement permits a different refutation per pair.

| Negative questions provable by | A | B |
|---|---:|---:|
| One column | 5,160 | 1,766 |
| At most four columns, one common interval | 160,841 | 75,645 |
| At most four columns, separate intervals | 162,700 | 76,797 |
| Two independent halves split before 5 | 219,263 | 105,102 |
| Keeping N,U across the middle, forgetting T there | 386,660 | 186,189 |
| Keeping N,U throughout, forgetting T at every step | 36,207 | 15,464 |
| All eleven columns required for a common interval | 7,149 | 3,100 |

The relaxation forgetting T at a step frees both shared bits of T.
The three equations at each column still use common central values.
At the mirror and the dead exterior enforce the physical boundary.
Forgetting all three rows only at the middle agrees exactly with
testing whether one of the two halves is impossible for each pair.
The [width tables](../search-results/representation/A.widths.csv)
give counts by **exact** minimum width. The last column instead
answers a split before the indicated position. In the
[forgetting test](../search-results/representation/A.forget.csv)
the mask bits in order are T, N, U. Position zero means every step.

### Reusing a refutation

Store the shortest refuting mask sequence for each pair of a failed
question, breaking ties toward the mirror. Index by the actual
sequence including boundary marks. To answer another question
negatively, every pair needs some matching sequence anywhere. The
[dictionary](intervals.cpp) verifies equality on every hit, and in
the same family only allows certificates from earlier questions.
A large count of matched pairs alone can overstate the benefit.

| Test | Training material | Negative calls settled | With length ≤ 4 |
|---|---|---:|---:|
| A | Earlier A | 272,712 | 131,301 |
| B | Earlier B | 131,489 | 61,603 |
| A | All B | 69,904 | 69,522 |
| B | All A | 38,748 | 38,430 |

Same-family coverage is about half of the negatives. Across the
two families it falls to 13.0% and 14.9%, just 3.2% and 3.7% of
all questions. Nearly all transferable coverage is available at
length four. A stores 415,776 different sequences overall, 60,196
through four. B stores 200,525 and 29,564. No dictionary cost was
charged. An effective implementation would have to beat one already
cheap operation while extracting symbols and trying many locations.
[Raw counts](../search-results/representation/intervals.csv) use 12
as a sentinel for no hit. Length there is the shortest matching
certificate in the specified dictionary.

## How much of the overlap can be coarsened?

Split immediately before column 5. For each b,y form the set L of
possible assignments on columns 4 and 5 after the left half, and
R after the right half. Reverse the order of the two symbols for
the backward pass. The [implementation](overlap.cpp) checks the
exact condition L ∩ R ≠ ∅. The 64 overlap values are numbered by
T,N,U at column 4 in the low three bits, then T,N,U at column 5.

Two empirical obstructions hold for this particular factorization.

1. Take the union of all intersections for a successful question.
   Every overlap value occurs as the **only** witness of some question.
   The least frequent still has 4,611 such questions in A and 2,223
   in B. Permanently deleting any value would lose real positives.
2. For a failed question draw an edge between i and j whenever they
   occur on opposite sides for one common b,y. Mapping both endpoints
   to one class would produce a false positive. All 2,016 unordered
   pairs occur, at least 2,269 times each in A and 1,066 in B.
   No fixed coarsening of the 64 values gives exact answers throughout
   either sample. This allows codes of whole sets or context-dependent
   codes. There are 624,510 and 651,918 distinct left and right **sets**
   in A. They could be indexed with 20 bits each plus a dictionary and
   a way to compute intersection. Each side realizes every singleton,
   so for arbitrary cross-pairings different sets are distinguishable.

An overestimate maps overlaps to fewer labels and intersects label
sets. An empty result for every pair proves failure. An underestimate
keeps a few exact values. A common retained value for any one pair
proves success. The remaining questions take the exact path.

The [code experiment](codes.cpp) checks all 64 subsets of the literal
bits and all 2,825 distinct linear partitions of six binary variables.
For a linear map with kernel K, a label collision across an edge (i,j)
is equivalent to i XOR j belonging to K. Thus it suffices to store
the set of differences for the question and check intersection with
K. A separate nonlinear hierarchy repeatedly merges the two labels
that lose the fewest still certified calls. The positive anchors are
chosen greedily to cover the most remaining positive calls. Select
codes on one family and evaluate on the other.

| Labels and anchors each | Negative A, literal / merged | Negative B, literal / merged | Positive A / B |
|---:|---:|---:|---:|
| 1 | 40.8% / 40.8% | 40.3% / 40.3% | 11.0% / 9.4% |
| 4 | 51.4% / 50.3% | 51.0% / 50.7% | 29.8% / 28.7% |
| 8 | 60.0% / 58.9% | 59.8% / 58.9% | 45.8% / 45.1% |
| 16 | 71.9% / 71.4% | 71.5% / 71.5% | 66.1% / 65.3% |
| 32 | 82.2% / 82.6% | 82.5% / 82.4% | 85.0% / 84.7% |

A fixed linear code was very close to the best fixed literal subset.
With a separate choice for **each** failed question, 449,841 of
537,468 A questions are provable with at most two linear bits, versus
383,256 with at most two literal bits. Only 360 in A and 190 in B
need six linear bits in this retrospective test. The choice of the
best linear map used the full conflict set, so this is a measure of
description length. It does not supply a cheap selector.

## Does a smaller lookup pay?

[Time the table lookup](query.cpp) with all exact side masks already
built. Each side also has a tag of k positive bits and k coarse bits
for k = 4, 8 or 16, using the best literal subset and positive anchors
from the other family. The two tags cost 2, 4 or 8 bytes per pair,
in addition to 16 bytes for the exact fallback. Try the tags over
the whole question first, or fall back immediately on an ambiguous
pair. Check every answer. Median of five measured passes per method
with one preliminary pass and rotating order on one local CPU thread.
The shuffled test uses a fixed permutation. Encoding is timed separately.

| k = 8, sequential | Exact masks | Whole question first | Immediate fallback | Encoding |
|---|---:|---:|---:|---:|
| A | 18.8 ms | 29.6 ms | 24.5 ms | 23.8 ms |
| B | 9.0 ms | 14.1 ms | 11.6 ms | 11.3 ms |

All tested combinations lost here, including shuffled queries. The
exact question is one word intersection per pair. This comparison
isolates lookup with precomputed sets. It excludes forming the exact
sets and does not time the solver. A larger interface or a fallback
requiring recomputation is a different cost model.

[Codes](../search-results/representation/codes.csv) ·
[Adaptive lower costs](../search-results/representation/adaptive.csv) ·
[Lookup timings](../search-results/representation/query.csv) ·
[A alphabet](../search-results/representation/A.alphabet.csv) ·
[B alphabet](../search-results/representation/B.alphabet.csv) ·
[A conflicts](../search-results/representation/A.conflict.csv) ·
[B conflicts](../search-results/representation/B.conflict.csv)
