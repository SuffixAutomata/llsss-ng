# How much error buys a smaller interface?

A numerical approximation can compress one cut dramatically and
still need thousands of channels elsewhere. On the two retained
even-20 path sets the best ordering of seven determining rows has
a worst cut requiring about **1,353 / 1,654** real dimensions even
at 10% squared error. With 1% the estimates are **3,388 / 3,039**.
A second result concerns Boolean approximations. Deleting enough
rare states in one concrete diagram cut its peak width by a factor
of four. The stored transitions fell by only 13%, and some of the
deleted paths had confirmed continuations.

[Per-order bounds](../search-results/representation/bottleneck.csv) ·
[Constructed diagrams](../search-results/representation/thin.csv) ·
[Singular values by cut](../search-results/representation/spectrum.csv) ·
[Best orders by spectral estimate](../search-results/representation/spectrum_orders.csv)

## What is being represented?

Use the [24-row languages](LANGUAGES.md) T (trials), L (physical
paths extending 16 more rows under the initial domains) and K
(retained, including budget stops). Each entry of a binary matrix M
is one if the two groups of coordinates together give a member of
that language. Count errors over **all pairings**. This is the cost
of representing a set for generation. A filter on a promised input
can ignore combinations that the input source never produces.

Write E for the number of ones. Test two kinds of interface.

* With r Boolean labels, the admitted set is a union of r rectangles.
  Each label permits a set of left values and a set of right values.
  Any eligible left and right pairing with a common label is admitted.
  Allow at most D lost ones and F spurious ones. The rectangles can
  overlap. Their arithmetic sum need not equal the binary answer.
* With r real channels the answer is a sum of r outer products,
  with arbitrary signs. Bound the sum of squared entry errors by D.
  For a binary answer this charges one per error. A 10% allowance
  means floor(0.10 E) in **squared** error. A general real answer
  can spread this over many small errors. A threshold or a sample
  would require a separate analysis before inferring membership.

A binary output formed by a disjoint union of rectangles is feasible
in both models. Neither model bounds programs allowed to interleave
both inputs, use multiple independent tests, represent a complement,
or verify a witness by a different computation.

The [compiler](blocks.cpp) uses 117 cuts per population and family.

| `kind` | Meaning of `cut` | Number |
|---|---|---:|
| `time` | First h of the 24 rows against the rest | 23 |
| `space` | First x of the ten independent columns against the rest | 9 |
| `overlap` | Left through x+1 inclusive, right from x inclusive | 7 |
| `word` | Bit mask on the five phase words in order 5, 3, 6, 4, 7 | 15 |
| `basis` | Bit mask on rows 3, 11, 19, 20, 21, 22, 23 | 63 |

Positions are zero-based from the mirror or the first new row.
The last two coordinate systems determine the entire block given
the root, by [direct physical evolution](../FRAGMENTS.md#the-rule-gives-a-principled-set-of-places-to-ask).
Use only the smaller of a mask and its complement by cardinality.
Each cut is checked for injectivity. An overlap includes the equality
of the two repeated columns **in the matrix**. A separate equality
test before a local lookup can reuse labels across different seams.

### One cut versus every cut

A Boolean chain reading a prescribed order with one state at each
boundary of an accepting path decomposes the matrix there into
rectangles, even if it is nondeterministic. A product of real matrices
of the symbols decomposes it into outer products by expanding the
one connecting index. Reshaping the full tensor changes neither the
number of errors nor the sum of squares. Thus every cut earns the
**entire** allowed error in a lower bound. If L(S) bounds the width
after reading subset S, the best conceivable peak under these tests
satisfies

~~~text
b(∅) = 0
b(S) = max(L(S), min over j in S of b(S minus j)).
~~~

Set L(full) to zero. The [dynamic program](bottleneck.py) and the
[independent permutation check](verify.py) agree for all 120 and
5,040 orders respectively. A different cut can be hardest at a
different tolerance. Per-cut approximations optimized independently
need not come from a single consistent chain.

## Measured limits and constructions

All rows below use the seven determining rows, with no false admissions.
Each Boolean range goes from a certified lower bound over all shared
orders to a **constructed** diagram. The last column is the numerical
estimate for the best worst cut on K. The larger T and L matrices
also have analytic real lower bounds in the data.

| Population | Lost allowance | Boolean A | Boolean B | Real estimate A / B |
|---|---:|---:|---:|---:|
| K | 0 | 3,326–3,919 | 2,891–3,541 | |
| K | 1% | 3,020–3,662 | 2,739–3,389 | 3,388 / 3,039 |
| K | 10% | 1,128–2,177 | 1,379–2,420 | 1,353 / 1,654 |
| K | 50% | 70–473 | 110–765 | 131 / 186 |
| T | 0 | 27,539–46,874 | 38,761–72,524 | |
| T | 1% | 13,373–32,715 | 19,604–51,912 | |
| T | 10% | 1,873–11,599 | 2,997–21,600 | |
| T | 50% | 64–2,472 | 141–4,933 | |

For an outer approximation to K that keeps **every** positive and
permits 10% extra, any such Boolean chain still needs at least
1,765 / 1,801 labels somewhere. Allowing as many extras as real
entries lowers the guarantees to 481 / 570. In these cases the
per-cut upper constructions can spend the extra budget. The common
chain upper bound in `bottleneck.csv` always uses zero extras.

Here are some individual cuts in K. For the 10% omitted column the
outputs may miss positives and may add none. For the 10% extra
column this permission is reversed. The numerical column estimates
the ordinary real rank needed for 10% squared error.

| Cut | Exact Boolean | 10% omitted | 10% extra | Numerical |
|---|---:|---:|---:|---:|
| A, first 19 rows | 12,386–12,387 | 9,323–9,324 | 10,170–10,856 | 9,324 |
| A, first five columns | 4,943–5,499 | 2,154–2,638 | 3,061–4,069 | 2,308 |
| A, duplicate columns 3 and 4 | 10,557–11,336 | 7,494–8,273 | 7,825–9,805 | 7,789 |
| A, rows 3, 11, 19 | 411–414 | 37–38 | 152–162 | 38 |
| B, first 19 rows | 4,413 | 2,892 | 3,448–3,653 | 2,892–2,893 |
| B, first five columns | 4,184–4,832 | 2,663–3,311 | 2,755–4,072 | 2,895 |
| B, duplicate columns 3 and 4 | 8,251–8,737 | 6,730–7,216 | 6,730–7,977 | 6,851 |
| B, rows 3, 11, 19 | 826–829 | 175–178 | 445–471 | 177 |

On A the top 128 singular directions account for 97.73% of the
squared mass at the last of its four cuts but only 18.07% after
the first 19 rows. The corresponding numbers on B are 85.43% and
34.79%. The attractive isolated cut does not describe the whole
computation. Using the five phase words gives worst-cut estimates at
10% of 2,465 / 1,665 even with the best shared order.

## Three lower certificates

### Private rectangles

[Graph reductions](blocks.hpp) · [Integer bounds](block_bound.hpp)

Merge equal full neighborhoods independently on each side by literal
equality. The quotient is weighted by the numbers of original row
and column names in each class. Each quotient edge is a complete
rectangle in the original matrix.

Choose a subset of the row classes. Keep only columns with exactly
one neighbor in it. Within the retained submatrix the support is
a disjoint block diagonal, with all off-block entries zero. Write
uᵢ and vᵢ for the two dimensions of block i and wᵢ = uᵢvᵢ. Try both
orientations and three choices of rows. Keep all, peel rows for
which the area of newly private columns exceeds the area lost or
there is no current loss, or reserve a least contested private
witness for each surviving row in turn. In the last method, delete
the other neighbors of that column and protect previously accepted
rows. Each construction supplies a certificate regardless of its
optimality.

With no spurious entries, two blocks cannot share a label. To lose
as many blocks as possible for D misses, delete the smallest ones
first. The same reasoning applies to real rank with D squared error.
The normalized indicators of the different row sets are orthogonal.
Their squared contributions are the wᵢ. Projection onto a dimension-r
subspace can keep at most the sum of the r largest wᵢ. Indeed the
squared projected norms of these unit vectors are at most one apiece
and sum to at most r by expanding in an orthonormal basis. Restricting
to the selected submatrix cannot increase rank or error.

**With false admissions.** Here is a way to avoid charging an extra
entry repeatedly when labels overlap. In each block draw one uniform
entry independently. If admitted, assign that entry one of its
labels. Group the admitted draws by assigned label. When i and j
are in one group both sampled cross-pairs must be admitted. The
expected charge uᵢvⱼ for the directed pair i → j is at most the
number of extras between the corresponding row and column sets.
They are disjoint across ordered pairs. For any bᵢ between zero and
√wᵢ, the total expected sum of bᵢbⱼ over distinct ordered pairs
in the same group is at most F, since

~~~text
2 bᵢ bⱼ ≤ 2 √(wᵢwⱼ) ≤ uᵢ vⱼ + uⱼ vᵢ.
~~~

For a positive c, each group satisfies (c − Σ bᵢ)² ≥ 0. Expand,
sum the groups and take expectations. With pᵢ the admitted fraction
of block i,

~~~text
r c² ≥ Σ pᵢ (2c bᵢ − bᵢ²) − F,      Σ (1−pᵢ) wᵢ ≤ D.
~~~

Use bᵢ = min(c, √wᵢ). The coefficient per unit of missed area is
nonincreasing in wᵢ, so charge losses to the smallest blocks first.
For simplicity ignore the whole partially charged block when F > 0.
Maximize over a small geometric grid of c. Every grid point gives
a valid inequality.

The implementation works in units of 1/8192. It rounds the radical
down before capping and scales the F term by 8192². The coefficient
ordering still holds. For successive positive integer areas w,
floor(8192√w)/w is nonincreasing up through five million since

~~~text
8192 ≥ (w+1)/√w + √(w+1).
~~~

This suffices even after allowing a full unit of rounding at w.
Capping preserves monotonicity of bᵢ/wᵢ, and 2c − bᵢ also decreases.
Only integer comparisons and an integer-corrected square root
determine the recorded lower bounds. With F = 0 use the exact
integer number of whole blocks that can be lost.

As a special case, take the [previous private 16-row futures](../LATE.md#a-lower-bound-independent-of-how-a-history-is-encoded).
On their identity submatrix of size N the optimum is particularly
simple. Keep m = N − D diagonal ones. If m ≥ r > 0 put
a = floor(m/r), b = m − ar. At least

~~~text
r a(a−1) + 2ab
~~~

off-diagonal admissions are necessary. Assign one label to each kept
diagonal, square the resulting group sizes and subtract m. Balancing
the groups minimizes the sum. Full squares on these balanced groups
attain it on this submatrix. For example keeping all 1,185,275
diagonal witnesses at h1,898 with only 1,024 labels entails over
a billion extra pairs. This says nothing about the fraction of
all valid longer futures they represent or whether any reaches blank.

### Real rank from degrees

[Degree bounds](fractional.hpp)

Keep any subset of columns. Use dⱼ for their original degrees.
Let aᵢ be the new row degree and hᵢ = Σ dⱼ over the retained
neighbors of i. For any vector x, Cauchy applied separately in
each column gives

~~~text
‖Mᵀx‖² ≤ Σ hᵢ xᵢ².
~~~

Scale each nonempty row by √min(1,t/hᵢ). This only decreases
squared approximation error and does not increase rank. The scaled
matrix has squared operator norm at most t. An orthogonal projection
onto the columns of any rank-r approximation keeps at most rt
squared mass. Thus at squared error D,

~~~text
r ≥ Σ aᵢ / max(t,hᵢ) − D/t.
~~~

Try degree cutoffs 1, 2, 4, 8, 16, 32, 64, 128, 512, 2,048 and
all, in both orientations. Between consecutive values of h the
bound is affine in 1/t. It is maximized at a threshold where the
accumulated aᵢ in increasing hᵢ first exceeds D, if one exists.
The count `real` uses squared error equal to the sum of both error
allowances. When there is no extra budget it also takes the maximum
with the private-rectangle bound.

### Boolean labels from degrees

Allow weights zᵢⱼ on original ones such that

~~~text
0 ≤ zᵢⱼ ≤ 1/t,       Σⱼ zᵢⱼ dⱼ ≤ 1 at every row i.
~~~

Let d′ⱼ be a column's degree in the answer. Give every kept original
entry credit zᵢⱼ dⱼ/d′ⱼ. A rectangle containing k rows can account
for credit at most one, since d′ⱼ ≥ k in its columns and the sum
of the numerators on any one row is at most one. This remains true
for overlapping rectangles. A missed original entry costs at most
1/t. If a column gains fⱼ entries, the credit lost by its surviving
entries is at most fⱼ/t. To see this, their total original weight
is at most d′ⱼ/t and max(d′ⱼ−dⱼ,0) ≤ fⱼ. Empty columns have no
survivors. Therefore

~~~text
r ≥ Σ zᵢⱼ − (D+F)/t.
~~~

Fill each row in increasing column degree, permitting one fractional
last entry. At a fixed t this maximizes the sum under these restrictions.
Try powers of two and intermediate factors of 1.5, plus E. The
preceding numerical inequality is also valid for Boolean labels
by taking zᵢⱼ = 1/max(t,hᵢ) on the retained columns and zero elsewhere.
The proof for Boolean labels thus does not assume that a Boolean
union has low ordinary rank. Both degree tests round gains down
and penalties up in units of 2⁻⁴⁰. They can be much stronger than
private columns alone. On A, T, seven rows and 10% omissions the
lower bound increases from 31 to 1,873.

## What the constructions actually do

### One matrix

Partition its entries into one rectangle per distinct row neighborhood,
the analogous column partition, or assign each quotient edge to the
endpoint covering more original entries and combine each endpoint's
assigned neighbors. For omissions, drop the smallest rectangles that
fit. For extra admissions, pair rectangles of equal dimensions u by v.
Their combined rows and columns admit at most 2uv new entries. Repeat
with doubled nominal dimensions. Take the cheapest merges first,
respecting that their costs increase along every merge tree. Every
unmerged entry is still covered. The charged counts are upper bounds
even if some crossed entries were present or two new rectangles overlap.
The `upper` column of each individual cut uses the cheapest resulting
cover. With no extra admissions the output is an unambiguous binary sum.

### One diagram for an entire language

The [construction](thin.cpp) picks one central symbol. Read the
preceding symbols deterministically from the left and the following
symbols deterministically from the right. Each state groups prefixes
with **identical sets of completions**, or the analogous suffixes.
A central triple joins a left state, the central value and a right
state. Any left and right histories in these states are interchangeable
for this triple. Replace the left history first, then the right, using
the two definitions of equality. Thus there are no invented combinations.

For an allowance of k states per cut, keep the k classes with the
largest original path counts at each level. A path is lost if it
visits any dropped class. For each subset S let loss(S,k) count the
paths outside its k largest classes. Compute

~~~text
cost(∅) = 0
cost(S) = loss(S,k) + min over j in S of cost(S minus j).
~~~

For every middle symbol and partition of the others into L and R,
minimize cost(L)+cost(R). This is a union bound. Binary search finds
the smallest k passing this test. Use only transitions on the paths
actually retained, so the measured peak can be slightly smaller.
The order in the CSV is left, middle and right in reading order
from left to right. All 48 built diagrams passed the deterministic
checks on both arms. Counting accepted words by dynamic programming
gave exactly the number of distinct retained inputs in each case.

| T, seven rows | Peak states | Transitions | Trials removed | Confirmed lost | Old probe choices under removed trials |
|---|---:|---:|---:|---:|---:|
| A, exact | 46,874 | 3,153,249 | 0 | 0 | 0 |
| A, 1% budget | 32,715 | 3,036,836 | 29,016 | 44 | 278,270 |
| A, 10% | 11,599 | 2,753,580 | 266,835 | 1,062 | 4,087,106 |
| A, 50% | 2,472 | 1,805,823 | 1,192,680 | 5,918 | 21,969,073 |
| B, exact | 72,524 | 3,738,938 | 0 | 0 | 0 |
| B, 1% | 51,912 | 3,593,564 | 34,207 | 39 | 211,584 |
| B, 10% | 21,600 | 3,240,861 | 318,371 | 420 | 2,529,656 |
| B, 50% | 4,933 | 2,111,850 | 1,405,645 | 3,020 | 15,383,744 |

The supplied ship's exact A trial survives **every** one of the
tested diagram reductions. At 10% the seven-row version drops 8.92%
and 9.08% of T, 3.50% and 2.79% of confirmed witnesses, and 3.42%
and 3.22% of recorded choices. Compare that with the much larger
decrease in peak states. A small peak need not mean a small relation
or a large computational saving. Other diagrams optimized for
[transition count](LANGUAGES.md) can even use fewer transitions
without dropping anything.

Constructing these diagrams used the whole input language. They
provide a capacity experiment. The ranking of T never needed later
probe labels. The K diagrams by definition already know which
records are retained. For L the work columns include only entries
also present in T. Nothing here prices constructing the cut classes
while discovering a frontier.

## Independent checks and numerical limits

The [small exhaustive test](block_check.cpp) computes the exact
minimum Boolean rank of every possible output on boxes 2×2, 2×3,
3×3 and 3×4 by adjoining arbitrary rectangles. For each nonempty
input it then considers every output, including the empty set, and
every budget up to all but one lost positive and all available false
positives. Isolated rows and columns can be dropped without affecting
the optimum. In the 3×4 test alone there were 16,773,120 input and
output pairs and 159,744 budget cases. All optima lie within the
intervals. Both ends were tight in 105,570 of them.
[Small-box checks](../search-results/representation/block_check.csv)

The [spectrum test](spectrum.py) rebuilds every retained matrix from
the original paths independently in Python. After folding identical
neighborhoods it checks both vertex counts and the number of quotient
edges. Normalize each class indicator to unit length. In these bases
an occupied block has value √(uv). The remaining orthogonal
directions have zero singular value. Within each connected component
compute the eigenvalues of the smaller Gram matrix. There is no
coupling between components. The largest dense eigensystems had
dimensions 4,471 and 2,172. The sum of eigenvalues was checked against
the original count of ones.

The squared mass captured by rank r is at most the sum of the largest
r eigenvalues. Expand a projection onto the approximating column
space in the Gram eigenbasis and use the same argument as for private
rectangles. Taking the leading eigenspace attains the sum. The
`ppm` columns report captured fractions in millionths. Compute the
rank to meet the target energy shifted down and up by 10⁻⁵ in units
of one entry. There were 23 differing endpoints in 702 estimates and
none in the 12 best-order estimates. This sensitivity test uses
floating point. Only the integer lower bounds carry certificates.

[All T cuts in A](../search-results/representation/A.all.blocks.csv) ·
[All T cuts in B](../search-results/representation/B.all.blocks.csv) ·
[K in A](../search-results/representation/A.kept.blocks.csv) ·
[K in B](../search-results/representation/B.kept.blocks.csv) ·
[L in A](../search-results/representation/A.lag.blocks.csv) ·
[L in B](../search-results/representation/B.lag.blocks.csv)

The `*.weights.csv` tables give private rectangle histograms for
five representative cuts per population. The [light check](verify.py)
recomputes the chosen private inequalities there, checks the degree
arithmetic everywhere and compares the estimates with the applicable
bounds. Regenerating the original witnesses needs the archived paths.

## How I would use this

A numerical approximation could prioritize a candidate generator
while an exact calculation owns the unresolved alternatives. Even
a small global error can erase a single rare accepting path. A
Boolean overestimate can prove emptiness only if every real path is
guaranteed represented. For an underapproximation, keep the removed
paths as disjoint deferred work. In this diagram the **first dropped
state** along a fixed traversal gives an unambiguous owner of each
omitted word. To execute that idea the original, unpruned transitions
must remain recoverable, and the deferred jobs need a fair turn.
Whenever both sides are only estimates, a proposed solution still
requires one consistent physical history and a verified return to
blank.
