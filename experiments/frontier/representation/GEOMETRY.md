# What a boundary can save before considering the rule's values

Two exact results for a deliberately simple model of an orthogonal search.

* A separation by **literal assigned cells** needs at least 2pw of
  them. Equality forces a straight edge across each individual physical
  phase. The phases themselves have considerable freedom to stagger.
* A different search order can make many of the next rows deterministic.
  At 3c/8, from a suitable staggered cut, two successive choices of a
  ten-bit row can settle eleven rows and restore the shape up to rotation,
  with the usual 160 literal bits between choices. This is optimal in
  the model below. The number of *values* to try can be much worse.

[Interactive phase walk](../search-results/representation/explorer.html) ·
[Finite measurements on actual families](CUTS.md) ·
[Checker](geometry.py) ·
[Graph counts](../search-results/representation/geometry.csv) ·
[Optimal periodic schedules](../search-results/representation/schedules.csv)

## Assumptions and coordinates

Use a coprime velocity k/p with 0 < k < p. Each row has w independent
cells. The next flattened row t obeys

~~~text
F(y[t−2p], y[t−p], y[t]) = y[t+k−p].
~~~

F applies the physical rule across a row, with reflection or dead
padding as required. Require the exterior to remain dead. For the
geometric argument take the full three-by-three input neighborhood
and its output as a single constraint. The graph joins every pair of
variables in a constraint. Its edges express what would have to be
remembered if each constraint were tested only when complete. The
argument presumes ordinary adjacent columns, with w actual independent
columns after mirroring. It also works with a dead exterior. It does
not analyze changes in width, a different factorization, or special
rules whose scopes can be reduced.

Index a cell by phase i in 0..p−1, column x and level l, at flattened
row t = i+pl. Set s(i) = (i+k) mod p and δᵢ = 1 if i+k < p, else 0.
The factor at (i,x,l) reads levels l−2, l−1, l of phase i in columns
x−1,x,x+1. It writes level l−δᵢ of phase s(i) at x. Coprimality
makes s one cycle. The arguments using one cycle would need adjustment
for a tiled representation of a noncoprime speed.

## Minimum number of literal cells

Take any set of assigned cells containing the whole sufficiently distant
past and none of the sufficiently distant future. The boundary consists
of assigned cells sharing at least one constraint with an unassigned
cell. This permits arbitrary holes.

In every phase and column the graph contains the edges l ↔ l+2.
Follow these edges separately on the even and odd levels. The last
assigned site on each path is on the boundary. The 2pw paths are
disjoint. **No order can reduce this count.**

For equality each parity must be an initial segment. Any earlier
assigned-to-unknown transition on it supplies an extra boundary site.
The two final levels must differ by one. If the larger were at least
three higher, the preceding site of that parity would see an unknown
neighbor one level up. Thus at equality the assigned levels in each
column form one initial segment with some first unknown aᵢₓ. Two
adjacent columns of a phase cannot have different heights. On the
higher column the third last site would see an unassigned input two
levels up in the lower column, in the same factor. This is a third
boundary cell. Write aᵢ for the common height in phase i.

For a general cut without holes there is an explicit count. Write N(x)
for x and its in-range immediate neighbors. The first incomplete
constraint at center x has level

~~~text
bᵢₓ = min( min over z in N(x) of aᵢ𝓏,  aₛ₍ᵢ₎ₓ + δᵢ ).
~~~

A fixed cell can still matter as an input up to two levels below this
threshold at a nearby center. It can also matter as an output of the
preceding phase u with s(u) = i. The number of retained cells at (i,x)
is therefore

~~~text
max( 2 + aᵢₓ − min over z in N(x) of bᵢ𝓏,  aᵢₓ + δᵤ − bᵤₓ ).
~~~

The extra halo factor cannot extend the input range. All its independent
inputs occur together at the nearest interior center. For equal heights
across each phase put

~~~text
tᵢ = i + p aᵢ                    first unknown row of that phase
qᵢ = δᵢ + aₛ₍ᵢ₎ − aᵢ              tᵢ + k − p = tₛ₍ᵢ₎ − p qᵢ
r  = sum qᵢ = p − k.
~~~

The count at (i,x) simplifies to **2 + max(0, −qᵢ, qᵤ−2)**. Hence
all the minimum cuts are precisely the flat-per-phase cuts with
0 ≤ qᵢ ≤ 2. At a saturated cut, qᵢ ≥ 0, qᵢ counts known outputs still
to be matched using future inputs of phase i. A negative value means
that an output can already be computed and filled in, or can signal
a contradiction. At a saturated cut keep the last max(2,qᵤ) rows of
phase i. Two are needed for its own future inputs. The last qᵤ include
all its outstanding targets. A phase with two pending targets can
already test the existence of a second inverse.

For a cell-at-a-time traversal from a chronological cut the peak is
at least 2pw+2 for w ≥ 3. After two new assignments neither can have
left the boundary. No old site can have left either. Even at an edge
each of the two last sites of each phase sees at least three unknown
sites in the first unknown level through common input factors. Scanning
one chronological row from an edge attains the bound. Only the last
two advanced columns can see an unadvanced column within distance two,
and the outstanding outputs fit. This is a count between cell choices,
before using any algebra of the local rule.

The [explicit graph tests](../search-results/representation/geometry.csv)
cover 425,984 arbitrary masks in four small boxes, 65,536 flat cuts of
three periods at 3c/8, all 8,192 masks of a partial chronological row
in each of its eight phases, and 20,000 additional random masks at
width ten. Among the flat cuts 1,021 achieve 160 cells. Arbitrary
partial rows in the one-row test cost up to eight extra cells.

The lower bound is for holding **all such original variables**. A
partial neighbor sum, a set of admissible inverse rows, a certificate
that a choice no longer matters, or a relation between unassigned
variables changes the representation. In particular it says nothing
against sharing a computation between many boundaries.

## Staggering and forced outputs

Increasing aᵢ consumes one unit of qᵢ and adds one to qᵤ. When qᵢ > 0,
choose a row from the inverse of a known target. When qᵢ = 0, choosing
that row determines the first unknown row of phase s(i). Repeat until
a positive q is reached and check its fixed target. Each of these
moves has one free row, any number of forced outputs and a final check.
One can enumerate it backwards by taking preimages of the target.
With q in physical time order the move transfers a single unit from
a nonempty position to a preceding position through zero or more
empty positions. The distance travelled L counts the resolved rows.
If all units occupy a single phase the unit may go all the way around,
L = p. All shapes and storage limits below apply between moves.
The temporary calculations for a move still need space.

For example at 3c/8 write q in successor order, starting at any phase.

~~~text
00000122    choose at slot 1, end at 5, transfer 5 → 0, length 5
10000022    rotate left one slot to 00000221
00000221    choose at slot 0, end at 5, transfer 5 → 7, length 6
00000122    repeat from the rotated origin
~~~

The count r is conserved. Given the phase index at the origin, q
determines all the height differences. The total number of assigned
rows fixes the additive constant. In fact multiplying the q equations
by i and summing modulo p gives the residue of that total since k is
invertible. The p rotations give all residues because gcd(r,p)=1.
At a given depth away from endpoints the counts of shapes for 3c/8
are 7 with q ≤ 1, **63 with q ≤ 2**, and 99 unrestricted. Six bits
index the middle case if the depth and orientation are available.

A desired periodic shape can be reached and left with bounded setup
cost. At a site with several units send one toward a vacancy, moving
intervening units toward that vacancy first. This reduces clustering
without increasing the peak or the excess above two. Do the same in
reverse to describe the exit. The vectors with at most one unit per
site communicate by moving into empty positions. The undirected graph
is connected by adjacent swaps, and every vertex has equal indegree
and outdegree since a circular binary string has equally many 01 and
10 pairs. Thus the directed graph is strongly connected. Returning to
the original labelled q restores the heights up to a common shift.

## How few independent row choices can suffice?

These bounds apply to the forced-output moves just defined. A
decision counts one supplied row even when its domain is a singleton.
They do not bound a method using inverse implications, deciding a
collection of rows at once, partially solving cyclic equations, or
leaving an intermediate cut unsaturated.

| Storage restriction at 3c/8 | Best long-run rows per decision | Decisions per eight rows |
|---|---:|---:|
| At most one pending target per phase | 3 | 8/3 |
| At most two, 16 literal rows | 11/2 | 16/11 |
| 17 literal rows | 19/3 | 24/19 |
| 18 literal rows | 27/4 | 32/27 |
| 19 literal rows | 8 | 1 |

The following argument also gives a closed form for other coprime
speeds. View the r units as ordered on the circle in the direction
opposite their motion. Units cannot pass one another. Break ties
within a pile by moving its first unit and placing it last at the
destination. Use **D = p−L** for the complementary distance. With
all units at one site the mean L can be p. This covers r ≤ 2 if
two per phase are allowed.

Two facts about a sequence of moves will be useful.

1. If a move is followed by any unit except the next one in cyclic
   order, the two travelled arcs have disjoint interiors. After the
   first move its arc lies in the gap available to the next unit.
   Thus the two D values sum to at least p.
2. In a run of successive units, lift the ordered positions to
   nondecreasing integers x₁,…,xᵣ. Each move removes the first unit
   and appends a new last unit. Extend the sequence by recording the
   appended positions. Move i has Dᵢ = xᵢ₊ᵣ − xᵢ. Every block of r
   consecutive positions in this sequence is a state of the run.

**Peak capacity c.** For 1 ≤ c < r the best mean L is **p − r/c**.
In any c moves a break in cyclic order already costs at least p > r
in total D. Otherwise `x[i+c] − x[i] ≥ 1` for i = 1,…,r by the capacity
limit. Summing gives exactly the sum of D over those c moves on the
left, after cancellation. This is attained by the sequence with c
units at each successive integer. Any r consecutive units span less
than p, so the required move through the empty complementary arc is
legal. For c ≥ r concentrate everything at one site.

**Total storage.** Allow B extra literal rows, so that
Σ max(0,qᵢ−2) ≤ B. If B ≥ r−2 a full turn is possible. Otherwise put

~~~text
N = ceil((r−2−B)/2),    m = 2N + B,    d = r−m  (either 1 or 2).
Best mean L = p − rN/m.
~~~

Here is an upper bound valid for **any m successive moves**. Every
m+1 consecutive units in a state occupy at least N+1 sites, by the
budget. If the moves follow cyclic order, xᵢ₊ₘ − xᵢ ≥ N for i = 1,…,r.
Summing again gives Σ D ≥ rN.

If there are breaks, remove disjoint adjacent pairs at breaks until
the remaining consecutive runs have no internal break. Keep the
original gaps where pairs were removed. With J ≥ 1 removed pairs
there are at most J+1 runs of total length m−2J. Each pair costs at
least p in D. For a run of length t each Dᵢ is at least
`N + x[i+d] − x[i]` by applying the m+1 bound to the last m+1 positions
of the state after that move.

* With d = 2, at most B of the t differences xᵢ₊₂ − xᵢ can be zero.
  Each zero is a unit beyond the first two at its site. The t+2
  positions fit in the initial state. Each run costs at least
  tN + t − B. Summing with the pairs gives at least
  mN + m − B + J(p − 2N − 2 − B) ≥ rN.
* With d = 1 the sum of the differences is the span of t+1 units,
  at least (t−1−B)/2. Adding the pairs gives at least
  mN + (m−1−B)/2 + J(p − 2N − 1 − (1+B)/2) ≥ rN since p ≥ r+1.

For attainment, repeat a block of N occupied sites, two units on each
and the B remaining units distributed among them, for m units total.
Append positions in this repeated sequence. A window of r = m+d
units has at most B excess units. To see this, count the equalities
xᵢ₊₂ = xᵢ in the window. They have period m with B occurrences per
period and the window offers only r−2 ≤ m comparisons. Every move
fits on the circle since the displacement in r positions is at most
r < p. Each m positions advance by N, attaining equality.

The [independent finite calculation](geometry.py) considers every
coprime k/p through p = 9 and 88 combinations of speed and storage.
It checks both directions of access to the chronological shape,
quotients by rotation and maximizes the mean edge length. It verifies
the formulas above for the tested budgets, including c = 1. For
each proposed mean a/b there is a [potential table](../search-results/representation/potentials.csv)
with bL − a ≤ V(q) − V(q′) on every allowed move. Around a cycle
these potential differences cancel. The exhibited cycle attains
equality. Each entry in the schedule is q, start slot and length,
with the canonical rotation taken at each step.

## What this does and does not settle

A row on a long chain can have all 2ʷ values before the last test.
The construction limits how often the solver must supply a row.
It does not make these rows independent, cheap to enumerate or likely
to survive. A solver can try the same shape separately on different
branches. To keep breadth-first semantics, bring every surviving
branch to a common chronological cut before publishing it. Verify
every skipped equation and enforce the lexical, symmetry, termination
and reconstruction conditions there or earlier. See the
[finite tests](CUTS.md) for the price of that freedom.
