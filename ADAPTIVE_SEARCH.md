# Adaptive search for one return

## What the search decides

Start with a fixed-width strip of stable background. Require activity in
the first tile after the initial blank window. A completion returns to a
whole window of blank rows. It represents a finite spaceship in the
specified rule, geometry, width and edge conventions. The periods in a
query are unreduced. For example, a c/4 ship can also answer a 2c/8 query.
The search may return any witness. A different ordering or worker count
can change the one it finds.

The optional `--return-by W` includes **both** blank windows. One W tile
contains `gcd(k,p)` flattened rows for orthogonal motion and twice as
many for diagonal motion. At a tile boundary the blank window has 2p rows
orthogonally and 4p diagonally. Every earlier completion can be padded
through W because the background is stable. A cut can fall inside a tile,
but the requested bound must end on a tile boundary.

For example, these are two distinct questions in Life.

```bash
./rlife llsss --adaptive-returns --threads 16 --rule B3/S23 --left-edge odd \
  --phase-timings --status-output open.json c8-f2b '@bg(9)'
./rlife llsss --adaptive-returns --threads 16 --rule B3/S23 --left-edge odd \
  --return-by 85 --max-memory 7GiB --status-output finite.json 3c7-f2b '@bg(16)'
```

The first run has no length limit. The second has at most 57 flattened
rows between the two 14-row windows. The tests use fresh background
starts with the first-tile activity filter. The [manager](README.md#long-searches)
can pause and resume all three engines. The specialized
[odd HighLife launcher](experiments/adaptive/README.md#running-and-monitoring-from-a-terminal)
uses a separate checkpoint format.

| Status | Meaning |
|---|---|
| `completion` | One verified witness, possibly shorter than the tested bound |
| `bounded` | No completion by W, including every shorter length |
| `exhausted` | No completion of any length for this search |
| `memory_cap`, interrupt, timeout | Incomplete search |

An adaptive slice probe that rules out returns through a particular W
records `no_return_through_w_position`. A stopped join cannot advance
this field. `deepest_prefix` is the furthest one row-search branch got.
It gives no lower bound on a ship's length. A cut height is the size of
the prefix used to make the decision, which may be much less than the
tested W even for coprime velocities.

The row engine defaults to `--partials record`. Each new deepest
contiguous prefix across the workers produces a `#C llsss partial` RLE
on stdout or in `--partial-output FILE`. Different records can come from
different branches. Depth includes the initial blank window. Unknown rows
at the end of an incomplete tile appear blank in the display. Only a
`#C llsss completion` block identifies a verified ship.

Use `--partials none` to keep only completions. Adaptive slices already
do this. A short bounded row search can also finish without exploring
any prefixes when it decides the result by enumerating a single phase.

For an orthogonal strip with right edge `bg`, solver width includes the
two fixed background columns on the right. On the left an odd axis uses
no extra column, an even axis uses a duplicate and background uses two
fixed columns. Thus widths 14 odd, 15 even and 16 background each give
12 independently chosen bits per physical row. An odd or even strip
represents the corresponding reflected pattern.

For orthogonal motion the physical width across all phases is at most
`2b−1` for an odd axis, `2b+1` for a gutter, `2b` for an even axis and `b` for background on
both sides, where `b` is the number of free bits. The last case admits
symmetric patterns too. A smaller width fits by padding at the right.
With `s = gcd(k,p)`, changing the spatial or temporal origin by one
changes the first active **tile** by `p/s` or `k/s`. These integers are
coprime, so the first activity can be placed in the required tile.

## Checkpointing and partitioning

Direct adaptive searches save only when requested. With saving off,
Ctrl+C normally terminates the process immediately and skips final
status output. With `--deepest-output FILE`, rows and frontier stop
at a safe point to flush the latest prefix. A verified completion
always replaces the prefix, regardless of depth or update interval.
Repeat the flag on direct resume. The preliminary `--slices-first`
trial runs without checkpoints. During the main search, `--save pause` writes
unfinished work on interrupt or a soft memory stop. `--checkpoint-seconds N`
also replaces a single snapshot periodically. A safe point may come later
than N seconds. The solver writes a temporary file, checksums the contents
and renames it over the previous snapshot. A completed search can leave
the last periodic snapshot on disk. Use the final status for the outcome.

Resume with `./rlife llsss --load FILE`. Supply only runtime overrides such
as `--threads`, `--max-memory`, `--partial-output` or `--status-output`.
The saved output mode carries over. Add `--partials record` when resuming
a row checkpoint created before record output was available.
Version 8 for rows and slices and version 9 for the breadth-first frontier
pin the engine, rule, geometry, edge conditions, first-tile filter and
original W bound. Versions 4 through 7 remain
readable for ordinary searches.

* **Rows.** Every worker returns the untried siblings at each active depth
  plus the current choice if it has already been taken. Donated choices
  belong to their receiving job. The snapshot includes each prefix, the
  remaining phase domains, conditional pairs, trailing zeros and any
  out-of-order row awaiting its predecessor. Diagonal and glide jobs
  use the same queue with a separate payload tag. Each 64-bit word
  of the prefix holds as many complete row codes as fit. The phase domains
  and chronological prefix suffice to recover parity and the pending
  glide constraint, even at a cut between partners. A timing replay of a branch
  already proved empty can be discarded. Lookup tables, repeated-window
  indexes and timing estimates can be rebuilt. Each resume starts a new
  depth record, including the `deepest_prefix` status field. Taking a
  periodic checkpoint during a run leaves its record intact. Workers can
  resume in a different order. The manager reduces concurrency first,
  then splits the saved queue into disjoint groups. The shared row
  tables must still fit.
* **Frontier.** The snapshot stores independent blocks of compressed
  paths, their surviving row lists, any lower bounds proved by probing,
  and the current goal and lookahead. Several depths may coexist. Each
  block owns a disjoint set of continuations. An interrupted worker
  discards the output of its unfinished block and keeps that input for
  replay. A timer lets in-flight blocks finish. The manager
  splits whole blocks on a memory stop. A loaded mixed queue finishes
  every block short of the saved goal before the next round. Lookup
  tables, local joins and the window cache are rebuilt.
  All `--frontier-*` settings can be changed on resume. Storage and
  pair policy persist. The observation depth, priority pass, its
  parameters and the rebuild request apply to one invocation. The
  manager repeats the scheduling and rebuild options on resume.
* **Slices.** A checkpoint stores the last committed trees and gates, the
  next cuts and the last proven bound. An interrupted sweep or ending join
  leaves the previous frontier available. Only a completed negative join
  can advance the bound. A split assigns disjoint ranges of leaves in one
  slice. Each child applies its range in an ordinary one-row step before
  any new ending probe. Every possible completion crosses a leaf in one
  of those ranges.

The manager keeps a parent until the child results and queue are durable.
Use `--parts N` before `--` to change the maximum fan-out from four.
The progress percentage weights children equally. It need not track
elapsed time. A witness ends the entire search. A negative result requires
all branches to finish, and any merely bounded branch limits the combined
claim to that W. Memory and disk pauses leave the result undecided.

The cap is soft. A single sweep, loading a parent, materializing a child or
writing a snapshot can exceed it. The manager reserves free disk space
equal to the cap by default. Use `--disk-reserve SIZE` to change this, or
`--delete-immediately` to discard retired payloads after each commit.
After an abrupt stop, ensure the old solver has exited before resuming.
The manager uses the newest atomic snapshot of an unfinished branch,
falling back to the parent work item if no snapshot exists.

## Two representations of an ending

### Joining a slice frontier to the blank end

The starting point is the [earlier boundary search](experiments/boundary-relations/ALGORITHMS.md).
At a cut h we have a graph of supported adjacent columns in the old
prefix. We can ask whether g further free rows followed by a blank window
complete any path across that graph. A successful negative join checks
all the way across the width.

Work from right to left. Suppose the next three columns, from left to
right, are A, B, C. An incoming suffix fixes C and carries a set of B
values. Once B is also fixed, the equations centered in B constrain the
bits in A **separately for each physical time phase**. One byte holds
any subset of the eight assignments to three bits. Two bytes can hold
the subsets of the sixteen assignments to four bits. The product of
those subsets can stand for many concrete columns while retaining one
common suffix witness. The cycle over phases enforces the constraints
between successive choices of B. This factorization uses the full
evolution equations, including those at the closing end.

The adaptive join uses four further observations.

1. A prospective next column D on the left must satisfy a phase link
   at every time. While testing A, record which old D values support
   each link. Keep four bits per phase, indexed by up to two history
   bits. Merging more history values into the same index can only admit
   extra possibilities. An old D column incompatible with this mask can
   skip the whole join. A match still needs the exact check.
2. Separately possible D values at different times may come from
   **different columns**. For an old A,B pair that produces many
   messages, walk the old graph one step farther left and gather the
   signatures of the actual D columns. If none satisfies the mask
   simultaneously at every phase, discard the message before storing it.
   The lookup has a work limit. A partial list never rejects anything.
   The next layer uses the observed rejection rate and the number of
   messages tested per lookup to raise or lower the reuse threshold.
3. With four-bit phase domains, or after seeing a very large layer,
   keep the actual D,A,B inputs to the next phase product. Before
   storing a message, try that next join until it emits a single
   continuation. Its absence under **all** old D columns proves that
   the message cannot be used. An interrupted local test keeps the
   message. This can repeat a little work in exchange for a much
   smaller next layer.
4. After a layer, only parents pointed to by surviving children can
   participate in a final path. For each referenced parent, store its
   old leaf, concrete column and index into the already compacted suffix.
   Rewrite all the child pointers. The product and compatibility table
   have done their job. This is safe because the saved suffix works for
   **every** column in the product. The separate shared-suffix algorithm
   retains its immutable records, since an earlier run can still be used
   at a later position.

**Why sharing across positions is compatible with the context test.**
If the full old pair above the cut fits in 64 bits, a shorter suffix with
the same pair and ending message can replace a longer one. Blank columns
pad its right boundary. Its predecessor need not be available at the
position where the suffix first appeared. For a message formed at
position i, collect predecessor columns from the union of positions
1 through i. A true witness using the message at any of these positions
supplies a column in that union. Visit position 1 first and keep its
weaker border condition when the same D occurs again. D can be the
leftmost column there, so a further E cannot be required. At position 0
redo the join from scratch with no D test. Only the earlier completed
layers can supply suffixes to the current layer. This last rule enforces
the width bound.

The first automatic cut ordinarily leaves up to 3p free rows. In the
last block before it, estimate the cost of more prefix rows from peak
resident memory and the growth in supported edges. A large prefix can
move the whole block into the ending. During a steep expansion the
solver can also take a single prefix row and move the rest into the
ending. This adjustment is for orthogonal coprime motion at periods
6 through 8. The optional `--terminal-rows` overrides the first cut.

For an unbounded slice search, probes are optional. A miss does not
delete any old prefix or branch that might return later. The scheduler
counts prefix edges, estimates the cost of another block from their
recent growth and accounts separately for mask rejections, full visits
and generated messages. Cheap probes move closer together and try more
free rows. Expensive or aborted probes move farther apart and try fewer.
A work limit on a bounded join returns to the intact frontier, so the
solver can advance and try again. Only a completed join, an empty
frontier or reaching the requested bound can certify a negative.

With a memory cap the next ordinary probe may come too late. Once peak
RSS has reached 64 MiB and is growing, estimate the next peak by scaling
it by the ratio of successive supported edge counts. If this reaches
70% of the cap, try closing an extra 3p rows now. After a work limit,
decrease the span in half-period steps down to 2p, with tile alignment.
Skip retries already covered by a completed probe. Require fresh
growth of both the edge count and peak RSS before repeating this
precaution. This policy can establish a useful finite bound on a run
that subsequently runs out of memory. It can also spend time on
unnecessary probes. An RSS cap is still checked at discrete points and
can be exceeded.

### Rolling rows with a local cycle of constraints

For narrow orthogonal problems the other representation keeps the last
2p complete rows of a prefix and a small constraint problem on the next
p rows. It searches depth first. Its future is local even on a branch
hundreds of rows deep.

For physical time `0 <= t < p` and `s = gcd(k,p)`, use the row index

    p*y + k*t + floor(t/(p/s)).

This interleaves the s subtiles. Stepping one physical row always adds
p. Stepping one generation adds a positive jump d less than p, including
the translation at the wrap. The residues modulo p form a single time
cycle. The jumps sum to kp. For coprime k,p each jump is k.

At the current cut let `A[j]`, `B[j]`, `X[j]` have offsets j−2p, j−p,
j for `0 <= j < p`. The A and B rows are known. Write `F(a,b,c)` for
the complete physical evolution of the middle row, including the check
that nothing is born outside a background edge. In the following
equations d is the jump for the phase at j.

| Position | Constraint |
|---|---|
| j+d < p | `F(A[j],B[j],X[j]) = B[j+d]` and `F(B[j],X[j],U) = X[j+d]` for some lower row U |
| j+d ≥ p | `F(A[j],B[j],X[j]) = X[j+d-p]` |

Propagate support around the cycle. Every completion supplies values for
all these rows, including U. Consequently a loss of all support proves
failure. Independent existential choices of U may allow false positives.
Those choices become subject to the actual equations as rows are fixed.
When X[0] is committed, only two incident links change. Reuse the other
domains and stop propagating when the change has died out.

**Carrying a small relation through time.** With at most nine free
bits at periods 7 or 8 and more than 2p free rows left, combine the two
changed links. Write x for the committed X[0], Y for the next time
phase, M for the previous phase at j, and Z for the one before M at q.
U, N, Q are the rows below x, M, Z. The diagram shows the relevant
physical rows in each phase, with time increasing down the page.

```text
                B[q]  Z  Q  ...
          A[j]  B[j]  M  N
          B[0]    x   U
                  Y
```

In addition to `F(A[j],B[j],M) = x`, require

    M = F(B[q],Z,Q)     N in out(Z,Q)
    U = F(B[j],M,N)     Y = F(B[0],x,U)

Here `out(a,b)` is the set of values `F(a,b,c)` over all legal c.
When q crosses the cut, omit the two tests on the first line. Keep
the possible N **separately for each M**. After one physical time
jump, these pairs play exactly the role of Z,Q in the new diagram.
For a jump of several flattened rows, the intervening frames carry
references to the original list. A donated job copies every pending
list it needs. Any real completion supplies all four equations, so
induction preserves its pairs. This is a restriction on future support,
never a requirement that a configuration repeat a learned pattern.
When more than 2p but at most 4p rows remain, use the distance to the blank end at each
of the three centers x, M and Q. In particular, Q is a full physical
row below Z. Once at most two full blocks are free,
fall back to the ordinary cycle with fixed zeros at and past the bound.
Open c/7, c/8 and c/9 searches also use these pairs at ten free bits.
On AArch64 with NEON the factored tables extend this to eleven and
twelve bits. A resumed search keeps the stored domain format.

For the larger row alphabets, if every two successive jumps sum to less
than p, a wrapping link always follows a nonwrapping link. Eliminate its
input Y. For fixed X and Z the combined test is

    exists U,Y     F(M,X,U) = Y   and   F(A,B,Y) = Z.

Only p−k lists of row values remain. Two adjacent groups of output cells
share two input bits. Across the two equations this gives just 16 joint
assignments of the two overlaps of U and Y. Intersect the possibilities
for each assignment. At 13 to 16 free bits, one to four middle output
cells connect two outer groups of six outputs each. With one middle
cell the left and right overlaps share one bit of U and one of Y.
One 64-bit word holds the 64 joint assignments to the six distinct
bits.

With two to four middle cells the overlaps are disjoint. Represent
their compatibility by a 16 × 16 bit matrix. A bit in row r, column l
stands for one right assignment r and one left assignment l. With
three or four middle cells there are one or two interior bits each
of U and Y. The interior U occurs in the first equation only, so take
the union over all its values. The interior Y occurs in **both**
equations. Use a separate matrix for each value of these bits.

Precompute the first equation's matrix for M,X and the second
equation's matrix for A,B,Z. The second ignores U, so its 64-bit
pattern repeats four times. Intersect corresponding matrices before
taking their union. Finally intersect with the Cartesian product of
the assignment masks from the outer segments. One nonzero bit
witnesses a common choice for every shared variable. Conversely,
any solution sets its bit in all three masks. This is the same test
as enumerating five-bit strings of Y in the three-cell case. AVX2
tests all 256 positions in parallel. The portable code uses the same
four 64-bit words.

At a background edge the right mask is often empty, so the vector
code checks it first. When Z is committed, enumerate all supported
Y values in order. Intersect the right inverse list with the possible
right outputs at M,X, allowing both values of the extra bit on the
left. With middle cells and several X values, take the union of these
right outputs first. A missing bit rules out every X before expanding
the middle cells. For each surviving bit, still require the same X
and consistent overlaps on both sides before emitting a row.

When the newly introduced list has multiple values and its target
has at most eight, check the link in both directions. A single pass
removes source rows with no possible output and collects the supported
outputs. Only this first source list is sure to be local to the active
frame. Later transfers can share lists with other branches.

**Recovering a shared lower row only on demand.** At 3c/8 a
chronological choice of X[0] changes the following chain of phases.
Numbers in parentheses are offsets in the original cut.

    W(4) → V(7) → Z(2) → M(5) → x(0) → Y(3)
                  Q(10)  N(13)  U(8)

The projected cycle already ensures that some V produces Z and that
some Q produces M. But the row immediately below Z has to be the
**same Q** in both phases. For each proposed M require a common
solution of

    V in out(B[4],W)      Z = F(A[7],B[7],V)
    Q in out(B[7],V)      M = F(B[2],Z,Q).

Reconstruct the list of V separately for each Z. Cache only the lists
requested while trying the children of this prefix. If the product of
the sizes of Z, M and Y is at most 128, also test

    N in out(Z,Q)         U = F(B[5],M,N)      Y = F(B[0],x,U).

These are equations in a real extension, so removing M without a
witness for them preserves any possible completion. The test runs
after the ordinary forward pass, for at most 64 parent values of Z
and 128 surviving M. If the product of the sizes of Z and M is at most
128, also remove each Z left without a partner. Propagate again from
M if its list shrank. This avoids leaving later lists with support
from a removed M. Large products, a skipped test or a discarded cache
can cost extra trials but cannot remove a solution.

The depth-first row solver explicitly selects `LowerJoin::Rows`.
At 3c/8 it skips this test when the Z and M list sizes multiply to
more than sixteen times the size of the next chronological domain.
For other coprime speeds with `2k < p < 3k`, it delays the join until
Z is fixed and tests at most eight M values and 64 (M,Y) pairs.
The projected cycle defaults to `LowerJoin::Standard` for archived
replays. Frontier selects its own policy.

### Changing the order while keeping a local boundary

Consider one block of p rows starting at a multiple of p. At phase i
the first unknown row is at offset r[i], equal to i if that row is
unassigned, or i+p if assigned. Write j for the next time phase and
define

    gap[i] = r[i] + jump[i] − r[j].

For a chronological cut each gap is 0 or p. A zero means that the
equation with bottom input at r[i] has a known target, one row above
r[j]. A gap of p means the target is the unknown at r[j]. The sum of
gaps is kp at every cut, so preserving this condition keeps exactly k
wrapping links. Assigning row i subtracts p from its incoming gap and
adds p to its outgoing gap. This is legal precisely when the incoming
gap is p and the outgoing gap is zero.

Requiring the wrapping links to be isolated keeps the same inexpensive
two-equation projection after every move. Allow longer runs and the
number of orders grows, at the expense of composing more equations
when testing a pair of explicit values. These are the counts from
[enumerating the subsets](experiments/adaptive/cut_orders.py) that
can be reached from the empty block and extended to the complete one.

| Speed | Longest allowed run | Subsets | Legal orders |
|---|---:|---:|---:|
| 2c/7 | 1 | 14 | 21 |
| 2c/7 | 2 | 18 | 33 |
| 3c/7 | 1 | 8 | 1 |
| 3c/7 | 2 | 24 | 124 |
| 3c/8 | 1 | 16 | 34 |
| 3c/8 | 2 | 36 | 414 |

The search needs only **one** legal order per branch. Every completion
assigns a value to whichever variable is chosen. Testing all supported
values of that variable keeps the completion reachable. This argument
also permits changing the order on the basis of observed domain sizes.

For 2c/7 and 3c/8, with isolated wraps, each order can be obtained by
swapping some disjoint adjacent pairs. At a chronological cut choose
X[1] first. The previously implicit row at 1+p−k now has known output
X[1]. Make it explicit and eliminate the new unknown at 1+p. The link
from 1+p−2k goes directly to the newly explicit variable. Its outgoing
link goes through 1+p to 1+k. Next choose X[0], restoring the ordinary
cut two rows farther along. All other equations are unchanged.

The solver considers a swap when X[1] has at most half as many values
as X[0]. At 3c/8 depth-first rows keep chronological order to allow
the shared lower row test. The Standard policy permits a swap when
Z has more than 64 values. Keep the first period, comparisons at
whole period boundaries,
and the last four periods of a bounded search in chronological order.
Never split a pair across a period or begin one when the next two rows
could complete a blank return. The gap lasts for one decision. While it
is open the worker can still donate work from any contiguous ancestor.

### Information from a finite blank end

At a finite bound we can also ask whether the bottom of the strip can
stay blank. If U is the last possibly active row in its phase, the local
equations give

    Y = F(M,X,U)       E = F(X,U,0)       W = F(Y,E,0).

U, E and W must each evolve to zero below them. Some of the three are
already forced zero by their positions. A split segment that needs the
neighbor of an evolved row allows either value there. The resulting
sets can be loose. The check is only a necessary condition.

If one additional row V is possible, require `F(V,0,0) = 0`. Compute
`E = F(X,U,V)` and `D = F(U,V,0)`. Apply the preceding two-row test
one time step later to Y,E,D. Union over the possible V before using
the table. At the end of a short strip these necessary conditions
propagate information from the blank boundary into the prefix before
any complete seed has been chosen.

Finally, the remainder of a **single physical time phase** plus the
known prefix determines the rest of a bounded ending. Choose a cheap
phase and try its possible last few rows. The equation whose bottom
input is at offset r gives an output at r−p+d. Following these descending
paths into the prefix provides inverse constraints on the seeds. One
turn drops p(p−k) rows, so using at most p−k seeds ensures that earlier
layers supply the other two inputs along a path. A complete trial goes
around the time cycle, checks the return to the seed and verifies the
blank end. If the work budget runs out the ordinary row expansion takes
over. With no free rows the check is definitive.

For a fixed W the paths from a possible seed into the prefix depend
only on the remaining distance. Compute them once. At each cut price
the paths using the current domain sizes. For projected rows, this
uses lengths of sorted lists and only builds masks on the chosen path.

**Learning when to close.** With less than one period free, an entire
phase is known. Always use it. For distances from p through 3p−1,
each worker occasionally times an attempt. A deferred attempt saves
zero. When the attempt proves absence, run ordinary expansion on
that same subtree, stopping after 64 choices at most. This estimates
the avoided work under the current policy for smaller distances.
There is only one sample in flight per worker. It cannot donate
branches, and it can stop early only within a subtree already proved
empty. At each distance compare total cost and savings every 16
samples, with a small margin to avoid toggling. Back off the sampling
rate as the estimates mature. Times change search order and work counts.
Every negative still follows from exact tests.

### Diagonal and glide rows

The same DFS now handles diagonal motion (`bg`, `odd`, `gso`, `gse`)
and orthogonal glides (`gso`, `gse`). It requires a background right
edge and `0 < k < p <= 8`. The [width table](README.md#width-and-symmetry)
gives the solver width N. The largest row domain is indexed by at most
12 bits, including the neighbor copied from a glide partner.

| Motion | Left edge | Active bits per stored row | Bits indexing the domain |
|---|---|---|---|
| Orthogonal | `gso` | N−2 | N−1 |
| Orthogonal | `gse` | N−3 | N−2 |
| Diagonal | `bg` | N−4 | N−4 |
| Diagonal | `odd` | N−2 or N−3 | N−2 |
| Diagonal | `gso` | N−2 or N−3 | N−1 |
| Diagonal | `gse` | N−3 | N−2 |

**Order.** Write q = y orthogonally or q = x+y diagonally, and let
a be 1 or 2 respectively. Use the scaled longitudinal coordinate
`w = p*q + a*k*t`. A W tile contains `a*gcd(k,p)` flattened rows.
Set `d = gcd(a*k,p)` and `r = floor(t/(p/d))` for `0 <= t < p`.
Assign each physical row the index

    i = w + rank(t)
    rank(t) = r                                      without glide
    rank(t) = (2*r mod d) + [r >= d/2]              with glide

The d rows at equal w occupy consecutive indices. Diagonally, a tile
can contain two such groups. Adding one to q always adds p to i.
A step in time adds `delta = a*k + rank((t+1) mod p) − rank(t)`,
strictly between zero and ap, including the period wrap. The p slots
modulo p form one time cycle.

On a diagonal, `u = x−y` and q have equal parity. A row therefore uses
every second u and the offset changes each time i advances by p.
A glide pairs t and t+p/2 at the same w. The rank puts them next to
each other. A low bit in each row supplies the neighbor reflected in
from its mate. Require each low bit to equal the corresponding real
bit in the other row. For a glide through cells, on rows containing
the axis also require equality of the axis bits. This gives at most
eight possible boundary assignments, independent of width. It permits
an asymmetric pattern in an individual phase. The mirror is required
after half a period. As elsewhere, a solution can have a subperiod.

For example, the following search finds a diagonal odd glide at
W = 19. Reducing the bound to 18 gives a negative answer.

```sh
./rlife llsss --adaptive-returns=rows --rule B2ce3ai/S1ce2an3a4a \
  --symmetry gso --return-by 19 --partials none --partial-output glide.rle 2c6d-w5hd
```

One orientation has live cells (2,3), (3,2), (4,1) and (4,4) at t = 0.
The cell (3,2) lies on the axis u = 1. After three generations the
map is `(x,y) → (y,x−2)`. Simple translation by (−1,−1) would give
a different set. Applying the glide twice translates by (−2,−2).

**Transfers.** The orthogonal glide uses the ordinary three-row table,
with the low bit acting as an input only. A deterministic link can be
checked by finding preimages of its target rows when that set is
smaller. Diagonal inputs at a center are arranged as follows.

                   A
                 B   B
               C   C   C
                 D   D
                   X

A through X are successive q rows. For fixed A through D, only X[i]
can affect output bit i. Thus the entire row function has the form

    F(A,B,C,D,X) = base XOR (change AND X).

`base` is the result with X dead. A set bit of `change` marks a cell
whose output flips with its last input. The inverse for a fixed output
is empty if a constant bit disagrees. Otherwise the varying bits are
fixed by the desired output, with the other input bits free. The same
calculation gives all possible outputs for unknown X. Exterior births
invalidate a transfer. A small table evaluates three adjacent centers
together for any supported isotropic rule. Through five encoded bits
the solver tabulates the entire function for each parity and A through D.
The two tables together take at most 8 MiB.

For an unknown row X at offset j in the next p rows, put
`r = j + delta`. On a diagonal the first three successive outputs
are at offsets r−2p, r−p and r. The first nonnegative one is the
outgoing time link to another domain Y.

| Range | Known outputs to enforce | Link to Y |
|---|---|---|
| r ≥ 2p | None | `F(A,B,C,D,X)` |
| p ≤ r < 2p | `F(A,B,C,D,X)` | `F(B,C,D,X,U)` for some U |
| r < p | `F(A,B,C,D,X)`, `F(B,C,D,X,U)` | `F(C,D,X,U,V)` for the same U and some V |

Here U and V lie one and two q rows below X. At a finite bound force
X, U or V to zero when its offset falls beyond the free region.
Remove values lacking support on either side of a link and propagate
changes through the phase cycle and glide partners. On advancing the
cut, update the two time links touching the new domain and match the
mate of any just-chosen row. The exact last-input equation always
points behind the cut when the row is chosen. Every completion supplies
all these supports. Giving distinct links independent existential
witnesses can retain extra candidates, but cannot reject a completion.

**Sharing the lower row.** For diagonals with up to eight encoded bits,
strengthen the middle case of the table when U is free. If Y has
offset `l = r−p`, the row Z just below Y has offset r. Their equations
both use U.

    Y = F(B,C,D,X,U)
    Z = F(C,D,X,U,V)

When `l + delta(Y) − p < 0`, an output in the next generation is
already known. Invert its equation to restrict Z for a given Y.
Invert the first equation above to restrict U, then check whether any
of those U values generates an allowed Z in the second equation.
Each actual ship uses the same U in both places. Independent choices
here would keep many more prefixes, especially on narrow open strips.

**Endings.** For a short bounded search, look for a physical phase
with at most 20 independent cells in at most four q rows. Try every
nonempty assignment of the smallest such phase, sharing batches of
4,096 between workers. `phase_trials` counts assignments tried here.
This can settle a search with zero explicit row choices. Closer to
the end of a longer search, try a phase with at most one missing row
if at most 16 candidate assignments remain. Glides use two half-strips
together, counting their common axis only once. Each assignment fixes
the other phases by forward evolution. Check the known prefix, the
blank tail, the return to the seed and first-tile activity. Zero live
cells in an entire phase cannot generate a ship in a stable background.
Larger candidate sets fall back to the ordinary row choices. A final
choice at the bound checks all equations through the full blank window.
The original quotient geometry verifies every returned board.

**Automatic selection.** For these geometries the current heuristic
uses rows on open searches through 6 encoded bits diagonally or 9
orthogonally. Bounded diagonal searches use rows through 4 bits
(5 for odd glides), or through 6 bits when the total flattened
height exceeds 13p. A phase eligible for the initial enumeration
also selects rows on a diagonal. For bounded orthogonal glides the
corresponding limits are 7 bits, or
9 bits with at least 8p total rows or a small initial phase. Slice
controls request slices. These are performance thresholds. Either
engine can be faster on a given rule and bound.

### Why the open row search terminates

In the ordinary orthogonal case with two background edges, compare
the first p rows after the initial window with their horizontal
reflections. At the first difference keep the orientation with the
smaller row value. The Hensel rules supported
here are invariant under reflection, as are both boundary conditions
and the return bound. A tied prefix keeps both orientations. A job
receiving a prefix can make the very same comparison.

For diagonal or glide rows, shifts of time by m*p/d and q by
−m*a*k/d preserve w. On diagonals an odd shift of q needs a change
in the parity of u. Allow it only with two background edges, where
reversing the bits across the full strip maps u to 2N−1−u. These
operations preserve every equation and boundary. Compare complete
groups at equal w through the first ap rows after the initial window.
At least one lexicographically maximal representative survives.

Compare whole 2p-row windows at multiples of p orthogonally and
whole 4p-row windows at multiples of 2p diagonally. Begin after the
prefix used to select orientation. Equal windows at equal phase permit deleting
the intervening segment. All equations crossing the splice see the
same inputs. The shortened path retains the first activity and fits
any upper bound. A shortest witness therefore never needs such a loop.
Hashes only select candidates for a full equality test.

There are finitely many windows at a fixed width and finitely many
branches at each step. Testing even this subsequence of cuts suffices
for termination without a fixed depth limit, assuming sufficient
resources. A worker can donate untried siblings together with the
prefix and their support domains. The receiving worker rebuilds the
ancestor comparisons from that prefix. Exhaustion requires all workers
and all pending branches to finish. Every positive answer from either
representation is converted back to ordinary lattice order and checked
by the solver's geometry and boundary rules before output.

## Breadth-first frontier

`--adaptive-returns=frontier` is an opt-in schedule for orthogonal
searches with `0 < 2k < p <= 9`, a background right edge and 1–20 free
bits per row. It accepts background, odd, gutter or even on the left. It uses the
[projected row cycle](#rolling-rows-with-a-local-cycle-of-constraints)
and the same finite ending and independent completion check as the row
engine. It needs a blank start. Use `--return-by W` to bound the search or
omit it to run until success, exhaustion or an external stop.

| Option | Meaning |
|---|---|
| `--frontier-step N` | Maximum rows per breadth-first round, 1–32. Default 12, or p with `cycle`. The first two rounds advance one row each, and rounds starting inside the first active period advance at most four. |
| `--frontier-until H` | Pause the queue at absolute depth H including the initial 2p blanks. Applies to this invocation only. Enables saving on pause unless `--save none` is explicit. |
| `--frontier-lookahead N` | Survival probe beyond each new prefix. Use `auto` (default) or fix it at 0–64 rows. Zero disables probing. |
| `--frontier-target N` | Soft count of queued prefixes for automatic probing, default 262,144. Omit the fixed lookahead to use it. |
| `--frontier-cache N` | Direct-mapped table of recent windows, default 65,536 slots. Zero disables it. Rounded down to a power of two and reduced for small memory caps. |
| `--frontier-order MODE` | `chronological` takes the earliest row, `projected` (default) permits adjacent swaps with isolated wraps, `irregular` also permits two consecutive wraps. `cycle` can choose a whole period together. The last two modes require coprime speed. |
| `--frontier-pairs MODE` | For `2k < p < 3k` require common lower rows on small domains. `scaled` skips expensive products. `delayed` waits until the shared row is assigned. `selective` chooses between these tests using current list sizes. Zero runs the full test alone. Values 1–128 allow a temporary table for products up to N. At `auto` (default) only 3c/8 uses the test, without carrying a table. |
| `--frontier-storage MODE` | `plain` (default) or `zstd` for independent blocks. Reading or writing compressed queues requires a build with Zstandard support. |
| `--frontier-rebuild MODE` | `off` (default) or `intersect` to replay necessary tests on activation and intersect the results with the owned lists. |
| `--frontier-pass MODE` | `off` (default), `control` for batched FIFO sharing alone, or `cutoff` and `grid` to also try selected eight-row prefixes first. Requires chronological order. |
| `--frontier-points Q` | Power of two from 1 through 65,536. Default 1,024 for both passes. |
| `--frontier-turn C` | Maximum generation and probe choices after reaching a selected eight-row prefix. Default 8,192. |
| `--frontier-min-product N` | Try a pass when the product of explicit list sizes is at least N. Default 32,768. |

The checkpoint remembers the storage format, order and pair policy.
Override them on load to change them. The priority pass, its three
numeric settings and the replay request apply to one invocation.
Repeat those flags with `--load` to retain the same scheduling and
reactivation choices. The manager carries them across its own restarts.
Turning off priority on resume preserves the complete remainder.

Automatic lookahead starts at zero. At a completed cut, increase it by
four rows if the queue exceeds the target, or by eight if it exceeds
four times the target. Decrease it by four when the queue drops below
one eighth of the target. Clamp it to 0–64. With a soft memory cap, the
target is also limited to the number of paths that would fill one sixth
of that cap at the current mean packed size. This reserves space for
concurrent inputs, outputs, worker buffers and allocator overhead. One
unexpectedly wide round can still exceed the cap. On a mixed restart
the pending goal and automatic probe depth stay fixed for that round.

The observation depth `--frontier-until H` shortens the last new step.
It leaves all suffixes eligible and does not restrict the length of
probes or change a finite ending bound. A probe can report a completion
past H. A saved mixed round has to finish at its existing goal, even if
that goal is greater than H. If the shallowest depth is already at or
beyond H, no further step runs. A nonempty queue stopped this way has
status `row_limit` and can be loaded again without the option. The
manager pauses when the first branch reaches the observation depth.
Other disk partitions can still be shallower.

### What moves forward

A queued item represents a concrete prefix through h rows, including the
initial 2p blanks. At the cut there are p−k explicit lists of allowed
whole rows. The k missing rows are existentially quantified in local
transfers. A choice assigns one explicit row. A worker runs depth first
only inside the current band and its bounded probes. All gaps are closed
before either a probe or a queue boundary. The next round starts after
all input blocks have been processed. Each disk partition follows this
rule separately. The first completion wins, including a completion seen
inside a probe. This gives no guarantee of minimum length.

Neighboring items in a block share the equal part of their histories,
even across changes of work assignment. A record stores a prefix length,
replacement suffix, optional proof and the surviving lists. At 10 free
bits a 64-bit word stores six rows or list lengths. At 16–20 bits it
stores three 21-bit entries. In these packed encodings a nonempty list
of length n stores n−1, so a full list fits. Every block
starts with a full path. A block can move to another worker, checkpoint
or disk partition independently. The historical path is used for
reconstruction and cycle detection. After the initial activity and
reflection filters, the physical continuation problem depends on the
last 2p rows and, for unreduced speeds, the phase of the cut.

For 2c/6, 2c/8 and 3c/9 the projected order uses chronological choices.
One W tile contains gcd(k,p) rows. The first tile must contain activity
somewhere. Individual rows in it may be blank. Depth, stride and probes
count individual rows, including when a cut splits a tile. The jump
from slot s to the next time phase is `jump[s]` in the
[row ordering](src/rlife/row_cycle.hpp). At a cut h, the list at
offset j is explicit exactly when `j + jump[(h+j) mod p] < p`. The
output in that case lies before h. The jump map permutes the slots,
so the number of wraps per period is still k. The queue stores the p−k
lists in offset order and can rederive their positions from h alone.
This keeps all phases of the requested period, even if they differ
inside a tile.

At 1–15 free bits, with pair policy `auto`, `scaled`, `delayed`, `selective` or `0`,
at least two workers and at least eight rows to advance, a worker can
pass remaining branches of an expensive prefix to other workers after
65,536 choices. Each transfer
contains a contiguous prefix and any unconsumed proof. Every recipient
works toward the same round goal. This can increase the number of blocks
in a progress report. These transfers are internal to the round and do
not create disk partitions.

### Optional storage and reactivation

With `--frontier-storage zstd`, the worker seals a completed block
after committing its input. It leaves the depth and count visible
and codes the remaining words as one independent Zstandard frame
at level 1. Small blocks, blocks over 64 MiB and blocks with no net
saving stay literal. A worker uses one restoration buffer. The
checkpoint checksum covers the stored bytes. A little-endian build
with the codec can convert back to plain on load, even with
`--frontier-until 1` to suppress search. Plain files retain the
existing format. When moving a plain checkpoint with the new
`selective` pair policy to an older binary, override it with
`--frontier-pairs auto`. Compressed files have a different queue
encoding so older readers reject them. The partitioner can move intact
blocks directly from a single checked snapshot of a frontier file.
When the solver stops at the frontier memory limit, it writes the
checkpoint with two 64 KiB buffers in place of the usual two 8 MiB
buffers. The limit is still soft. Work between polls and the cost of
preserving a resumable queue can take peak RSS above it.

For 2c/5, 3c/7, 3c/8 and 4c/9 with at most 15 free bits, use
`--frontier-rebuild intersect` to reconstruct restrictions on
activation. At a cut h at least 3p, start p−k rows earlier with
singleton lists for the rows already chosen. Replay those choices
using ordinary necessary conditions, then intersect each result
with its saved list. This applies through the maximum incoming
depth, including work split inside a mixed round. A fresh search
has no incoming depth. A full ship supplies a witness to every
replayed equation, even past its end in the blank background.
See the [argument and limitations](experiments/frontier/representation/REBUILD.md).
Short partials may disappear. The saved path, untried ranges,
inclusive bound, finite ending and round goal still govern the job.

### Optional eight-row priority pass

Use the same four speeds and width range as reconstruction and set
`--frontier-order chronological`. The pass only opens jobs at the
round's starting depth h with h ≥ 3p and at least eight rows to the
cut. For a split it prices every remaining candidate, using the
[local count W](experiments/frontier/representation/WEIGHTS.md).
The root has 2⁴⁴ integer units. A child gets the floor of its
proportional share in lexical order. The cutoff selects intervals
of length at least 2⁴⁴/Q. The grid selects intervals containing a
point congruent to `0x9e3779b97f4` modulo 2⁴⁴/Q. These choices
can defer work. They cannot refute a row.

The first eight levels cost at most 8Q choices per admitted job,
plus scoring. Each reached prefix has a separate turn of at most C
choices, ending on its first confirmed probe or when its suffix is
exhausted. A turn interrupted within a probe gives the entire trial
back to the ordinary traversal. The ordinary 8,192-choice probe cap
still queues an unresolved trial. Ordered receipts record finished
prefixes and inclusive sibling cursors. The chronological walk skips
the finished parts and consumes those cursors without a second scoring
pass. A temporary cursor stays local until consumed. Interruption
rolls back the entire in-flight block, including receipts, outputs
and donations. Only a complete solution can end the search early.

With sharing enabled, `control`, `cutoff` and `grid` alternate old
input with FIFO donations and drain donations first during a large
backlog. At 128 queued transfers per worker the pool asks workers to
keep their branches locally until it falls to 64 per worker. Normally
each batch of 32 transfers requires another 65,536 local choices, and
each input block may hold at most 32 times the current output group
size in private subtree transfers.

When another worker is waiting, an expensive record can hand off the
entire untried suffix of a row list at once. The recipient owns only
those first-row values. The sender keeps any pending receipt and
temporary cursor local. This path permits eight times the usual
private limit while closing a record. Once a batch is ready, a
worker can also forward the remaining unopened records in its block
individually (up to 256). Each receives the original path, lists and
bound. It remains eligible for its first priority pass. A block
with a single record cannot forward itself. The pool publishes all
transfers only when the input block commits. All owners reach the
same round goal. The [live comparison](experiments/frontier/live/README.md)
separates early probe hits from complete answers and charges the
chronological remainder. `--phase-timings` reports pricing, retries,
turns, cursors and confirmed probes. `ranges` counts suffix handoffs
and `forwarded` counts unopened records. Both are included in
`donated`. The nanosecond counters sum worker intervals and can
exceed elapsed time.

### Wide rows

Period 9 adds c/9, 2c/9, 3c/9 and 4c/9. The number of free bits is the
physical width for an asymmetric search, half the width rounded up
for a mirror, less one for a gutter. A 16-bit all-live row has value 65,535. For 16–20 free
bits both the working row and the invalid marker use 32 bits. Smaller
problems keep their 16-bit rows. Depth-first projected rows support
the same range. When saving or donating a contiguous job beyond the
initial cut, they can omit lists longer than 1,024 values and rebuild
them from the last 2p rows. They always retain the untried choices.

The two end tables each cover six output columns. At 16 bits the
four-cell middle tables live on the heap. For wider rows the
[middle transfer](src/rlife/wide_middle.hpp) consumes one column per
step. It retains two overlapping bits of each unknown row. This gives
four possible assignments for one equation and sixteen for two coupled
equations. Reading from the right produces inverse lists in numeric
order. This avoids tabulating triples of full-width inputs.

When both lists are large, testing each source against each destination
can dominate the work. For `F(M,X,U) = Y` the wide implementation can
instead compute the union of all images of the allowed X. After l output
columns, retain X from column l−1 on, the first l bits of Y, and the two
crossing bits of U. Each step replaces one X bit by one Y bit. Two paths
with the same retained state allow exactly the same remaining columns.
Combining them cannot mix incompatible choices of X or U. For a second
link apply `F(A,B,Y)` to the resulting Y set. Work space for a sweep
is proportional to the row alphabet, still exponential in the width.
At a fixed parent, several choices of the required output can use
the same image. Cache it on demand until that parent is replaced.
The large masks for finite endings live on the heap.

Another common case is a fixed link on which different children
leave different subsets of the parent's X list. At 16–20 bits a
worker can keep a [support matrix](src/rlife/wide_support.hpp) per
phase. For every target Y, bit i says whether parent value Xᵢ has
support for that Y on the link. Intersect with the mask of surviving
X indices and keep Y if the intersection is nonempty. The two-link
case uses the same joint test as ordinary propagation. A second bit
per pair records whether it has been tested. Stop at the first witness.

This cache includes the fixed rows, direct or projected link, ending
class and both full lists in its key. It checks subset membership and
falls back to ordinary propagation on a mismatch. Above 8,192 parent
pairs, construction waits for repeated queries totaling at least one
full product of domain sizes. Queries below 512 pairs, lists above
8,192 values and products above 12 × 2²⁰ pairs bypass it. A full
12 × 2²⁰ relation uses 3 MiB per phase per worker, plus padding, row lists and allocation
overhead. The cache belongs to a single search and is never required
for a checkpoint or a negative result.

At 16–20 free bits the initial block can be very expensive to expand.
Split the first domain into groups of at most eight values. Each block
stores its own group. All other initial domains are shared and can be
rebuilt from the blank window. This makes even a fresh seed divisible
by the partition manager.

After leaving the initial cut, a 21-bit list length of 2²⁰ marks an
omitted domain. The writer uses it for lists longer than 1,024 rows.
At the round goal, if any domain crosses that threshold, leave all
domains implicit. The same restoration pass can rebuild them together.
Inside a round a donated range still has to remain explicit.
For a cut at h and an omitted explicit list at offset j, let d be
the jump from its slot. Rebuild the sorted list of X satisfying

```text
F(t[h+j−2p], t[h+j−p], X) = t[h+j−p+d].
```

All three known rows are in the saved window. Apply the forced blanks
at a finite end and propagate support around the cycle again. Any real
continuation satisfies the inverse and every support check. Earlier
conditional tests can make the original list smaller, so rebuilding
can repeat work.

On a last chronological choice without probing, the measured cost
of propagating support can be substantial. If the writer is about to
omit a list, keep the two checks incident on the chosen row and defer
the forward pass until the record is expanded. This requires an ordinary
projected extension with no pending gap or pair table and more than 5p
positions left before the forced ending. Such a queue can include
prefixes that will fail immediately on restoration.

The wide search can share work even on a single-row step. With the
pair policy `auto`, `scaled`, `delayed` or `0`, a worker can hand off
disjoint ranges of the first untried list at a contiguous cut. At 20
bits it starts sharing after 256 choices. This threshold doubles for
each bit less, up to 4,096. An unprobed one-row step eligible for
deferred propagation uses 4,096 to amortize the cost of restoring the
parent. This also gives a single worker intermediate points to save.
Each range contains at most 1,024 values and is always stored. Any
proved lower bound is stored separately. These jobs may have identical
physical windows but different allowed next rows. They are never
compared in the window cache until the round has moved past that row.
The first output layer keeps one history per block. Subsequent layers
pack up to eight histories per block.

These changes limit the cost of **one** wide record. The number of
records can still grow very quickly. On an unfamiliar wide rule,
`--frontier-until` with `--frontier-lookahead 0` measures a shallow
layer without launching a deep probe from each prefix.

### Choosing a whole period

At a fixed cut write A and B for the last two periods and X and U for
the next two. For `i < p−k` the equation for Xᵢ has a known target, so
Xᵢ has an explicit domain. For `i ≥ p−k` it determines Xⱼ, with
`j = i+k−p`. The cycle mode retains the p−k variables Xₖ through Xₚ₋₁.
Each of the last k carries the determined value Xⱼ as a label.

* For `k ≤ i < p−k` an edge to Xᵢ₊ₖ requires
  `F(Bᵢ,Xᵢ,Uᵢ) = Xᵢ₊ₖ` for some Uᵢ.
* For `i ≥ p−k` an edge to Xⱼ₊ₖ requires both
  `F(Bᵢ,Xᵢ,Uᵢ) = Uⱼ` and `F(Bⱼ,Xⱼ,Uⱼ) = Xⱼ₊ₖ`.

Since 2k < p, the U variables on different edges are disjoint.
Consequently every closed path gives exactly one X with at least one
supporting U. Each supported X appears once regardless of how many
such U exist. This is exact for these two periods subject to the
incoming lists. Further continuation can fail.

Start in the smallest layer. Propagate a bit per starting value
backwards around the cycle. During traversal take only edges that can
reach that same start. As each edge becomes known it supplies one
explicit U list for the next cut. Test that list against the preceding
one immediately. Losing all support removes every suffix below the
current path. Check the closing link before enqueuing or continuing.
The [implementation](src/rlife/frontier_band.hpp) falls back to single
rows if a layer exceeds 32 candidates, the next cut is too close, or
the first activity, reflection or blank-end checks need chronological
rows. Use a step and probe at least p to exercise this option in both.

### Which work can be dropped

1. At a contiguous cut, assign one explicit row and test all its allowed
   values. Rebuild the newly exposed inverse list and propagate support
   around the cycle while lists shrink. The lists impose necessary
   conditions. They may include values for which the witnesses on adjacent
   links disagree. Every actual completion supplies consistent witnesses
   for all the links, so its next value stays available.
2. With `irregular`, choose among moves that can still reach the next
   contiguous cut. A small subset table enforces the
   [gap conditions](#changing-the-order-while-keeping-a-local-boundary).
   Demand a factor of two reduction in list size before opening a gap.
   Two consecutive wraps require three linked equations. Split the strip
   into two column groups and match two overlap bits in each of three
   unknown rows. The outer groups must agree on all six bits and use the
   same source row. Widths 13–20 use the middle-cell check with explicit
   intermediate values. No gap is opened near a potential blank return,
   during orientation selection or near a finite ending.
3. At 2c/5, 3c/7, 3c/8 and 4c/9 the optional stronger join looks for the
   **same** lower rows supporting successive links. With x at h, let
   Z, M, U and N have offsets p−2k, p−k, p and 2p−k. After k moves Z
   is known and M, U, N have become the new Z, M and Q. A small complete
   table can supply all possible Q for this assignment. Later constraints
   can shrink that set. An oversized or incomplete table is ignored.
   These tables stay local to the worker's stack. With automatic pairs,
   3c/8 at nine or ten free bits also compares the number of (Z,M)
   pairs with four times the next chronological domain size. Skip the
   join above that threshold. Its cost grows with the number of pairs
   and its potential saving grows with the number of next choices.
   `--frontier-pairs scaled` applies this cost comparison at any of
   these four speeds, without carrying tables. It also allows workers
   to split branches. Skipping this optional rejection keeps all the
   ordinary supports. Explicit `--frontier-pairs 0` omits the cost
   comparison and keeps the same absolute size limits.

   With `--frontier-pairs delayed`, wait p−2k chronological choices
   until Z is known. Ordinary expansion has just built the V list and
   reduced M and Y. Reuse all three lists. Relative to Z at offset
   zero, X, V, M and Y lie at 2k−p, p−k, k and 3k−p. For each M,
   enumerate the Q values below Z that can come from V and produce M.
   A [three-link transfer](src/rlife/row_projection.hpp) then checks
   whether a single Q can lead to N below M, U below X, and finally Y.
   Keep every M and every Y with at least one such witness. If Y shrank,
   propagate again starting there. This avoids building lists for Z
   values that are never tried. It also gives up any rejection that
   might have prevented a trial of Z.

   The delayed check runs at a chronological choice with more than 4p
   free rows, at most 128 V values, at most four M values and at most 32
   (M,Y) pairs. The limits control cost. Outside them the ordinary
   support calculation is unchanged. Every complete continuation gives
   a witness at every tested link. The transfer forgets the pairs after
   reducing the two lists, so no additional checkpoint state is needed.

   With `--frontier-pairs selective`, attempt the scaled immediate
   check when its cap and ratio tests pass. Otherwise try the delayed
   check on the earlier relation if it meets the limits above. If
   neither is eligible, keep the ordinary supports. The decision only
   reads sizes already available after forward propagation.
   `--phase-timings` counts all three outcomes.

4. A probe searches for one continuation to the requested horizon.
   Failure of every branch eliminates the prefix. A witness keeps the
   entire prefix alive. A budget of 8,192 choices bounds each probe.
   A budget stop always keeps the prefix. Both a successful probe and
   one that reaches its budget can establish that earlier chronological
   siblings all failed. The stored lower bound is inclusive. At a budget
   stop it can include the first untried row, which must remain available
   on resume. Only assigned rows before the first gap and, if contiguous,
   that untried choice can contribute to the bound. Irregular and whole
   cycle probes omit this optimization. A worker that changes order may
   ignore any unused part of the bound.
5. Compare complete 2p-row windows after the first active period. The
   jump is constant k for coprime velocities. For unreduced velocities
   include h modulo p in the comparison. Equal states have
   identical physical continuation equations, even at different depths.
   The earlier prefix has at least as much height available under a
   finite bound. A valid suffix can be attached to the equal, shallower
   window. Ordering, proved failures and necessary domain filters do not
   exclude such a suffix. The cache inserts only surviving windows at
   chronological round boundaries, where every prior entry is at equal
   or smaller depth.
   Hash collisions, evictions and lock contention only lose opportunities
   to merge. A hit requires equality of every row.
6. Even with the cache off, an unbounded search compares each queued
   window with earlier windows of the same phase on its own path.
   Deleting a loop preserves first activity and gives a shorter witness.
   The finite number of windows and bounded distance between queue cuts
   suffice for termination with unlimited resources. A pause, interrupted
   probe or resource limit supplies no negative result.

### Reading a run

`--phase-progress` reports the completed cut depth, inputs, candidate
prefixes generated before deduplication and probing, and surviving
outputs. `bytes` measures the packed output payload. `rss` is peak
process memory in bytes. Long rounds also print blocks processed.
Blocks can vary greatly in cost. A resumed mixed round reports the
remaining shallow input and the full output, including already saved
deeper blocks.

`--phase-timings` breaks out probe choices, outright probe failures,
budget stops, duplicate windows, conditional table lookups and proved
choices skipped. Probe choices are included in `choices`. A choice is a
row value tried and `kept` counts values passing the local extension.
For whole periods these counters instead include tested edges, including
the closing edge. The cycle counters show construction attempts, layer
overflows, empty relations and paths reaching the final support check.
Changing order can change the work represented by one choice.
Neither count measures the queue length. The frontier counters describe
the current invocation. Cumulative `choices` and `kept` survive a resume.
A parent retains historical counters when splitting. Children start at
zero. Different probes, caches and orders can change the amount of work.

On a pause use `frontier_levels` for the number of paths at each depth.
`frontier_height` is the earliest depth, `frontier_next_height` the
deepest when there are several. `frontier_goal` gives a pending round's
destination and `frontier_count` counts all entries.
`partition_units` counts independent blocks. The generic `height` field
stays at the original blank height until a completion. Each resume
starts a new deepest-prefix record. A manager status line with
`saved_frontier` describes the last completed solver invocation for
the active branch. The solver's checkpoint lines and `--phase-progress`
give more recent depths during a long invocation.

See the [timings and reproduction commands](experiments/frontier/search-results/engine/README.md).

## Measurements

The [case matrix](experiments/adaptive/cases.csv) specifies rule,
displacement, period, left edge, solver width and optional W. The right
edge is background. See the [experiment instructions](experiments/adaptive/README.md)
for reproduction, control builds and differential tests.

Runs used an Intel Core i7-12700 on Linux, GCC 16.2, C++20, `-O3
-DNDEBUG -march=native`. Each timed process ran alone with 16 workers
pinned to logical CPUs 0–15, the two hardware threads on each of eight
performance cores. Timings include startup and table construction. Peak
memory is process high-water RSS. The launcher contributes a floor of
about 28 MiB. Preliminary runs that overlapped other searches are
excluded. [Run metadata](experiments/adaptive/results/runs.json)
records executable digests, affinity and address limits.

### Quick row speed check on this i7-12700

Run one command at a time after `make -j8`. These checks use 16 workers
with the default CPU affinity. Read the first two ten-second reports,
then press Ctrl+C. Both searches use 14 free bits per row.

```sh
./rlife llsss --adaptive-returns --threads 16 --phase-progress --partials none --rule B3/S23 --symmetry odd 3c8-w27
./rlife llsss --adaptive-returns --threads 16 --phase-progress --partials none --rule B36/S23 --symmetry odd 3c7-w27
```

| Search | First 10 s (M choices/s) | Next 10 s (M choices/s) |
|---|---:|---:|
| Life 3c/8 | 25.1 | 28.4 |
| HighLife 3c/7 | 67.2 | 66.8 |

These are short samples from `2f21a78`. Rates vary by subtree and CPU
load. Life at 3c/8 [checks for common lower rows](#requiring-common-lower-rows-at-3c8),
which costs more per choice and can prune much more work. The
[57.2 M choices/s average](#odd-highlife-at-3c7) covers the entire
HighLife search on CPUs 0–15.

### Diagonal and glide measurements

The [lattice matrix](experiments/adaptive/lattice.csv) compares forced
rows, forced slices and automatic selection on 16 cases. These are
[median seconds](experiments/adaptive/results/lattice.csv) over three
runs each, using 16 workers on CPUs 0–15, a 2 GiB soft cap and a
25-second timeout. All 144 runs reached a decision. The engines
agreed on every case. The harness checked every positive by evolving
the emitted phases in physical coordinates.

The examples below use Life except l10, which uses B3578/S24678.
N includes padding. A blank W means the search exhausted at all
lengths. The bounded cases shown ruled out a return through W.

| ID | Motion | Edge | N | W | Rows | Slices | Auto chose |
|---|---|---|---:|---:|---:|---:|---|
| l1 | c/7 diagonal | bg | 7 |  | 0.0058 | 0.5320 | rows |
| l2 | c/8 diagonal | bg | 7 |  | 0.0138 | 4.7922 | rows |
| l3 | c/6 diagonal | odd | 6 |  | 0.0067 | 0.4843 | rows |
| l4 | c/6 diagonal | gse | 7 |  | 0.4140 | 10.6107 | rows |
| l5 | 2c/8 | gso | 7 |  | 0.0103 | 1.8240 | rows |
| l6 | 2c/8 | gse | 8 |  | 0.0375 | 11.0301 | rows |
| l7 | 2c/8 diagonal | gso | 6 | 23 | 0.0213 | 0.9525 | rows |
| l9 | c/5 diagonal | bg | 12 | 27 | 0.0042 | 0.0813 | rows |
| l10 | c/6 diagonal | gse | 7 | 37 | 0.6253 | 0.1304 | slices |
| l11 | c/8 diagonal | gse | 7 | 48 | 2.4689 | 0.1358 | slices |
| l12 | 2c/8 | gse | 10 | 31 | 0.7325 | 0.1537 | slices |
| l16 | c/7 diagonal | bg | 9 | 45 | 0.0271 | 0.3978 | rows |

On l6 the median peak RSS was 30.7 MiB for rows and
303.2 MiB for slices. The launcher imposed a floor of about 31 MiB.
In l7, l9 and l16 the row solver tried 524,287, 65,535 and 1,048,575
nonempty assignments of a single phase respectively. In l10–l12
the slice join benefited from the short distance to the blank end.
Automatic selection chose the faster median engine in all 16 cases.
These workloads informed the thresholds. Other rules and bounds
can have a different crossover.

The remaining four cases found ships. Increasing l7 to W = 24 (l8)
admits a Life solution of period four at the requested 2c/8 diagonal
glide. In l13 and l14, the 2c/6 orthogonal ships require the mirror
at the half-period. The Life glider in l15 satisfies c/4 diagonal
even glide at W = 24.

### Life at 3c/8, with no bound on length

These six [open searches](experiments/adaptive/results/deep.csv)
ran to exhaustion. Each width is a limit on the complete physical
envelope, including all eight phases. The two mirror conditions are
separate questions. Unrestricted means both sides have a dead exterior,
with no symmetry requirement. A smaller width fits in the same strip.
The last column counts rows in the deepest prefix including the initial
16 blanks. It measures where forward support died out in this run.

| ID | Symmetry | Width | Seconds | Peak MiB | Choices | Last prefix |
|---|---|---:|---:|---:|---:|---:|
| d19 | unrestricted | 11 | 19.57 | 58.52 | 1,766,804,117 | 200 |
| d17 | unrestricted | 12 | 242.74 | 105.40 | 19,961,580,720 | 255 |
| d3 | odd | 21 | 136.87 | 63.97 | 12,632,627,373 | 240 |
| d16 | odd | 23 | 1,805.42 | 119.16 | 150,317,260,184 | 318 |
| d12 | even | 22 | 154.08 | 67.22 | 14,595,083,114 | 296 |
| d18 | even | 24 | 1,876.23 | 122.50 | 160,098,649,054 | 310 |

Each entry is one run with chronological projected rows and one-way
support, before testing adjacent swaps. All six runs made **zero**
repeated-window cuts. A repeated state is sufficient for a shortcut,
but the useful work here came from rejecting prefixes that have no
possible continuation before enough rows were chosen to form a loop.
The width-24 worker process returned status 0 with `exhausted` and
recorded its counters. The surrounding shell script reported a parse
error after both results were written because it had been edited
during the batch. Later batches read the complete script at startup.

### Requiring common lower rows at 3c/8

I [repeated four strips](experiments/adaptive/results/strong.csv)
with the shared lower row test, two-way trimming on small targets
and occasional changes of order. Each exhausted again. The multiplier
is the earlier wall time divided by the new time, one run each.

| ID | Seconds | Speedup | Peak MiB | Choices | Reordered | Last prefix |
|---|---:|---:|---:|---:|---:|---:|
| d19 | 10.82 | 1.81× | 71.41 | 172,458,599 | 4,555 | 197 |
| d17 | 127.03 | 1.91× | 138.51 | 1,904,339,603 | 203,529 | 250 |
| d3 | 73.05 | 1.87× | 86.51 | 1,193,189,485 | 100,015 | 236 |
| d12 | 82.85 | 1.86× | 98.62 | 1,327,545,963 | 64,300 | 292 |

At width 12, the number of choices fell by a factor of 10.5. More
work per choice limited the time improvement. The cache of omitted
predecessors also raised peak memory. Reordered counts include
successful first decisions of a swapped pair. They are a small
fraction of the choices here.

### Independent refutations at widths 11 and 12

The [standalone verifier](experiments/adaptive/verify_strip.cpp) uses a
separate physical Life evaluator, no solver code, no reflection pruning
and no elimination of intermediate row domains. It explores a larger
tree and asks whether **any** nontrivial prefix survives to depth 512.
Every finite ship would reach that depth, since a return can be padded
with blanks indefinitely. A survivor would be inconclusive. All branches
died well before the cutoff in both runs.

| Width | Choices | Kept across all levels | Largest level | Last nonempty level | First empty level |
|---|---:|---:|---:|---:|---:|
| [11](experiments/adaptive/profiles/bg11.txt) | 3,327,334,778 | 897,916,528 | 26,028,847 at 44 | 2 at 200 | 201 |
| [12](experiments/adaptive/profiles/bg12.txt) | 39,915,403,208 | 9,725,740,644 | 243,950,786 at 44 | 6 at 255 | 256 |

In particular the deepest surviving levels agree with d19 and d17.
The counts are prefixes, so several can share a final window. The
original standalone runs split after three choices and took 83.67 s
and 1,531.63 s. The last few top-level prefixes occupied much of the
second run. The verifier now also splits large jobs during the search.
With splitting, a repeat at width 11 took 62.72 s and matched every
choice and survivor count at all depths.
[Reproduction instructions](experiments/adaptive/README.md#standalone-all-length-checks)
include how to compare every depth count across schedules.

### Period seven with no length bound

The [HighLife catalogue](https://mail.conwaylife.com/wiki/OCA%3AHighLife)
identifies c/7 and 3c/7 as speeds missing from its list of elementary
ships. I used that as a reason to try the two searches in B36/S23.
Each [run](experiments/adaptive/results/deep.csv) exhausted with zero
loop cuts. The Life cases test the same transfer code under a different
birth rule. The last prefix includes 14 initial blank rows.

| ID | Rule | Speed | Symmetry | Width | Seconds | Peak MiB | Choices | Last prefix |
|---|---|---|---|---:|---:|---:|---:|---:|
| d42 | B36/S23 | c/7 | unrestricted | 8 | 6.77 | 29.29 | 339,207,561 | 237 |
| d43 | B36/S23 | c/7 | unrestricted | 9 | 253.04 | 57.48 | 9,387,817,003 | 305 |
| d34 | B36/S23 | 3c/7 | unrestricted | 12 | 6.20 | 90.18 | 511,695,227 | 172 |
| d35 | B36/S23 | 3c/7 | unrestricted | 13 | 76.05 | 96.24 | 4,669,832,406 | 298 |
| d38 | B36/S23 | 3c/7 | odd | 23 | 51.52 | 98.68 | 4,287,627,008 | 328 |
| d39 | B36/S23 | 3c/7 | even | 24 | 52.00 | 99.16 | 4,422,022,943 | 280 |
| d11 | B3/S23 | 3c/7 | unrestricted | 13 | 21.87 | 96.00 | 1,263,853,794 | 214 |
| d28 | B3/S23 | 3c/7 | unrestricted | 14 | 189.32 | 107.27 | 8,888,762,473 | 229 |

The c/7 runs carry the extra conditional lower rows. The 3c/7 runs
keep four explicit lists, apply two-way support on the first link to
small targets and use chronological order. Each timing is one run.
At c/7 the extra bit from 8 to 9 increased the number of choices by
27.7×. The absence results are specific to the tested strips.

The [standalone HighLife check](experiments/adaptive/profiles/high1c7_bg8.txt)
at c/7 width 8 took 27.75 s and tried 4,642,918,306 choices. Its
largest level held 65,191,117 prefixes at depth 35. Six prefixes
survived to depth 243 and none to 244. The main solver's extra
lower-row constraints stopped it six rows earlier, giving the same
answer. The separate enumerator also tries both mirror orientations.
At [3c/7 width 12](experiments/adaptive/profiles/high3c7_bg12.txt)
the standalone run took 69.26 s. Of 1,175,768,196 choices, 347,863,849
survived one step. The largest level had 13,678,512 prefixes at depth
40, and the last 22 prefixes at depth 172 had no successor. This
agrees with the last surviving level of d34.

### Odd HighLife at 3c/7

The [width-27 run](experiments/adaptive/profiles/high3c7_odd27.jsonl)
**exhausted the strip at all lengths**. It covered all 190 supported
first rows in 32 disjoint parts on the same 16 workers, one part at a
time. The initial 14 blank rows and first nonzero row fix the origin.
With displacement 3 and period 7 the phase and spatial origins can
place any first activity there. Only the next choice list is partitioned.
Taking the union therefore covers every possible completion. No loop
test fired and the run had no depth cutoff.

| Physical width | Solver width | Choices | Survived one step | Longest prefix | Seconds | Peak MiB |
|---:|---:|---:|---:|---:|---:|---:|
| [21](experiments/adaptive/profiles/high3c7_odd21.jsonl) | 13 | 526,227,284 | 211,660,792 | 241 | 5.86 | 54.13 |
| 23 | 14 | 4,287,627,008 | 1,572,731,204 | 328 | 51.52 | 98.68 |
| 25 | 15 | 34,682,169,899 | 11,529,616,862 | 450 | 554.74 | 112.68 |
| 27 | 16 | 317,611,421,399 | 95,763,210,274 | 488 | 5,551.29 | 127.42 |

All four searches exhausted without a return. Widths 21 and 27 sum
the wall times of every completed part including startup, and use
the largest single peak RSS. An earlier interrupted attempt at 27
is excluded. Widths 23 and 25 are single-process runs from before
the arithmetic changes. Width 27 used the faster middle matrices
and the single-X filter. The multiple-X filter came later.
The four-part width-21 search matched the single-process choice
count, survivor count and depth exactly.

At width 27 the search averaged **57.21 million choices/s** and
rejected 69.85% of them immediately. The number of choices increased
by factors of 8.15, 8.09 and 9.16 with each additional independent bit.
The median part took 4.92 seconds, while the slowest took 1,229 seconds.
The [launcher](experiments/adaptive/README.md#running-and-monitoring-from-a-terminal)
therefore saves work within a part, including the active branches of
each worker. It records each prefix and the first member of its untried
suffix. Width 29 has no completed measurement here.

**Filtering the inverse earlier.** In a separate test I replayed
64 deterministic searches starting at offsets in the width-27 root
list. Each stopped at 5.2 million choices or the end of its list.
The median of three runs went from 57.23 to 60.42 million choices/s
when I enabled the multiple-X filter. Both versions tried 266,082,814
choices, retained 51,561,565 and matched each decision checksum.
The per-search cap gives less weight to the large subtrees that
dominate the exhaustive run.

**Timing complete parts.** I reran six disjoint parts of width 27
with the final launcher binary and an arithmetic control. The
control uses the earlier scalar join and omits the right-side
shortcuts. It uses the same search, table layout and work sharing.
I chose parts 1, 30, 17, 6, 8 and 28 (zero-based) for short runtimes.
I alternated which build ran first and reversed the order of the
parts for the second pass. Every pass matched the archived counts
and maximum depth of each part. Each build tried 2,497,372,769
choices and kept 786,608,325 per pass.

| [Build](experiments/adaptive/profiles/high3c7_odd27_transfer.csv) | First pass (s) | Reversed (s) | Million choices/s |
|---|---:|---:|---:|
| Earlier arithmetic | 50.128 | 50.113 | 49.83 |
| Final launcher | 43.743 | 43.775 | 57.07 |

This is **14.5% more throughput** or 12.7% less time on the subset.
The six parts took 44.193 s during the complete width-27 run, which
already included most of the arithmetic changes. The final build's
43.759 s average improves on that observation by about 1%. This
smaller comparison includes changes to the launcher and normal
timing variation. Each part here finished before the first scheduled
checkpoint. No whole-run speedup is inferred from these samples.

I tested pauses against the uninterrupted search. At width 23 the
launcher saved 401 branches inside its first part, restarted and
matched all 4,287,627,008 choices, the survivor count and maximum
depth of d38. At width 27 a one-second checkpoint interval forced
11 restarts in part 1 (zero-based). The run matched all 661,483,382
choices. To exercise a deeper restart, I also took the first 250
rows of the longest recorded prefix and searched from its next
choice onward. The interrupted and continuous searches both tried
256,226,013 choices, kept 75,530,365 and reached 488 rows.

The [width-27 partial](experiments/adaptive/profiles/high3c7_odd27.rle)
has phase heights 70, 70, 69, 70, 69, 70 and 70. The solver's montage
height is the largest of these. The [width-21 partial](experiments/adaptive/profiles/high3c7_odd21.rle)
has 34 full groups of seven plus three rows, so its montage height is
35. A reported height of 70 is consistent with 488 rows and does
not determine the precise cut. The audit checks every equation
whose three inputs are present, including births outside the strip.
Unknown cells at the cut prevent treating either partial as a ship.

### Unbounded Life comparisons

These are [three trials per mode](experiments/adaptive/results/open.csv),
alternating which solver goes first. The reference is `aef9f05` with
`--boundary-rows 3 --boundary-gap 3`. The new policy selected rolling
rows in all eight cases. Times and peak RSS are medians. Widths below
are physical envelope limits. The period-eight speed 2c/8 includes c/4.

| ID | Speed | Symmetry | Width | Reference s | Adaptive s | Speedup | Reference MiB | Adaptive MiB |
|---|---|---|---:|---:|---:|---:|---:|---:|
| o1 | c/8 | odd | 11 | 71.85 | 0.1312 | 547.7× | 1,722 | 28 |
| o2 | 3c/8 | odd | 17 | 22.08 | 0.5097 | 43.3× | 721 | 36 |
| o3 | 2c/7 | odd | 15 | 41.45 | 0.8708 | 47.6× | 1,038 | 28 |
| o4 | c/7 | odd | 13 | 114.26 | 0.6962 | 164.1× | 1,493 | 28 |
| o5 | c/8 | even | 12 | 53.77 | 0.1164 | 461.8× | 2,201 | 28 |
| o6 | 2c/8 | even | 14 | 88.42 | 0.4335 | 204.0× | 2,441 | 28 |
| o7 | 3c/8 | odd | 19 | 134.32 | 15.8631 | 8.5× | 3,102 | 28 |
| o8 | c/8 | odd | 13 | memory cap | 3.8858 | — | 11,773 | 28 |

Both programs exhausted o1–o7. The new search also exhausted o8. At
o8 the reference reached its 7 GiB soft cap during a block and stopped
at W=47 in every trial. The high-water mark shows how far a single
block could overshoot. The reference gave no decision on this case.

### What to remember between phases

The [controlled runs](experiments/adaptive/results/support.csv) hold the
row order, output handling and task splitting fixed. `ring` checks
ordinary forward support. `one_step` also joins the two changed links
and asks for a predecessor of N. `rows` additionally saves the
conditional pairs until the next time step. All 72 runs exhausted.
The entries are millions of candidate row choices, followed by median
wall seconds in parentheses.

| ID | Ordinary cycle | Local join | Retained pairs |
|---|---:|---:|---:|
| o1 | 78.36 (0.376) | 16.01 (0.174) | 9.83 (0.130) |
| o2 | 96.16 (0.967) | 26.14 (0.619) | 19.65 (0.507) |
| o3 | 170.91 (1.355) | 55.07 (1.139) | 42.20 (0.870) |
| o4 | 299.35 (1.868) | 66.31 (1.000) | 43.03 (0.690) |
| o5 | 65.18 (0.324) | 13.63 (0.150) | 8.64 (0.118) |
| o6 | 138.93 (0.919) | 36.64 (0.540) | 26.54 (0.433) |
| o7 | 1,068.30 (15.814) | 1,068.30 (15.834) | 1,068.30 (15.841) |
| o8 | 2,699.36 (15.101) | 457.15 (6.242) | 267.69 (3.882) |

The gain at o8 is 10.1× in choices and 3.9× in time. The stronger test
costs more per choice. The o7 control has ten free bits, so all three
builds use exactly the same projected cycle. Its work counts agree
down to the last choice.

### Scheduling an exact ending

In the [closing comparison](experiments/adaptive/results/closing.csv)
all three methods have the position-dependent row tables. The control
`at_zero` lets the DFS choose every free row. The control `always`
attempts to close at every eligible cut with the same 96-unit budget.
The third column of times uses sampled replay. Each entry is a median
of three bounded negative decisions in seconds.

| ID | Speed | W | At zero | Always | Adaptive |
|---|---|---:|---:|---:|---:|
| b1 | 2c/7 | 51 | 1.155 | 1.118 | 0.983 |
| b2 | 2c/7 | 50 | 0.095 | 0.076 | 0.077 |
| b3 | 3c/7 | 71 | 0.809 | 1.523 | 0.812 |
| b4 | c/8 | 65 | 1.160 | 1.232 | 1.195 |
| b5 | c/7 | 85 | 0.320 | 0.351 | 0.323 |
| b6 | 3c/8 | 63 | 0.794 | 1.254 | 0.822 |
| q1 | 2c/7 | 72 | 1.520 | 1.668 | 1.522 |
| q14 | 3c/8 | 85 | 0.448 | 0.514 | 0.451 |

A smaller tree can still take longer. At b3 eager closing cut choices
from 39.32 million to 33.61 million, yet took 88% longer. The adaptive
workers skipped 3.79 million optional attempts there. At b1 they saved
about 15% in time compared with waiting for zero. They lost about 3.5%
on b6. The evidence here favors a conservative policy. Most of the
speedup over the original reference in the open tests comes from
changing what is propagated, since those searches have no closing
distance at all.
