# What a boundary must remember

This is the correctness argument for the [boundary search experiments](../../BOUNDARY_SEARCH.md). The [original proposal](../../BOUNDARY_RELATIONS.md) describes the motivating four-row relation.

## The query and the cuts

Let `h` count assigned flattened rows, `T` be the number of subtiles per W tile, and `S` be the short lookback. `S = 2p` for orthogonal motion and `S = 4p` for diagonal motion. At phase `j` the code can consult `S + j` rows. A cut at a complete tile therefore screens off the past with exactly the last S rows. During the next tile, the extra rows it can consult are precisely the subtiles just assigned.

A fresh background search starts with S empty rows. BCAF requires activity somewhere in the first following tile. For a finite nonempty ship one can translate by whole W tiles to put its first activity there. The usual completion test requires S empty rows with activity immediately before them, at a complete tile. For a stable zero background a completed ship can be padded by whole empty tiles forever. A bound H includes both empty windows. An answer for one such bound makes no assertion about longer ships.

Each old slice vertex identifies a **whole history** of a pair of adjacent columns. An arc between histories AB and BC requires agreement on B, the geometry tests for ABC and the stored historical clauses. A path across all positions gives a common assignment of the whole prefix. Some recombinations can lack the first-tile witness even when each local piece has witnessed support. Thus the proofs track the witness on whole paths.

The principle used throughout is to keep every variable crossing a cut, or to replace a region by its exact set of admissible assignments on that cut. A weaker, necessary test can delete a candidate only on failure. A positive from a relaxed test is never the evidence for a ship.

## 1. Joint extension through a strip of K rows

See [boundary_relation.hpp](../../src/rlife/boundary_relation.hpp), [boundary_search.cpp](../../src/rlife/boundary_search.cpp) and [boundary_storage.hpp](../../src/rlife/boundary_storage.hpp).

Take an old arc AB → BC. Write a, b, c for the K-bit extensions of the respective columns, oldest bit first. The new arc must have the form

    (AB, ab)  →  (BC, bc)      when E_ABC(a,b,c) = 1.

There are only 4, 16 or 64 assignments on a cut for K = 1, 2 or 3. An arc has 8, 64 or 512 possible triples. They fit into one byte, one word or eight words. We never allocate the expanded graph. We visit each old arc, obtain its relation and pass a bit set to the next cut.

For each phase the compiler splits each ordinary geometry lookup into old inputs and newly selected inputs. For a given old key it interns the **entire function** from selected inputs to allowed triples. All keys giving that function use the same expanded relation. Equality is checked on the function, including every argument. The first row uses the ordinary transition mask directly. The orthogonal fast path permutes the table for locality, so the compiler must also see that permutation on the declared offsets.

For consecutive rows there are no omitted inputs between the old prefix and the last selected row. Conjoining these tests gives exactly the chronological local tests on this assignment. Boundary edges use the corresponding pair tests and the correct phase on every row. An earlier history stays distinct even if it uses exactly the same compiled function.

### Support and the BCAF witness

At each old vertex compute four sets of bit pairs. L and R can reach the left and right ends, respectively. P and Q can reach those ends with activity in the first long window of the path. The local witness belongs to both sides. With BCAF off all reached states count as witnessed. The backwards pass computes R and Q, then the forward pass computes L and P. For example, a transition adds ab to R if some c satisfies E and bc belongs to R at the next cut.

    keep a vertex state  ⇔  L(ab) ∧ R(ab) ∧ (P(ab) ∨ Q(ab))
    keep an arc state    ⇔  E(a,b,c) ∧ L(ab) ∧ R(bc) ∧ (P(ab) ∨ Q(bc))

The two halves can be concatenated because they agree on the complete old history and on the new boundary cells. Every globally witnessed extension passes both tests. Conversely a supported arc lies on a witnessed path obtained by concatenating a supporting left half, this arc and a supporting right half.

Only the supported states are transposed into chronological trie order. At each new ancestor we OR the corresponding prefix and suffix witness bits of descendants. For any supported arc its supporting witness therefore passes all projected ancestor clauses. At the final level the clause tests the actual extension. This is sufficient for the implicit synchronized DFS to enumerate the surviving arcs. Its restart entries name the first surviving chronological triples in each range. Schedules and output indexes may differ between block sizes.

This gives an induction for any full solution. Its path at h extends through the local relations, passes the witness conditions, and remains representable after compaction. There is no need to persist intermediate graphs at h+1 and h+2. The old frontier stays intact until both sweeps succeed. An unsuccessful joint extension falls back to a shorter or ordinary step.

### Returns inside a block

An end at h+j with 1 ≤ j ≤ K ≤ S forces all j new rows to zero. Padding through h+K is legal for a stable blank background. During the backwards pass a small flag set follows the all-zero transition at each old arc, testing for each eligible j the end of the last live portion of the old columns. It also checks both ends. A possible earlier hit causes a shorter retry before any mutation. A possible hit on the final row runs the actual reconstruction. This test may do extra work on a false alarm. It cannot miss a genuine return. The joint end detector is disabled for unstable zero backgrounds.

For a unique blank right edge the sparse reconstruction fixes the right pair, walks only compatible incoming histories and forces the last S rows to zero. For each left leaf it keeps a successor for each subset of two requirements, activity before the final blank and a BCAF witness. The old full sweep handles unsupported shapes, unsuccessful attempts and work limits. A failed fast reconstruction never decides absence.

## 2. Two safe ways to add information about the future

### Gapped rows

[boundary_lookahead.hpp](../../src/rlife/boundary_lookahead.hpp) joins the actual K-row relation to K auxiliary relations on row pairs (j, j+g). For each geometry factor, OR over skipped inputs. Intersect assignments to the common triple on an arc and the common pair at a vertex. Each auxiliary query may use a different witness for a skipped cell. Consequently survival is only a necessary condition. Any complete ship, padded if necessary, gives one consistent witness for every such test.

### Reverse reachability along the edges

[return_strip.hpp](../../src/rlife/return_strip.hpp) solves a smaller **unbounded** return problem once per edge. It currently uses coprime orthogonal motion with 0 < k < p. Take m actual columns next to an edge. Skip the two forced blank columns at a background edge or one duplicate column at an even axis. The strip state is the last 2p rows of these m columns. Adding row q requires

    F(r[q-2p], r[q-p], r[q]) = r[q-p+k]

at each center, with the corresponding horizontal neighbors. Impose the actual outside boundary, including the innermost forced blank column staying blank at a background edge. On the side toward the rest of the ship, allow the three unknown input cells to vary independently for each equation. This is a relaxation of any real exterior.

Start at the zero word and saturate predecessors. Drop the newest row, prepend every permissible oldest row, and repeat until no new bit is set. Every strip along a genuine ship lies in this reverse reachable set because following its actual future ends at zero. This proof is independent of how many rows the return takes. A two-column table acts on a vertex and a three-column table on an arc. The last three rows are transposed once, so one old prefix indexes the corresponding mask directly. A table accepting everything is discarded.

For both filters the backwards pass restricts R. It computes witnessed suffixes using **ordinary** arcs into already restricted right states, then intersects Q with R. The forward pass also uses ordinary arcs induced on the survivors. This matters because the persistent graph has no arbitrary per-arc rejection bit. Computing Q using only the stricter probe arcs could make the gate length disagree with what ordinary DFS reconstructs. The induced graph can keep extra paths. The solution's own witnesses still pass.

## 3. Comparing complete rolling windows

[rolling_boundary.hpp](../../src/rlife/rolling_boundary.hpp) treats the current graph as a generator of words. Letter 0 contains the last S rows of the first pair. Each next letter adds just the new column of the next pair. By overlap, two words agree exactly when the complete rolling rectangles agree. The reduced ordered multi-valued decision diagram represents a language of these words. Letters and sorted outgoing arc vectors are compared for equality after hashing.

At a sampled complete tile, subtract previously reached words. Among equal-letter siblings also subtract suffixes already supplied by earlier siblings. A product state uses the position, old vertex, previously covered suffix language and witness flag. Only witnessed complete paths enter the reached language. Mark the vertices of one path for each new word. Returning just these marks to the solver can reintroduce other paths, but keeps a representative of every new word.

To prove first-hit completeness, consider a shortest eligible completion and a cut before it. Another witnessed path at the same cut spelling the same word accepts exactly the same suffix. If the word was seen at an earlier sampled cut, splicing the suffix there gives a strictly shorter completion, a contradiction. All future CA checks agree because the cut is tile-aligned. The next end check needs at most the S old rows plus the new tile. Returns at the cut itself have already been tested. The stored historical clauses protect a path that was witnessed at the time it was inserted. They do not impose extra future cell constraints on it.

The implementation can skip sampling, forget an oversized diagram, or start afresh after checkpoint reload. Each action only sacrifices pruning. It samples at most once per requested number of tiles, only at actual step boundaries, and skips inputs larger than 100,000 leaves plus arcs, 512 slices or height 4096. There are separate diagram work and storage guards. This is why the implementation does not promise a terminating negative answer on every cyclic space.

## 4. Solve a whole ending without building the intervening frontiers

See [phase_tail.hpp](../../src/rlife/phase_tail.hpp) and [terminal_search.cpp](../../src/rlife/terminal_search.cpp).

Choose a cut h, g free rows and S forced blank rows ending at a complete tile H = h+g+S. A ship ending earlier than H can be padded to H. Conversely a witnessed path satisfying the full equations and both boundaries through this padding gives a ship after trimming. This reduces an interval of possible end heights to **one** feasibility query. Only the existence of one witness matters.

### Why phase domains factor

Work from right to left on the old graph. On a triple A,B,C, fix the old histories and the free bits of B and C. In any one equation centered on B the new A inputs come from a single physical time phase t. The future center is in B at t+1 modulo p. Thus different t constrain disjoint sets of A variables. Grouping the complete equations by t, including the closing rows, gives

    allowed A = D[0] × D[1] × … × D[p-1].

This is an exact product conditional on B,C. Up to three free bits in each phase give a set of at most eight values, represented by a byte. At most eight phases fit in a 64-bit word. The compiler checks the actual coordinates and the required dependencies. An unsupported layout asks the caller to use a later cut or the ordinary solver.

A suffix message on BC has the old BC interface, a **domain** for B, a concrete C, a witness bit and a backpointer. Every B in that product works with the same suffix. To move left, join each old incoming ABC arc with such a message. The existential choice of A[t] gives a small relation between B[t] and B[t+1]. Enumerate this cycle starting at a phase with few choices. For each accepted B retain the entire product for A in a new message on AB. A further necessary test asks whether some previous column D could support A. A small per-phase automaton bounds possible old D bits given old A,B. D is left free when the refinement is unavailable, and is never required across the left edge.

The seed is the forced blank right pair. Induction over the columns proves that every genuine suffix has a message, and each retained message supplies a suffix for every member of its advertised product. The last step checks the exact left boundary. Equal interfaces, domains and concrete columns are interchangeable. A witnessed suffix dominates an unwitnessed one at the same interface, since the only global requirement left is an OR. A backpointer for the kept representative suffices.

### Can we combine several products?

Two layered messages at the same position with the same old pair, concrete B and witness bit may have domains D and E for A. Their disjunction is exact. If D ⊆ E the E message can replace both, with its own ordinary backpointer. Since the domains are nonempty products, this containment is just a test of bitwise inclusion in a machine word.

In general the product of the per-phase unions can introduce additional assignments. For example, if one suffix permits only (0,0) and the other only (1,1), it would introduce (0,1) and (1,0). [The diagnostic](box_counts.inc) compares the cardinality of the union in each group with that of the smallest product containing it. Split on the first phase, discard domains that disallow the specified value, drop that phase from the remaining domains, and sum recursively. Each member is counted exactly once by induction. Equal cardinalities certify equality because one set contains the other. When this succeeds, recovery still needs a way to select a suffix compatible with the actual column. A single arbitrary backpointer is safe for the containment case. The diagnostic measures opportunities without changing the messages being passed.

### A larger phase alphabet

The separate `limb16` build in [controls.py](controls.py) takes up to **four** new bits per phase for periods 2 through 4. Sixteen choices require a 16-bit set and at most four such sets fit in a 64-bit word. The relations on adjacent phases now have 16 × 16 entries, stored as sixteen 16-bit rows. The old-column automaton still has three bits of memory and eight states per phase. This changes the sizes of the tables and the cost of cycling over them. The same proof by disjoint phase variables applies. This variant makes it possible to test whether the cost of moving the cut back by one more period is worthwhile.

### A control that remembers some of D

The `signature` build in [controls.py](controls.py) adds 32 bits in padding at the end of a message on this host. For each phase, take each candidate assignment to the old bits of D and test whether the associated relation on A[t],A[t+1] has an entry in the two phase domains. If so, set one of four bits, indexed by the low two old D bits. When joining the next actual old arc, the now known D must pass at every phase.

Every real extension selects one such entry at each phase. Merging old D values with identical low bits only makes the test weaker. The mask is computed from the old AB interface, B and the entire product for A. Duplicate messages with the same data have the same test wherever there is a further column to check. At the physical left boundary there is no extra column. We still check the real CA equations at the next join, including correlations lost by this mask.

### What a local failure can exclude

The `failures` control memoizes only a rejection reached **before** consulting the earlier D histories. In that case, failure is a function of the recent ABC triple, concrete new C and B domain alone. The blank boundary, rule, geometry, layer and choice of free rows are fixed over the lifetime of a worker's cache. Pack the recent triple and new C together only when they fit in 64 bits, and store the B domain in another word. Both words must agree on a hit. An empty cache slot cannot match a real, nonempty B domain. Never memoize a witness failure or a left-edge rejection. A collision or eviction just causes recomputation.

The `adjacent` control checks a necessary condition on each individual link between B phases. If `L[t]` is the 8 × 8 support matrix for the old ABC bits and the specified C in phase t, restrict its rows to the allowed values of B[t] and its columns to the allowed values of B[t+1]. An empty restriction proves no cyclic choice can work. Nonempty restrictions need not admit a common cyclic assignment, so the full cycle check still follows. The `combined_mask` build uses both this condition and the old D test above.

### Sharing different horizontal positions

In layered mode the old interface is a leaf ID at one position. In shared mode both old columns after the initial S zeros fit in one 64-bit key. A suffix already possible with fewer columns to its right can be shifted left and padded at the right by blank columns. Horizontal translation preserves the local equations. The complete old pair and the new boundary message preserve the splice. The suffix carries its witness with it. For each old triple, only newly available messages need joining. A layer is fully processed **before** publishing its new messages, so no path can consume more than the permitted width. At the left boundary the code rechecks all messages without the D test. The initial blank pair points to itself for padding.

This variant may recover a different prefix from the one a position-specific sweep would select. Backtracking checks overlapping columns, trims the ending, checks the initial witness and reruns every geometry projection and both boundaries on the full board. The benchmark harness independently evolves the emitted physical phases for totalistic completions.

### Meeting a reflected copy of the same ending calculation

The [mirror experiment](mirror_join.inc) is confined to the `mirror` build of [controls.py](controls.py). Assume both outer pairs are blank and the truth table is invariant under horizontal reflection. The implementation verifies the truth table on all neighborhoods and requires a fresh coprime orthogonal query. It disables this shortcut with a rolling cover, which can select an asymmetric set of representatives. It also places limits on the prefix height and number of free bits.

Number the n pair positions from 0. Compute just the right suffixes down to i = ⌊(n−1)/2⌋. The layer at n−1−i, already computed, gives the left prefixes by reflecting their columns. The two halves are chosen **independently**. The ship can be asymmetric. For a right message on AB and a left message computed on BA, check the following.

1. The entire older pair of columns matches after reversal, including both columns at every old row.
2. The concrete A of the left message belongs to the right domain for A. The concrete B of the right message belongs to the left domain for B. These are two subset tests with one phase bit per concrete assignment.
3. The OR of the two witness flags is true.

This covers every equation, including those centered on A and B. A left backpointer works for all B in its domain and the right one works for all A in its domain. Following both produces a board with agreeing overlaps. The solver applies the ordinary final checks. In the other direction, any real ship **and its reflection** pass every necessary prefix test. The unreflected and reflected right halves therefore occur in the two layers, or have interchangeable representatives there. The extra lookahead through the cut is valid in both directions because the opposite half of a true ship supplies a witness. This proves completeness without requiring the two stored frontiers to be identical as data structures.

A group with r right messages and l matching reflected messages costs up to rl membership tests. That cost and the walks to find the reversed leaf can exceed the expense of continuing the original sweep. A work limit causes the usual retry.

### Discarding domains after their last consumer

The `compact` and `mirror_compact` controls keep the ordinary 16-million-record layer limit and the cumulative allowance of 32 million full messages. They [reduce a consumed record](trace_layers.inc) from 24 bytes to 12 on this host, counting the smaller records against the same allowance in bytes. This allowance measures the payload of retained records. Buffers, the prefix, the cost of sorting and the brief overlap while copying are extra.

In a position-dependent sweep each layer is consumed once. After all its parents have been formed, the domain and activity flag have no remaining use. If a message is chosen during recovery, its parent supplies A. Its old pair ID, concrete B and next pointer suffice to reconstruct that part of the ship. The array order is preserved. In the mirrored join both middle layers stay in full until the match selects their columns. Every other layer can be reduced as soon as it has been consumed. This argument would not justify early reduction of the dictionary used for horizontal sharing.

### Finite and open searches

With a finite bound, an unsupported or over-budget terminal join retries later with fewer free rows. Eventually the usual row search can reach H. A completed negative join gives a bounded result. A memory stop, interruption or work-limit exception never serves as negative evidence.

For open search the first probe is at S+T+NT, then every NT flattened rows, for interval N. The join reads the current frontier without modifying it. A miss or a skipped probe resumes the ordinary search. A hit gives a fully checked ship. For a finite goal combined with probes the horizons are clipped at H. This preserves the existence guarantee even if every early probe fails. It gives up a shortest-length guarantee when the join can choose among several solutions.

## 5. A different graph for variable width and row order

[width_graph.cpp](width_graph.cpp) keeps each complete pair history once across all horizontal positions. A path of at most D = width−2 arcs from a legal left pair to the zero pair is enough, since blank columns can be appended on the right. Compute shortest horizontal distances from the left and to the right, each with and without an activity requirement. With BCAF active, a vertex v survives precisely when

    min(L(v) + R_hit(v), L_hit(v) + R(v)) ≤ D.

For an arc u → v use the left distances at u, right distances at v and add one. The test is exact for membership somewhere in a witnessed path. The two shortest paths can be concatenated since they have the same complete interface. Paths may revisit a vertex. Retain any supported arc and recompute distances after the next row. Truncated column words are caches for local transitions. Distinct old histories keep their own vertex and parent identities.

For a return, run a witnessed path search restricted to vertices with empty last S rows. Recover the board by following horizontal and vertical parents. Capacity errors are inconclusive. Unlike the native tries this prototype stores adjacency explicitly, so sharing must be substantial to repay the cost.

[row_order.hpp](row_order.hpp) can assign a short block out of order in the coprime orthogonal case. When the last participant of an equation becomes available it can be enforced in full. Partial equations use only necessary projections. A true solution satisfies these for every subset of its rows. Only contiguous completed cuts can certify a return. An earlier completion spanning a hole survives by blank padding, then trimming. The driver compares aligned endpoints and optimizes a measured count of input arcs, which is a proxy for work. No guessed order is used to exclude an assignment.


## 6. Searching from both ends

[meeting.cpp](meeting.cpp) builds two independent width graphs. For orthogonal coprime velocity, W = py + kt. Reversing W while reflecting y changes the successor offset from k to −k. This is a change of the order in which we enforce equations. It never requires the CA to have an inverse.

Let the two assigned heights sum to H + 2p, so the graphs overlap by 2p rows. Start the forward graph with BCAF. Permit initial empty rows at the other end to accommodate padding. An arbitrary fixed split works. The adaptive version grows whichever graph currently has fewer arcs, after at least one forward step.

Intersect the two horizontal path languages by a BFS of pairs of vertices, beginning at the blank right pair. Only match predecessors with identical overlapping bits, reversed in time on the rear side. One column is already known to agree. Track whether a forward witness has appeared. An earlier visit with the same two vertices and witness bit has at least as much width left, and its suffix can be padded on the right.

A true return by H pads to H and projects to matching paths. Conversely, any overlapping paths agree on every common variable. Each CA equation spans at most 2p intervals, so it belongs entirely to at least one side. Both edge conditions and the initial witness hold. Remove excess trailing blank rows. The implementation checks the full equations on this reconstructed board. A capacity stop on either graph or their product is inconclusive.

## 7. Local consistency inside a whole-row search

[strip_tables.hpp](strip_tables.hpp) explores how much can be learned before encountering any particular full prefix. Let L = 2p + K. For each position i, let Tᵢ be a table of possible L-row words of columns i and i+1. View a word as an arc from its first L−1 rows to its last L−1. Initialize to all possibilities consistent with each fixed edge.

1. **Across the width**, require a path through all tables with equal overlapping columns, enforcing the K complete equations at each center. For a totalistic rule, fix the shared column and classify each neighbor by its count of live cells in the three input rows of each equation. There are at most 4ᴷ such classes. For K ≤ 3 all reachable classes fit in a machine word. One sweep in each direction projects the exact paths back onto the tables.
2. **Along the columns**, restrict each table to arcs on paths from the all-zero vertex back to itself. Run forward reachability, then reverse reachability inside the forward set. Repeat the two operations while there is a gain or until the chosen pass budget is used up.

Every finite ship padded indefinitely with blanks on both ends witnesses both tests for all its words. Induction therefore proves that every pass is safe. The two projections can disagree on assignments to other windows, so the fixed point alone cannot certify a ship.

[rolling_strips.cpp](rolling_strips.cpp) performs an actual breadth-first search. For each board, sweep across the width to find all legal next rows, checking the real equations as well as table membership. The dictionary compares the **last 2p rows**, with exact comparisons after hashing. We keep one real path into each key and enough extra rows (K−1) on that path to use the longer tables. The initial empty self-loop is excluded. A later transition back to zero is checked before consulting the dictionary.

Why can two prefixes with different K−1 older rows be identified? Take the earliest retained prefix into the same key and splice on the suffix of a real solution. All equations on the splice still hold because they inspect at most the last 2p earlier rows. The result is itself a real ship, so its words through the splice pass every local table. Discovery order can affect work but cannot make the shortest return longer. When the queue empties there is no return for this query. The node limit is a separate, inconclusive outcome.

### Three columns and a longer future

With K = 1 and p ≤ 4, `--triples N` strengthens T. At position i enumerate exactly the paths on three-column words ABC from the all-zero 2p-row history. Append a triple only if the exact equation at B and both Tᵢ(AB) and Tᵢ₊₁(BC) hold. A reverse traversal keeps only arcs with a path back to zero. Project these onto both adjacent tables. Repeat with alternating scan direction, skipping triples whose inputs are unchanged. Even if some tables change after a position was processed, the older supersets are safe. A genuine ship witnesses all three-column paths simultaneously. The BFS can also use the surviving triple transitions themselves.

For a fixed rolling rectangle, `rolling_strips` can condition the next row on one or two further rows. The [same boundary relations](../../src/rlife/boundary_relation.hpp) used by the main program give the allowed triples of multi-bit columns. Each right-to-left message is the set of pairs with a continuation to the right. Enumerate next rows left to right. At each position group all assignments by **the next bit being written**. Within that group, take the union of possible successor pairs, intersected with the right message. Thus the search emits each next row once. A choice of the other future bits has been existentially quantified. This works with rows having gaps, using necessary projections for the unassigned bits.

`--paths` precomputes which three consecutive steps in a pair table are legal, a single 64-bit mask for each pair history. During projection it checks all three arcs. With `--also I J`, keep a second set of reachable pairs for rows 0,I,J. Split the two sets on the same actual next bit and discard a branch if either set is empty. This computes the intersection of the two languages of **whole next rows**. Each language is free to choose its own witnesses in later rows. The first real next row of any solution belongs to both. These tests can retain doomed prefixes.

### Using the rolling tables in a slice sweep

The `walks` and `walks2` controls in [controls.py](controls.py) learn the horizontal and vertical tables above for K = 1 or K = 2 with at most twelve passes. Their [compiled masks](pair_walks.hpp) list *walks of length three*, so every mask covers the same three new rows as an ordinary joint slice step. Index it by the last 2p+K−1 rows of the old pair, with the oldest pair in the high bits. Skip this extra check if the slice is too short. The two controls use this test throughout the width, before marking each vertex's local witness and passing its right support further left.

As before, every real solution provides a walk through each table. The masks only restrict allowed extensions at a single old leaf. No historical context is transferred to a different leaf. The forward sweep can reconstruct all arcs of the original relation between the surviving vertices. These builds apply the tables to fresh `@bg` searches with a totalistic rule, ordinary right background, bg, odd or even left edge, coprime orthogonal motion, 2 ≤ p ≤ 4, width 3 through 64, and three-row steps.

### Meeting on an actual rectangle

With `--both` run a second BFS with the successor displacement reversed. The reversed version of each table is built from its own equations. Expand the smaller pending layer, breaking ties by depth. Match a discovered rectangle to its exact bit reversal in the opposite dictionary. Apart from the initial all-zero rectangle, every match gives two nonempty paths with a common 2p-row overlap. A return to zero on just one side is checked separately. Concatenate the forward path with the reversal of the rear path, counting the overlap once.

After completely exploring i steps forward and j backward, a return of at most i+j steps must have given a meeting or a return on one side. To see this, split a shortest such path at a vertex visited by both searches. Replacing arrivals with equal rectangles cannot invalidate such a path, by the splice argument above. Consequently the first meeting in the next layer is shortest, even when the two depths are very different. The initial blank 2p rows count towards the displayed height.

## 8. A queue entry for a set of rolling rectangles

[residual_search.cpp](residual_search.cpp) uses a different unit of work. The underlying directed graph is still the finite whole-rectangle graph. A queue entry now denotes a set of vertices.

Write one rolling rectangle as a chain of overlapping two-column labels, each containing 2p rows.

    AB, BC, CD, DE, …, YZ

A suffix at position i consists of one fixed pair label and a set of child suffixes at i+1. Its language is the set of all strings along paths to the right boundary. An empty child set only represents a nonempty language at the last position. Nodes are immutable apart from caches. Intern them by position, label and sorted set of child IDs. IDs are compared exactly after hashing. The queue key is the first pair AB and an ID starting at BC. All rectangles in one entry have the same first three columns, and can vary from column D onward.

### Computing a successor

Given the new bits a,b,c at the first three columns, check the left boundary and the equation at B. Recursively compute the image of the right language with b,c fixed. At BC, visit each child CD, enumerate possible d satisfying the equation at C, and collect the images of CD with c,d fixed. Drop empty children. The returned label is BC shifted one row and extended by b,c. Intern the result. At the last pair check the actual edge. On the first step only, pass a flag requiring some activity until the first live cell occurs. The ordinary memo for later steps is used only when that condition is discharged.

For `--look I J` the context passed to an image is a set of pair assignments on the three selected rows. Every member agrees on the actual next row. Propagate it through the local relation and split the output by the new next-row bit. Check the future constraints also at the boundaries. This is the same existential projection as in section 7, applied to an entire residual language. `--passes N` can also test the table T on the actual row. A complete solution supplies all of these witnesses.

Induction from the last pair proves that each output language contains exactly the possible shifted words under the chosen tests. The union of the at most eight outputs covers every possible next rectangle of a real solution. By fixing a sufficient context, the memo allows **reuse at different depths**. The immutable ID carries the correlations with the rest of that suffix. It is unsafe to memoize on BC alone, as [splice.py](splice.py) demonstrates.

### Comparing reached sets

- In ordinary mode skip a repeated queue key. Distinct keys may denote overlapping sets. The same key always denotes the same set.
- `--deterministic` recursively combines children with equal labels by taking the union of their children. This makes outgoing labels distinct. The resulting ordered representation is canonical by induction on the remaining width.
- `--subtract` also uses this deterministic form. Group reached languages by their first two pair labels. Before inserting a new language, compute its difference from the reached one and their union in the same sorted traversal. Recurse only on equal labels. Insert just the difference into the queue. This is exact deduplication of the individual rolling rectangles, even when the queue representation has changed completely.

These are breadth-first searches. A discarded word is represented at the same or an earlier depth, so it can take the same suffix. Membership of the blank rectangle is tested before suppression. The initial all-zero self-loop is illegal. The number of possible labelled nodes at each position is finite by induction, though the power sets can be very large. Under unbounded resources even ordinary mode eventually exhausts a negative instance. A failed capacity check is inconclusive.

The `--flip` option starts at the other physical edge. The code checks symmetry of the truth table under x reflection before switching. Pair tables, if present, are indexed in their original orientation. Reversing rows horizontally again before display restores the requested geometry.

### How to recover a concrete ship

An inserted family retains one predecessor family, including when subtraction has removed part of its language. Start from the specific all-blank target word at the hit. At each preceding step walk the old family's suffix graph, asking for **any** path whose shift is the target, checking overlap, equations and boundary conditions. Failure of a suffix node is memoized for this fixed target. The existence of at least one such path follows from the construction. Take its word as the next target in reverse order. The initial activity requirement holds for the first nonempty transition. This produces a single consistent board without storing an individual parent for every rectangle.

## 9. Estimating the effect on a historical frontier

[residual.hpp](residual.hpp) computes a sufficient equivalence on the original graph. Use the recent pair plus the local first-tile activity bit as the letter. Starting at one edge, identify vertices with the same letter and the same **set** of classes of neighbors toward that edge. They have identical languages of letters by induction. Discarding multiplicities is valid for an existence query. Paths with different earlier cells may have different realizations of the same letter string. Retain the old graph or a procedure to recover a compatible realization when constructing a witness.

One may also share just the neighbor list when the letters differ. This reduces list storage. To share a transfer calculation, the local equations on the arcs must have the same action too. For a nonempty list toward the right the overlapping column B of AB is fixed by all the BC labels on the list. Only the old A inputs can change. The optional cost diagnostic groups vertices by list and by every A bit belonging to a CA equation touching any candidate cell in the next K triples. It does the reverse for the opposite direction. This sufficient condition can miss equality of two functions. It counts only the common computation on the list. Local activity tags, boundary tests and writes to the actual histories remain separate. Different letters still have separate vertex identities.

## 10. An independent physical check of bounded existence

[physical_oracle.py](physical_oracle.py) works on the actual infinite plane for a small family of finite strips. Let d = 1 for orthogonal motion and 2 for diagonal motion. Set (u,r) = (x,y) or (x−y,x+y) respectively, and w = pr + dkt. In the diagonal case u and r have equal parity. One W tile has T = d gcd(k,p) flattened rows. Let H be the flattened bound, S = 2dp the size of either blank window.

A ship in the box has live cells only where S ≤ w < H−S. For blank edges the transverse range is 2d ≤ u ≤ d(width−2)−1. For a reflected left edge the lower bound is the reflection of the upper one. Write the reflection as u ↦ a−u. The left odd and even constants are 0 and 1 orthogonally and 2 and 3 diagonally, in units of physical u. For an ordinary reflection, equate each pair of reflected cells in the initial phase. For a glide, the reflected cell occurs half a period later at r−dk/2. Check that entire phase against the transformed initial board.

List all possible assignments to one physical phase. A bit of a Python integer denotes an entire assignment. For each physical site, four bit planes sum its eight neighbors simultaneously over all the assignments. Birth and survival use the totalistic rule directly. Check the surrounding halo after every step, discard any assignment with out-of-bounds activity, and require activity in the first tile after the leading blank. After p generations the entire board must equal the initial one translated by (0,−k) or (−k,−k). Group successes by the last nonempty tile plus the closing window. This gives an answer through every smaller horizon in the same strip.

Every admissible periodic board occurs in the enumeration because a single physical phase determines its future. Conversely a success can be extended indefinitely in both directions by translating the verified period. Any phase is a complete description of such an orbit. Repeating from a different phase may change the size of the initial set, but must give the same histogram of returns. This is practical only on small supports.

