# How much of a slice can we forget?

[Main results](../../BOUNDARY_SEARCH.md) · [Algorithms and correctness](ALGORITHMS.md) · [Reproduction](README.md)

I tried both starting points for a hybrid. Start with a traditional slice graph and ask when two histories can be identified safely. Or start with a rolling search and expand a **set of whole rectangles** at a time. The second leads to a finite search graph with no depth in its vertex keys and a way of retaining locality. Its cost depends on the number of different sets generated, including the cost of representing overlaps.

## What a safe merge buys at the historical cuts

Here is a sufficient test that goes beyond local suffix equality. At each position label a vertex by its recent two columns and its local first-tile activity. Work from the right toward the left. Two vertices are equivalent if their labels agree and they have the same **set of successor classes**. Then every possible suffix of labels is the same, by induction. The symmetric test works in the other direction. In general either test can miss equivalences. The [counterexample](splice.py) explains why dropping the successor-set condition goes too far.

I ran both tests on all [five historical inputs](residuals.csv). The middle columns count the fraction of vertices that can be **eliminated**. The final columns count the fraction of arc entries **remaining** if we store each distinct list of neighbor classes just once at each position, even for vertices with different labels.

| Case | Merge toward right | Merge toward left | List entries toward right | List entries toward left |
|---|---:|---:|---:|---:|
| 1 | 0.829% | 0.742% | 47.88% | 48.29% |
| 2 | 0 | 0 | 6.36% | 6.31% |
| 3 | 1.050% | 0.914% | 65.95% | 67.21% |
| 4 | 0.00058% | 0.00058% | 46.14% | 46.14% |
| 5 | 0.580% | 0.560% | 64.81% | 66.13% |

Case 2 has no repeated recent pair at any fixed position. Nevertheless, after factoring its lists the 1,883,497,657 outgoing arc entries use 119,741,241 distinct list entries. One needs an additional list reference at each vertex and a way to represent the labels. The native solver represents arcs implicitly in the first place. There is no factor-of-sixteen speedup implied by these counts. The local rule at the source can change despite having the same neighbor list.

### Can we evaluate the common neighbor list once?

With identical lists, the overlapping column is already fixed. Require agreement also on the old bits of the outside column which may affect a K-row transfer. This [sufficient test](ALGORITHMS.md#9-estimating-the-effect-on-a-historical-frontier) lets one share that calculation. For a step to the right this is A in ABC, and to the left it is C. Different values of the tested bits can still give the same table.

Each pair below gives the estimated percentage of original arc visits **remaining**, first toward the right and then toward the left. Positions stay separate. The bits column gives the number of old input bits tested for K = 1, 2 and 3, identical in the two directions. The counts omit dictionary construction, handling individual source vertices, and writing the result.

| Case | Bits tested | K = 1 | K = 2 | K = 3 |
|---|---|---|---|---|
| 1 | 5, 9, 13 | 62.61 / 62.45 | 80.14 / 79.90 | 98.62 / 98.71 |
| 2 | 9, 16, 20 | 29.87 / 25.34 | 68.12 / 64.79 | 98.86 / 99.96 |
| 3 | 5, 9, 13 | 77.68 / 78.79 | 87.77 / 88.67 | 98.21 / 98.57 |
| 4 | 5, 10, 12 | 64.44 / 64.44 | 92.27 / 92.27 | 99.82 / 99.82 |
| 5 | 5, 9, 13 | 76.69 / 78.33 | 88.19 / 89.08 | 98.56 / 98.58 |

**The apparent opportunity nearly vanishes at K = 3.** With this key, each three-row sweep would still need more than 98% of its arc visits. Case 2 at K = 1 is a more promising target if extending exactly one row is a priority. A more permissive way of sharing a computation would test equality of the resulting relation, as in [the original experiment](../../BOUNDARY_RELATIONS.md#four-coupled-rows).

## A breadth-first search on families of rolling rectangles

[residual_search.cpp](residual_search.cpp) stores adjacent-column histories only for the last 2p rows. Its basic operation is to **advance a family given just the first three bits of a new row**. For example, a queue entry fixes the first three rolling columns A,B,C. It has a graph of all allowed suffixes beginning at BC. After fixing a,b,c, a recursive call at BC assigns d for each possible CD, then shares every further problem with the same suffix graph and the same new boundary pair. This constructs the new suffix graph without listing the individual complete rows.

The number of outputs per entry is at most eight, independent of width. The work *inside* that operation can be large. Histories are retained in the form of predecessor pointers for reconstruction. Membership, image caching and deduplication depend only on the rolling language. See [the proof](ALGORITHMS.md#8-a-queue-entry-for-a-set-of-rolling-rectangles) for how to recover a real prefix even when many choices have been forgotten.

I tested three choices.

1. Intern exact child sets. Suppress a queue entry only when its ID and initial label repeat. Different entries can overlap.
2. Recursively combine equal-letter children to obtain a deterministic suffix graph.
3. With `--subtract` also remove the **individual rectangles** already reached by all previous families. The queue entries are then disjoint. Each new word has a predecessor in the family from which it was generated.

The [measurements](residual_search.csv) cover 60 distinct problems including the false-splice example. Each problem has a background right edge and a coprime orthogonal velocity. The tests vary representation, orientation and which extra rows to project. There were 384 physically verified shortest returns and 894 exhaustions, with no capacity stops. The independent whole-row oracle found 17 positive and 43 negative problems. For 420 runs with exact subtraction, an explicit rolling BFS using the same projections also agreed on the **number of individual states reached** before the last layer. Six additional subtraction runs at p = 7 had no corresponding pair-table run.

### Where the space goes

In the next table the word and queue counts are cumulative discoveries **before** the final expansion layer, summed over the same 60 problems. A hit can leave an incomplete final layer, which is excluded. Node and arc counts are for the suffix dictionaries over the full runs, including intermediate results of unions, differences and recursive images. Each row uses exact subtraction. “Right” means starting from the fixed blank side and working toward the axis or other left edge.

| Rows tested | Start | Rolling words | Queue entries | Suffix nodes | Suffix arcs |
|---|---|---:|---:|---:|---:|
| Only next | Left | 798,636 | 345,569 | 575,882 | 1,438,025 |
| Only next | Right | 798,636 | 102,876 | 1,349,205 | 10,551,112 |
| 0,1,2 | Left | 187,001 | 128,108 | 236,253 | 418,257 |
| 0,1,2 | Right | 187,001 | 52,211 | 559,906 | 3,326,746 |

With no extra rows, starting at the fixed side groups 7.76 individual states per queue entry over the whole suite. The median ratio per problem is only 3.01. The more serious cost is a sevenfold increase in arcs versus starting on the left. The branching is hidden in the family representation. Looking ahead also reduces the number of nearby words that could be grouped.

As a control, the simple child-set version starting on the left, with only the next row, used 360,520 queue entries before the last layer and 653,330 suffix arcs in all. Full subtraction in that orientation reduced the queue by about 4% but more than doubled the number of arcs. This is why one should separately measure diagram size, expansions and the number of distinct underlying words.

### Does grouping save time?

I measured six algorithms [in separate processes](rolling_times.csv) with one worker, three trials each. The entries are medians in **milliseconds**, including startup, table construction and reconstruction. Slices use three-row extension, gap 3 and rolling cover 1. Individual is a BFS on concrete rolling rectangles with projections at offsets 0, 1, 2. Two plans adds learned walks and a second projection. The remaining methods use the first projection alone, over families. Sets interns child lists, subtract removes reached words, and flipped also starts at the blank boundary.

| Query | Slices | Individual | Two plans | Sets | Subtract | Flipped |
|---|---:|---:|---:|---:|---:|---:|
| 10 | 289.9 | 54.6 | 98.9 | 118.3 | 123.4 | 228.7 |
| 11 | 132.2 | 50.6 | 93.2 | 63.7 | 62.8 | 78.2 |
| 12 | 10.8 | 7.9 | 14.7 | 11.3 | 12.3 | 10.2 |
| B345678/S03678, c/3, odd 7 | 101.9 | 39.8 | 77.2 | 50.0 | 49.7 | 58.5 |
| Life c/4, odd 8 | 110.8 | 67.6 | 111.4 | 167.8 | 177.6 | 215.3 |
| Life c/4, odd 9 | 422.7 | 337.0 | 195.9 | 1,548.8 | 1,787.8 | 1,978.1 |

All 108 processes reached decisions. Case 10 and Life width 9 returned at 96 and 99. The others exhausted. At width 9, flipping with subtraction represented 1,354,413 rolling rectangles in 19,816 queue entries before the final layer, a factor of **68.35**. Building that representation cost 6,103,761 suffix arcs and 275 MiB peak RSS. The individual search took 95 MiB and the two-plan search 33 MiB. This is a real reduction in the number of queued items with a larger cost per item. For these problems explicit visited words and a more selective extension rule won.

The comparison is deliberately narrow. The sample contains cyclic cases and small widths at which explicit rolling search can finish. The slice build includes the cost of maintaining its own coverage diagram. The large historical frontiers have a very different distribution of rolling words.

## What the rolling search learned

The [table algorithm](ALGORITHMS.md#7-local-consistency-inside-a-whole-row-search) uses one set of allowed two-column histories per position. It alternates two tests. Can the word occur on a complete horizontal path? Can it occur on a path from blank to blank in that vertical strip? One can also project extra rows during each BFS expansion.

The most useful implementation detail is to **keep the next whole row as the common variable**. For Life c/4 the two tests can choose rows 0,1,2 or 0,3,6. Project away the two hidden rows of each plan. While enumerating row 0 from left to right, propagate a separate set of possible boundary pairs for each plan, splitting both sets on the same next bit. A branch dies if either set becomes empty. This keeps the two interface masks small, and a next row has to work across the entire width in each plan. There is no need to pair up choices that can be independent.

### Small comparisons

I ran [1,232 searches](strips.csv) on 58 distinct problems with background right edge and p ≤ 5. All matched the independent oracle, giving 364 hits and 868 exhaustions with no capacity stops. For each policy below I sum the number of rolling rectangles visited **before** the final expansion layer. The last column is the geometric mean of the ratio to plain BFS within each problem. This gives small and large cases equal weight.

| Policy | Rectangles before last layer | Relative to plain |
|---|---:|---:|
| Full equations only | 1,196,670 | 1.000 |
| Learn pairs, one equation | 633,627 | 0.560 |
| Learn pairs, two consecutive equations | 620,524 | 0.531 |
| Project 0,1,2 without tables | 186,342 | 0.239 |
| Two projections without tables | 158,977 | 0.222 |
| Two projections with pair tables at row 0 | 154,795 | 0.210 |
| Also check three steps in the pair tables | 142,641 | 0.194 |
| Same tests from both ends | 154,976 | 0.248 |

Projecting three rows reduced the count on all 58 problems. A second projection helped in only eight of them. Many have p−k = 1, where a second nearby plan has little additional leverage. With both plans, also using the learned walks improved 53 cases and tied five. Adding a rear search **increased** the combined number of visited states in all 58 cases, counting both dictionaries. This is quite different from the benefit of a rear calculation conditioned on the actual prefix.

On the 55 problems with p ≤ 4, also refining on three-column histories reduced 138,312 visits to 115,949. The median within-problem ratio was 0.831. A few examples changed dramatically. In `B35/S12457`, c/4, width 6, even left, the forward search with both projections went from 785 visited words to **one**. The cost of computing those tables is significant even when the remaining search is trivial.

### Life c/4 at successive widths

At width 8, the [one-ended two-plan search](strips_life.csv) with learned walks exhausted after 45,947 words. Plain BFS visited 2,298,881. The gain of 50× is a reduction in states, with table construction still required. At width 9 plain BFS hit a three-million-state cap at height 21. The more selective search reached its first ship at 99 with only 396,784 words before the last layer. At width 10 even the selective search hit the same cap.

I raised the [state limit](strips_large.csv) to 45 million at widths 10–12, then to 80 million for the two width-11 retries and all the runs with three-column refinement. All three policies use the two projections and learned walks. The counts are before the final layer. The last column describes the solution, which is verified by physical evolution when found. A limit gives no answer.

| Width | From front | From both ends | From front, refine triples | First return |
|---:|---:|---:|---:|---|
| 9 | 396,784 | 495,374 | 250,644 | 99 |
| 10 | 6,173,430 | 6,424,553 | 3,901,235 | 99 |
| 11 | 75,167,673 | 72,457,550 | 47,567,675 | 99 |
| 12 | limit at 32 | limit at 32 | limit at 54 | 82 by slice search |

At width 11 the rear search finally helped on the state-count measure. It took only three steps backward and 88 forward to meet. The blank end is extremely unconstrained until the forward search supplies information about the prefix. Three-column refinement reduced counts by about 37% at each completed width, with a substantial up-front cost. At width 12 even that stronger search hit 80 million states before reaching the first solution.

### When does explicit rolling search lose to slices?

To avoid conflating worker count, the cost of a coverage diagram and the representation itself, I [reran the width comparison](growth_times.csv) with one worker and no horizon. All 27 trials reached 99 and verified the physical phase populations 66/74/72/81. The second column uses the plain three-row slice engine. The third adds the edge test and probes every 12 positions. The fourth uses the rolling BFS with two projections and learned walks. Entries are median process seconds and maximum MiB over three trials.

| Width | Three rows | Three rows with probes and edge test | Individual rolling words, two plans |
|---:|---:|---:|---:|
| 9 | 0.209 / 26 | 0.274 / 26 | 0.195 / 34 |
| 10 | 1.575 / 26 | 0.941 / 26 | 2.058 / 363 |
| 11 | 11.485 / 51 | 5.078 / 47 | 29.844 / 5,164 |

The rolling search was slightly faster at width 9. Two columns later it took 2.60× the time of plain three-row extension and about 100× its memory. The same interval of twelve chosen earlier lands on a probe from 81 through 99, an especially favorable choice here. These three widths are a demonstration of a crossover for this workload. They are not independent samples of how well a probe schedule transfers between rules.

## Which row should be assigned next?

The [shared width graph](width_engine.hpp) can accept holes in a short block of rows. I tried selecting permutations by solving a smaller width and by sampling local assignments on the present graph. The common cost measure is the sum of the input graph's distinct arc counts over the block. This leaves out the cost of scheduling and the cost per arc. All reported schedules reached the same aligned vertex and arc counts as chronological order.

**Training on a narrower width.** [Subset dynamic programming](order_profile.py) considered blocks of five to eight rows. A four-million-arc cap excluded a few intermediate subsets. In [12 transfer tests](order_costs.csv), optimizing the sum of distinct input arcs on the smaller problem reduced it on the larger problem in seven tests. The geometric mean of the ratios was 0.890, ranging from 0.653 to 1.073. Optimizing the sum over position occurrences gave 0.893 on the same distinct-arc measure.

For example, at height 17 in Life 2c/7 odd, training at width 7 chose offsets **2,3,0,7,5,4,1,6**. Reusing this at width 10 reduced the sum from 1,230,518 to 802,920 input arcs and from 4,215,899 to 2,175,637 occurrences. Both orders ended at height 25 with 131,745 vertices and 1,637,911 arcs. There is room for nonchronological assignment. Even the measured order for an adjacent width can make a different block worse.

**Sampling the current graph.** [The local scheduler](sample_order.cpp) used 1,024 samples per decision. It tried a single arc, connected walks of three or six arcs, and three weightings of a second row on a single arc. [The best geometric mean](schedules.csv) was 0.983 for a three-arc walk, with six improvements and ratios ranging from 0.642 to 1.362. The median was 1.005. Counting legal local extensions seems too weak a guide to the cost after global support propagation. I would measure complete support at a smaller width before paying for this scheduler.

## Can two slice graphs meet in the middle?

[meeting.cpp](meeting.cpp) compiles a forward and a backward width graph and intersects them on exactly 2p complete shared rows. This provides an independent exact implementation of a finite existence query. I tried four choices for the number of extra rows to build at the blank end. “Auto” grows the smaller graph after the first forward step. “Forward” leaves just the closing blank window at the rear. “Mostly rear” leaves just the initial blank and first active row at the front.

| Split | Completed small queries of 66 | Completed stress queries of 32 |
|---|---:|---:|
| Auto | 66 | 26 |
| Forward | 66 | 29 |
| Halfway | 66 | 14 |
| Mostly rear | 65 | 11 |

[Small data](meeting.csv) · [Stress data](meeting_stress.csv)

All 343 completed queries agreed with the whole-row oracle, including 112 positive results with the physical phases checked. The other 49 hit a capacity guard. The main cap was 300,000 arcs per graph or states in the product. On the small queries auto kept the largest observed graph at 10,483 arcs versus 44,553 going forward. But on the stress set, growing the smaller graph cost three additional failures to decide. Cases with long thin forward paths can have very broad backward paths. A fixed halfway split was particularly fragile. The native end join avoids building an unconstrained rear graph by conditioning on the actual prefix before it starts.

