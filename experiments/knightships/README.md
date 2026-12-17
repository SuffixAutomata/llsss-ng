# A recurring leading edge in two Life knightships

The same 27 live and 18 dead sites occur once in Sir Robin and three times in Sprayer. In all three Sprayer contexts the observed patch has more distinct local continuations than any alternative filling tested. This gives a concrete reason to try it early in a search. The evidence does not establish a preference among complete ships after accounting for local extension counts.

![Four matching patches with their surroundings](motif.png)

[Full grids with highlights](lattice.png) · [Sir Robin text](sir-robin.txt) · [Sprayer text](sprayer.txt) · [Verification results](checks.json)

## Coordinates and verification

The supplied [Sir Robin](sir-robin.rle) and [Sprayer](sprayer.rle) files use x to the right and y down, from (0,0) at the upper left. Both evolve in B3/S23 to exactly the initial set translated by (−1,−2) after six generations. The unequal intermediate populations exclude a shorter translation period.

Take the quotient of integer space-time by (−1,−2,6). I used

    u = 2x − y
    v = 2(x + y) + t

Both coordinates are invariant under the translation. The transverse coordinate u is perpendicular to travel. Increasing physical time by one at fixed location moves down one row. A spatial step right is (2,2) and down is (−1,2). The cross product of the coefficient vectors is (−1,−2,6), so the quotient is primitive. The inverse representative in phases 0 through 5 is

    t = (v + 2u) mod 6
    x = (v + 2u − t) / 6
    y = 2x − u

Thus the grid has neither unused lattice sites nor phase collisions. This choice balances the two spatial steps and minimizes maximum vertical reach among integer coordinates v = ax + by + t with a + 2b = 6. Other bases are possible. For instance v − u = 3y + t is an integer shear. Matches translate under a basis change, but their outlines need no longer be rectangles.

| Ship | Live populations at t = 0…5 | Grid width × height | Upper left (u,v) | Live sites |
|---|---|---|---|---:|
| Sir Robin | 282, 308, 293, 303, 290, 291 | 54 × 204 | (−29,8) | 1,767 |
| Sprayer | 608, 626, 639, 631, 628, 648 | 97 × 488 | (−51,23) | 3,780 |

Each text file is cropped independently, with dead background outside. A star is live. This is an oblique lattice and needs its own stencil. Applying ordinary two-dimensional Life directly to the text grid would be incorrect.

[unroll.py](unroll.py) checks the physical translation, reconstructs all six exact phases from each grid, and independently tests the entire quotient, including possible births outside the crop. The input at (u,v) and its eight neighbors determine the output at (u,v+1). The eight offsets are

    (−1,−4)  ( 1,−2)  ( 3, 0)
    (−2,−2)           ( 2, 2)
    (−3, 0)  (−1, 2)  ( 1, 4)

## Literal matches

All cells count, with no wildcards, reflections or rotations. A lattice translation can include a physical phase change. The common rectangle starts at (3,8) in Sir Robin and (17,23), (−5,94), (−51,318) in Sprayer. The last two are locally exposed fronts further back on the ship. In all four cases the previous eight rows over these nine columns are dead.

```text
.*.***...
********.
*.*.****.
..*.****.
.*.*...**
```

I scanned every translation between the two cropped grids. For each alignment [scan.cpp](scan.cpp) uses a histogram of consecutive equal cells and a monotone stack to find a matching rectangle with the most live sites. This score avoids rewarding empty background. [rectangles.csv](rectangles.csv) records one best rectangle per translation scoring at least 15. Its coordinates are in Sir Robin, followed by the offset to Sprayer.

The top three alignments score 32, 29 and 27. The first gives an exact 11 × 8 rectangle at (4,8) and (−4,94), shifted (−8,+86). It starts one column to the right of the 9 × 5 match. The runner-up aligns the two noses. A smaller 5 × 5 part beginning at (6,8) also occurs at (4,86) in Sir Robin. That is a partial recurrence.

## How much is forced by local validity?

For each occurrence I fixed the observed surroundings and enumerated alternative fillings with Z3. All coordinates in this section are relative to the upper left of the 9 × 5 patch.

* The box spans columns −12 through 19 and rows −8 through h−1. All Life equations whose complete stencil and output lie inside the box are enforced. The outside is unconstrained.
* Rows −8 through 0 are fixed to the actual data, including the first motif row. In rows 1 through 4 the flanks outside columns 0…8 are fixed to the actual data. Everything else is free.
* Count each distinct 9 × 5 filling that extends into the box once. For the longer projection count distinct 9 × 9 words in columns 0…8 and rows 0…8, grouping them by their first five rows. A blocking clause excludes the whole projected word, regardless of all remaining variables. Enumeration ends at UNSAT. The observed word must be among the answers.

| h | Sir Robin | Sprayer A | Sprayer B | Sprayer C |
|---:|---:|---:|---:|---:|
| 7 | 104 | 104 | 104 | 52 |
| 10 | 45 | 55 | 22 | 22 |
| 14 | 1 | 11 | 9 | 13 |
| 18 | 1 | 11 | 8 | 12 |
| 22 | 1 | 11 | 8 | 12 |
| 26 | 1 | 11 | 8 | 11 |

The entries count distinct 9 × 5 fillings. Increasing the depth from 7 to 14 forces the observed patch for Sir Robin. Sprayer still has choices. At h = 18 the enumeration covers a 32 × 26 box.

| Site | 9 × 9 continuations of the observed patch | Best alternative | All 9 × 9 words | Observed share |
|---|---:|---:|---:|---:|
| Sir Robin | 39 | — | 39 | 100% |
| Sprayer A | 830 | 247 | 1,539 | 53.9% |
| Sprayer B | 333 | 17 | 377 | 88.3% |
| Sprayer C | 179 | 44 | 297 | 60.3% |

At h = 14 the observed patch also ranks first at each Sprayer site with 1,174 of 2,556, 529 of 711 and 317 of 721 words. [extensions.json](extensions.json) contains every distinct patch and count. The key under counts specifies the height of the projected word.

### Interpretation

Uniformly choosing among locally admissible 9 × 5 fillings independently would assign the observed Sir Robin patch probability 1/(11 × 8 × 12) across the three Sprayer sites at h = 18. Uniformly choosing 9 × 9 words instead gives about 28.7% for the same event. Neither toy model is a p-value for these ships. The locations and patch were selected after comparison, the sites in one ship need not be independent, and the context already includes the first motif row. In particular this test does not explain why the same initial row appears. A local continuation need not finish as a ship.

The difference between these models is the useful finding. A branch with many compatible continuations can recur often without an extra global selection mechanism. A search can rank motifs by continuation counts and still retain every alternative. To test for additional global preference, choose sites by a rule defined before seeing their fillings, sample independent partials from the same search procedure, and compare subsequent survival or completion rates after matching on local continuation counts and geometry.

## Reproduction

Run from this directory. The first command needs only Python 3. The remaining commands use g++, the Z3 shared library via ctypes, and Pillow with Lato fonts respectively.

```sh
python3 unroll.py
python3 compare.py
python3 shapes.py
python3 plot.py
```

The count program is a finite local diagnostic. No existing solver checkpoint or source is modified.
