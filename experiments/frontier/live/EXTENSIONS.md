# When two policies save different work

At h = 1,923 selective joins and chronological search saved the same
number of histories for A and B. They did not save the same histories.
Even when they kept a common path, they often saved different allowed
lists or a different inclusive lower bound. Comparing counts or even
whole paths would miss that second difference.

We can test the consequence directly. **Does any continuation to
h = 1,980 satisfy some saved states of the same path and fail others?**
The [independent enumerator](extend.cpp) found none, for either job at
either cut. A complete return can continue with blank rows forever.
Any disagreement about a complete ship would therefore also appear at
this finite horizon, including a ship ending before h = 1,980.

This tests the work actually saved in the first repetition of the
[live cuts](results/active.csv). It cannot detect a mistake shared by
all policies, such as omitting a path from every queue. The other two
repetitions reproduced the counts. Cutoff and grid also matched all
chronological records in all repetitions.

## Compare the full saved state

The [reader](check_ranges.py) groups records by their entire physical
history. All jobs for each family start with the same 1,898 rows. For
each path the remaining data are a lower bound and five explicit lists.
The comparison covers chronological, cutoff, grid, scaled, delayed,
selective and projected search. It skips only identical states.

| Job | Cut | Identical | Missing in some queues | Lists only | Bound only | Both |
|---|---:|---:|---:|---:|---:|---:|
| A | 1,922 | 1,211 | 4,238 | 6,119 | 3,900 | 19,387 |
| B | 1,922 | 519 | 2,455 | 3,229 | 1,583 | 9,876 |
| A | 1,923 | 17,918 | 40 | 18,975 | 83 | 117 |
| B | 1,923 | 5,884 | 19 | 10,601 | 31 | 68 |

The [audit](results/ranges.csv) covers 80,721 differences across the
two cuts. The counts at adjacent cuts can involve related histories.
For a missing path the test removes **every** restriction and asks
whether even the bare physical window can extend. On common paths
it keeps a bit for each distinct state. Choosing a value outside a
state's next list or below its still-matching bound clears its bit
permanently. A larger row or equality through the last bound row
finishes that bound check. When all bits are clear, no state accepts.
When all remain and there are no more tests, every state accepts.
Both conditions end the branch. Otherwise the test continues through
the remaining physical rows, seeking a nonempty proper subset of bits.

For controls, take a continuation from the known ship. Put its first
five rows in singleton lists. The test must recover the exact difference
between an inclusive bound at the whole continuation and one raised by
one in its last row. It must also detect a change to just the fifth list,
and find no difference between an empty bound and a one-row bound of zero.

## The physical search

Only the last 16 rows enter the evolution equations. At each step take
the first unknown row as index 0. For each future row j require

```text
F(y[j−16], y[j−8], y[j]) = y[j−5].
```

For fixed top and middle rows, try all 1,024 possible bottom rows.
Count neighbors at the ten represented columns and at the first
exterior column. Reflect column −1 onto column 0 and reject exterior
births. Group the bottom rows by their exact B36/S245 image. Cache this
table by the two fixed inputs. The enumeration shares no solver code.

For each bottom row v solving j = 0, two optional tests save time.
If j = 5 lies inside the target, some bottom row must map to v there.
If j = 8 lies inside it, some bottom row at j = 3 must also be a
possible image at j = 8. A valid continuation supplies both witnesses.
The search recurses on every surviving v, with no budget, loop test or
merging of histories. It never checks an equation past its target.

## How far could the missing paths go?

At h = 1,923 there were 59 such paths. A separate binary search over
finite depths computed the longest local continuation for each one.
The [published records](results/resolve.csv) include all 25 suffix rows,
which policies retained them, the longest witness and the number of
recursive visits to disprove one more row. The known ship is a
positive control tested to 57 rows, with no upper bound claimed.

| Maximum additional rows | 32 | 42 | 46 | 47 | 49 | 51 | 52 | 53 | 54 | 55 | 56 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Histories | 1 | 1 | 2 | 1 | 1 | 2 | 5 | 1 | 26 | 16 | 3 |

**58 of 59** can satisfy the literal equations to the original probe
horizon 39 rows away. Three can continue 56 rows. None can reach 57.
The 59 upper bounds took 11,057,177 recursive visits. These measure
local physical extension, without requiring the projected supports
the production solver already tests beyond the chosen rows.

As a second check, [reopen each history](resolve.py) in the pre-change
solver. Clear its cursor and widen its lists to all local inverses.
All saved lists must be subsets. Use one-row chronological steps with
a 38-row probe and the cache disabled. Eight histories exhausted after
one step and 51 after two. This took 282,642 choices, including 11
ordinary probe caps that remained pending until resolved. No repeated
window or duplicate elimination was needed. The ship control survived
16 steps to h = 1,939 among 11,695 records. The different heights in
these tests report a committed cut and a maximum physical horizon,
respectively.

## Recheck

From the repository root, `python3 -B experiments/frontier/live/verify.py --graphs`
checks each witness with a separate scalar cell rule and recompiles
the enumerator to recompute all 59 bounds. The [reproduction commands](README.md#reproduce)
also regenerate the full comparison from raw queues. The latter
reuses inverse tables between jobs and can hold about 4 GiB of tables.
The published audit gives counts and a digest of each group's ordered
suffixes and comparison inputs. No external checkpoint archive is needed
to recreate the active queues.
