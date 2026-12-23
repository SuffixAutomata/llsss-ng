# Storing a frontier without losing any of it

All three experimental encodings reconstructed all
**3,533,646,987 original bytes** across 21 narrow checkpoints. They
preserve the exact record order, path, inclusive lower bound, lists,
controller state and checksum. The total sizes were 1,424,938,115
bytes for `copy`, **422,716,195** for `incoming` and **306,181,995**
for `ring`. The snapshots overlap. These are format tests, with no
claim that one search would need the sum of the file sizes in RAM.

[Regenerating different lists](REBUILD.md) · [Filesystem tests](archive_test.py) ·
[Archive results](../search-results/representation/archive.csv) ·
[Inputs](../fragments/sources.tsv) ·
[Encoding](predictive.hpp) · [Container](archive.hpp) · [CLI](archive.cpp)

## Which part is large?

File sizes below include all metadata. MB is decimal. Times in seconds
are one local single-thread pass over the in-memory file, including
block reconstruction and verification of the two checksums during
unpacking. They exclude reading the input from disk, constructing
the rule table, output I/O and the final independent byte comparison.
The environment was shared. Treat timings as approximate.

| Archive | Original MB | Copy MB | Incoming MB | Ring MB | Unpack incoming / ring, s |
|---|---:|---:|---:|---:|---:|
| E20 h1874 | 410.18 | 103.29 | **62.59** | 59.02 | 2.449 / 3.772 |
| O21 h330 | 14.02 | 3.75 | 2.12 | 2.03 | 0.096 / 0.159 |
| A12 h154 | 5.72 | 1.99 | 0.94 | 0.90 | 0.051 / 0.091 |
| L27 h24 | 21.64 | 13.47 | 2.01 | 1.38 | 0.157 / 1.414 |
| O25 h28 | 825.76 | 413.50 | **60.61** | **15.02** | 3.313 / 46.872 |
| O25 h28b | 186.41 | 110.07 | 25.02 | 14.32 | 1.087 / 8.782 |
| O25 h442 | 6.61 | 2.00 | 0.86 | 0.73 | 0.045 / 0.112 |

The file tags identify snapshots, some containing mixed depths.
E20, O21 and A12 are 3c/8 in B36/S245, with even 20, odd 21 and
asymmetric 12 cells respectively. O25 is B36/S245 4c/9 odd 25.
L27 is Life 3c/7 odd 27. The [inventory](../fragments/README.md#inputs)
covers their provenance.

The two biggest examples want different things.

* **E20 h1874** has 245,113,571 suffix and bound rows after the existing
  common-prefix compression, against only 35,555,113 entries in its
  domain lists. The phase code below needs 40,154,690 of those rows.
* **O25 h28** has 8,905,369 suffix and bound rows and 382,921,031
  list entries. It keeps 4,184,739 of the rows. The issue here is
  explaining the lists. A full trip around the time cycle can explain
  most of them, at considerable cost.

## Encode a path by direct physical evolution

Let p be the period, k the displacement and d = p − k. For a coprime
orthogonal speed the equation is

~~~text
F(y[j−k−p], y[j−k], y[j−k+p]) = y[j].
~~~

Take a segment of H consecutive rows with a known past. Every
output row except the last min(H,d) has a defining equation inside
the segment. Those terminal rows must be supplied if the only operation
is computing an output from its three inputs. Of the H − min(H,d)
remaining rows, choose the least populated residue modulo p and
supply those rows too. Their values and the past determine the
next physical time phase by the equation, then the next, once around
the cycle. Every phase has a single predecessor. This costs

~~~text
min(H,d) + floor(max(0,H−d) / p)             transmitted rows.
~~~

This is minimal **for direct output evaluation**. Partition the
definable rows from the start into disjoint groups of p, leaving
a short remainder. Within each complete group every output depends
on the row k places back modulo the group. This is its middle or
bottom input. Following these dependencies gives a cycle, requiring
at least one supplied row in that group. The construction attains
the bound. A stronger decoder can use inverse reasoning, properties
of the rule, statistical prediction or sharing between segments.

At 3c/8 and H = 24, for example, supply 19–23 and rows 3 and 11.
Rows 3, 11 and 19 are a complete time phase. Generate residues
6, 1, 4, 7, 2, 5 and 0 in order, keeping transmitted terminal rows.
There are seven independent disclosures in this model. Compare the
[five longer symbols](LANGUAGES.md) used to allow a different
branch order. The two encodings pay for different operations.

[PhasePlan](phase_code.hpp) follows the actual `next` and `back`
order. For a tiled velocity an output j with backward jump b uses
inputs j−b−p, j−b, j−b+p. Send each missing terminal plus the cheapest
remaining phase. The [topological test](phase_check.cpp) checks
every offset and every length 0..512 for every 0 < k < p through
p = 9, including unreduced velocities. All [123,120 schedules](../search-results/representation/phase_check.csv)
covered each field once with inputs available. Only the listed
coprime geometries have physical full-file tests.

A record shares the beginning of the path with the preceding record
in its block. The segment is the replacement suffix followed by the
existing probe bound **except its last symbol**. That symbol can be
untried. Copy it literally. Prepend a blank past at the root. Verify
every omitted output at encode time. A one-bit escape permits all
rows to be stored literally on any discrepancy. Across the 14,970,653
records this reduced 958,110,840 raw row fields to 176,415,252 with
zero escapes. This method keeps the entire reconstructible witness
history, even when a shorter rolling state suffices for testing
the next row.

## Encode a list by predicting a superset

Let t point just after the committed path and use relative indexes.
There are d explicit lists Dⱼ, 0 ≤ j < d. All row operations include
the reflection or open edge and dead halo. The first prediction is

~~~text
Iⱼ = { x | F(t[j−2p], t[j−p], x) = t[j−d] }.
~~~

The next prediction is the subset with a possible incoming row.

~~~text
Bⱼ = {t[j−k]}  if j < k, otherwise D[j−k]
Pⱼ = { x in Iⱼ | some b in Bⱼ and u satisfy F(t[j−p−k], b, u) = x }.
~~~

All lists required by P have already been decoded. This is one call
to the solver's existing `materialize` operation. The hidden row u
is local. For j < k the image test uses two known inputs even though
the full relation around the cycle also depends on an as yet unknown
earlier list.

For the costlier prediction, first compute P in order using only
earlier **predictions**. Then iterate the directed supports i → z,
where z = (i+k) mod d. A source x at i supports v at z when

~~~text
there is a u with b = F(t[i−p], x, u)
if i+k < d     require b = v
otherwise      require F(t[i+k−2p], t[i+k−p], b) = v.
~~~

Delete unsupported targets until d consecutive edges leave the
target unchanged. Each deletion preserves every assignment of the
full equations. Monotonicity on finite sets gives the greatest
forward-supported subset of the original I. The initial P pass
removes only values that cannot belong to that subset. It can
greatly reduce the number of pair checks before saturation.

For the [sampled comparison](../search-results/representation/conditional.csv)
the deterministic stratum is a source file. Its stride is the next
power of two at or above floor(record count / budget) + 1. The
budget is 2,000 for O25 and 15,000 elsewhere. Select records by
mixing source, block and record index. Keep repeated tips. The two
fixed point implementations agreed on every sampled list.

| Predictor | E20 h1874 equal lists / equal records | O25 h28 equal lists / equal records |
|---|---:|---:|
| Raw I | 7,181 / 7 | 77 / 0 |
| Incoming using earlier decoded lists | 24,245 / 577 | 3,784 / 4 |
| Incoming using earlier predictions | 22,287 / 577 | 2,870 / 4 |
| Full incoming edge from the actual predecessor | 31,089 / 2,417 | 9,148 / 1,595 |
| Forward fixed point | 30,451 / 2,417 | 9,147 / 1,595 |
| Sample size | 38,770 / 7,754 | 9,460 / 1,892 |

A full incoming edge using the actual predecessor requires breaking
a circular dependency. [The price](conditional.cpp) includes the
minimum additional cost of coding one list independently if every
edge is strictly cheaper. `correction_bits` omits tags and uses
the cheapest available mask or literal values. No sampled predictor
missed a retained value. Starting saturation with the cheap pass
reduced pair checks for O25 h28 from 165,040,160 to 10,336,577.
This still means about 5,463 per record. It excludes the initial
materializations. A full fixed point is expensive on large products.

## The actual stream

[First comparison](packing.cpp) · [Record-aligned estimates](../search-results/representation/packing.csv) ·
[Block codec](predictive.cpp) · [Block estimates and tags](../search-results/representation/predictive.csv)

The first comparison keeps the 64-bit record headers and word-aligns
each record. Tight packing of the row fields gives 387.00 MB on E20
h1874 and 677.07 MB on O25 h28. A 256-entry recent-list dictionary
and masks of varying cell positions, including complete subcubes,
give 375.66 and 377.91 MB. The phase code plus raw inverse masks and
dictionary gives 88.43 and 287.76 MB. These sizes include unchanged
data outside the record payload. The test decodes every record.

The final comparison uses a continuous bitstream per original block.
Write the suffix length minus one in bit_width(height−1) bits, eight
original flag and bound bits, the phase escape and the selected
row values. The dictionary is direct mapped, keyed by length, first,
middle and last value. A hash match requires full list equality.
No entry points outside the block.

* `copy` stores a literal list or an eight-bit dictionary reference.
* `incoming` adds two more tags. The list can be the exact incoming
  prediction or a membership bitmap over that prediction. Prefer
  literals when a mask would be larger or omit a required value.
* `ring` uses the forward fixed point. One flag per record can
  describe all d lists at once if they match. Otherwise use the
  four list tags. This shortcut worked for 621,505 of 1,984,517
  E20 h1874 records and 1,581,104 of 1,882,784 O25 h28 records.

A literal list uses w bits for length minus one and w per value.
An unusual list can always be copied, including a range restriction
that cannot be inferred. The block timings in `predictive.csv` sum
per-block elapsed nanoseconds on multiple workers. They measure
encoding and decoding of expanded values, excluding reconstruction
of the solver's external file. The single-thread `archive.csv` table
above is a separate test with that reconstruction included.

## How much can an ordinary compressor recover?

[Control program](generic.cpp) · [All round trips](../search-results/representation/generic.csv)

Single-thread calls into LZ4 1.11.1 and Zstandard 1.6.0 on the same
files gave the following results. The extra compression of the wrapper
uses the *complete* wrapper. Each call was verified against its input.
The two time columns total the in-memory compression and decompression
calls for all files. For the stacked version the table adds the
corresponding `archive.csv` times. There is no charge for disk access
or the final independent comparison.

| Encoding | E20 h1874 MB | O25 h28 MB | All files MB | Encode s | Decode s |
|---|---:|---:|---:|---:|---:|
| LZ4 | 316.08 | 186.62 | 1,850.91 | 2.98 | 0.47 |
| Zstandard 3, independent blocks | 297.85 | 195.27 | 1,838.86 | 10.73 | 3.72 |
| Zstandard 3, whole files | 230.64 | 101.05 | 1,357.87 | 8.50 | 1.83 |
| Zstandard 9, whole files | 214.27 | 70.16 | 1,220.82 | 29.93 | 1.69 |
| Incoming | 62.59 | 60.61 | 422.72 | 17.53 | 19.85 |
| Incoming then Zstandard 3 | 50.31 | 35.57 | 321.08 | 18.99 | 20.11 |
| Incoming then Zstandard 9 | 46.80 | 32.00 | 304.08 | 22.45 | 20.03 |
| Ring | 59.02 | 15.02 | 306.18 | 117.16 | 120.27 |

The block control leaves metadata alone and charges a four-byte
compressed length per payload, with a flag for literal fallback.
Whole-file controls use the library's exact reported size and a
known original length. The LZ4 test uses its raw block API. Comparing
whole-file and independent-block results shows the value of a longer
dictionary. A second whole-file codec would give up cheap random block
access until decompressed. Generic calls exclude scratch allocation.
Archive calls include building the output buffer and extra checksum
work. These are order-of-magnitude comparisons.

For cold storage, incoming with ordinary compression is attractive.
The total size is close to ring alone at a fraction of the decode
cost, although the best choice for an individual file can differ.
For a frequently read queue under moderate memory pressure, try
generic compression first. A path-heavy checkpoint rewards phase
coding even on top of ordinary byte-oriented methods. A large size
reduction is evidence for compressibility of **known states**. It
does not establish that visiting fewer of them is sound.

## Running the offline archive tool

From the repository root on little-endian Linux, with GCC supporting C++20,

~~~sh
src=experiments/frontier/representation
d=build/representation
mkdir -p "$d"
g++ -std=c++20 -Isrc -fopenmp -O3 -march=native "$src/archive.cpp" -o "$d/archive"
tmp=$(mktemp -d "$d/check.XXXXXX")
file=build/wave/pilot-245-3c8-a12/frontier_latest
"$d/archive" pack incoming "$file" "$tmp/example.pack"
"$d/archive" unpack "$tmp/example.pack" "$tmp/restored"
cmp "$file" "$tmp/restored"

# Optional second compressor for a cold copy
zstd -q -9 -T1 "$tmp/example.pack" -o "$tmp/example.pack.zst"
zstd -q -d "$tmp/example.pack.zst" -o "$tmp/second.pack"
cmp "$tmp/second.pack" "$tmp/example.pack"
~~~

The tool accepts only the five listed configurations, explicit
10-, 12- or 16-bit row layouts in version 9 XNRF files, background
start, unbounded jobs and the height and block limits in
[the parser](queue.hpp). It requires a fresh output name. Packing
unpacks in memory and checks exact byte equality **before** writing.
Unpacking checks the wrapper and original checksums before writing.
The wrapper adds 24 bytes for its version and method, original size
and checksum. Each block still has three 64-bit header words, with
height and compressed length sharing one. All front matter and
controller data outside the queue are copied literally.

This is an experimental format for trusted local inputs. It loads
entire files into memory, uses the existing checksum for detecting
damage and has no compatibility promise across solver revisions.
Keep the originals. The solver accepts the restored checkpoint.
No change to its checkpoint reader, queue format, choice order or
search was made for this experiment.
