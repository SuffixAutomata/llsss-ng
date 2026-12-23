# When could a temporary seam pay?

**Keep each actual path paired.** A candidate use for a seam is to memoize
an expensive deterministic calculation on either side of a fixed pair of
columns. A counter at a common ancestor can switch this on for a short
interval. The archive gives a lower bound on the number of hits for that
policy. It supplies no timing for the extra work.
The [transfer experiment](CONTACTS.md) times a different use of a
temporary seam inside a single physical calculation. It also tests
whether caching those smaller calculations pays.

## Reuse inside one batch

Take the [A and B trials](fragments/README.md#inputs) at even width 20.
Group the recorded 24-row paths by their first 16 rows. Equal prefixes
are consecutive. Within each group, count the paths that **actually reach
the probe**. On arrivals 32 through M inclusive, enable two caches.
Ignore earlier and later arrivals. Reset on a new prefix.

Use columns 3 and 4 as the seam, numbering from zero at the mirror.
The last eight rows over columns 0–4 and 3–9 give 40-bit and 56-bit keys.
Within this group the keys and fixed prefix suffice to compute the
corresponding sides of the 16-row history. This position is available
for both families in the saved depth tables. There was no optimization
of the position or threshold for elapsed time.

| Family | Groups enabled / total | M | Trials using caches | Hits, at least | % of all side calls | % of lookups |
|---|---:|---:|---:|---:|---:|---:|
| A | 8,047 / 46,946 | 16,384 | 2,214,336 | 2,174,580 | 36.33 | 49.10 |
| B | 4,246 / 51,508 | 16,384 | 2,015,341 | 1,290,001 | 18.40 | 32.00 |
| A | 8,047 / 46,946 | 65,536 | 2,463,477 | 2,672,862 | 44.65 | 54.25 |
| B | 4,246 / 51,508 | 65,536 | 2,682,746 | 2,624,811 | 37.43 | 48.92 |

**Derivation.** Charge two function calls per trial, with one miss per
distinct key in each active cache. From [A](search-results/fragments/A.policy_depth.csv)
and [B](search-results/fragments/B.policy_depth.csv) at depth 16,
fixed shape 33333333, the total distinct keys D over all groups are
2,412,249 and 2,905,365 respectively. This includes both sides. The
initial domain tags are constant within each group. The size histograms
for [A](search-results/fragments/A.families.csv) and
[B](search-results/fragments/B.families.csv) at d = 8 determine the
number R of active trials exactly, since 32 and M are bin boundaries.
For each omitted group of size n in a bin starting at b, its number
of distinct side keys is at least ceil(2√b). Its left and right counts
have product at least n since each recorded pair is distinct. Sum those
lower bounds over groups below 32 to obtain U. At most D − U distinct
keys occur in the active interval, so at least **2R − D + U** lookups
hit. No assumption about the ordering within a group is required.

This requires no eviction through M, full key comparisons and two
calls per trial. Each cache needs room for at most M − 31 entries.
Compute both sides only if justified by cost. For equal-cost operations,
at M = 16,384 on B, a lookup costing 32% of one calculation would use
up the entire guaranteed saving before accounting for setup. Different
costs per side, early exits, extra key dependencies and cache eviction
would need separate measurements. The traces are selected large
subtrees. Their probe workloads are extremely uneven.

A possible pure function is propagation on future updates centered at
columns 0–3 on one side and 4 through the exterior on the other. Their
input halos fit those keys. Leave shared future variables free and omit
outside restrictions. A contradiction on either side is sufficient to
reject the input. Otherwise keep both sides' constraints in the joint
test. A positive result for one side gives no joint witness. A cached
answer must include every dependency, such as horizon and domain
restrictions, or consistently omit restrictions to yield a relaxation.
Blind Cartesian recombination in these same groups yields 7,847,386
and 10,714,474 pairs for 2,993,096 and 3,506,360 original trials.

## Storing complete families is a different tradeoff

For the [early E20](search-results/even20/families.csv) and
[HighLife 12](search-results/highlife12/families.csv) open-search
samples, use a centered two-column split when the four-row population
is at least 32. Apply the exact [entry model](README.md#procedure)
at eight rows and leave smaller families flat.

| Sample | Selected nonempty families | Entries saved | All eight-row entries | Saved with seam everywhere |
|---|---:|---:|---:|---:|
| E20 | 68 / 5,276 | 768 (2.29%) | 33,494 | 1,231 |
| HighLife 12 | 86 / 716 | 782 (4.72%) | 16,572 | 1,677 |

These are gross savings before any indexing or compilation cost.
The selected count excludes families that die between four and eight
steps, which could still pay setup. Do not run a new pilot just to
obtain this signal. The stronger opportunity to investigate is sharing
work within an already large batch, provided the same side calculation
is expensive enough to merit caching.

Reproduce from the repository root with
`python3 -B experiments/frontier/fragments/temporary_seams.py`.
The script reads only saved CSVs.
