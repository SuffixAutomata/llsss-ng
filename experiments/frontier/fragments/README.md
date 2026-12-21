# Reading the cell and neighborhood experiments

See [the interpretation and proofs](../FRAGMENTS.md) and the
[self-contained viewer](../search-results/fragments/viewer.html).
Open the HTML locally in a browser. All data are embedded.
[Result tables](../search-results/fragments/) are plain CSV.
Programs in this directory process archived answers. They never
invoke a spaceship solver, advance a checkpoint, or try missing
children of a recorded family.

## Inputs

[The archive map](sources.tsv) lists 21 local files with XNRF
checkpoints. The input names are relative to `build/wave`. The
[manifest](INPUTS.sha256) also includes the two probe traces, two
physical parent lists, two saved seeds, two earlier cost samples and
seven flattened ships. These scratch inputs are local. The saved
tables and viewer can be read without them.

| Series | Rule | Speed and symmetry | Independent columns | Saved records | Distinct non-root prefixes |
|---|---|---|---:|---:|---:|
| E20 | B36/S245 | 3c/8 even | 10 | 8,607,433 | 153,716,675 |
| O25 | B36/S245 | 4c/9 odd | 13 | 6,022,354 | 12,681,126 |
| O21 | B36/S245 | 3c/8 odd | 11 | 205,390 | 3,922,439 |
| A12 | B36/S245 | 3c/8 asymmetric | 12 | 32,989 | 576,257 |
| L27 | B3/S23 | 3c/7 odd | 14 | 102,487 | 418,506 |

Depth includes the leading 2p blank rows. A prefix is identified by
its whole recorded history, including earlier shared ancestors. The
union counts once per series, independently of domain differences.
Repeated checkpoints can contribute repeated records. A saved tip
can also be an ancestor of another tip. These trees exclude pruned,
unrecorded and discarded work. The last usable E20 snapshot is mixed
across depths 1,874 to 1,898. See [LATE.md](../LATE.md) for the
provenance of the probe traces, domains and physical parent sets.

| Cohort | A, 7986-54 | B, 7927-243 |
|---|---:|---:|
| Recorded 24-row trials entering a 40-row probe (`all`) | 2,993,096 | 3,506,360 |
| Probe choices | 119,515,058 | 78,441,614 |
| Kept, including capped (`kept`) | 30,632 | 15,216 |
| Capped at 8,192 choices | 329 | 162 |
| Physical 24-row strings admitting 16 more rows (`lag`) | 3,976,656 | 4,622,525 |
| Intersection of all and lag (`ok16`) | 2,712,575 | 3,060,374 |

The probes used additional solver restrictions. A capped probe is
unresolved. The physical set imposes the seed's five domains and
physical rule, ignoring the saved lexical bound. Its completeness for
this horizon comes from the previous phase graph construction. Missing
from any of the other cohorts is generally inconclusive. All cell and
record coordinates here are zero-based. The seed block number is
one-based. The two deliberately selected families share a rule and
speed. They are poor estimators of typical costs.

## How to read the tables

* `*.sources`, `*.levels` and `*.continuations` give counts before
  and after merging paths. A reach count means some recorded
  descendant exists at least that far ahead. `*.domains` and
  `*.loss` compare exact Cartesian factoring to recombining contiguous
  projections. The E20 tip lists have 152,816,465 values. Exact
  factoring saves 1.27% of entries. Retaining only contiguous one-,
  two- or three-cell projections gives 19.79, 4.01 or 1.11 times
  as many joined values.
* `*.families`, `*.causal`, `*.changes`, `*.exceptions` and
  `*.clues` examine conditional variation, cyclic components,
  distinguishing cells and collisions of terminal patterns.
  `*.diagrams` compares static symbol orders on the finite lists.
  The two extra distinguishing (row, x) coordinates with the final
  five rows are (12, 0) and (9, 0) for A, (17, 3) and (5, 4) for B.
* `*.spread`, `E20.components`, `E20.motifs`, `E20.predict`,
  `E20.reaction` and `*.implications` use one-cell forks with
  recorded descendants. A fork may have many possible endpoints.
  The main comparison uses the lexicographically first pair. Late
  E20 starts at 1,658. The `first_only` column requires the first
  ranked option to work throughout the disclosure up to the stated
  age. Only necessary changes are disclosed.
* `*.peel` uses incoming physical rows with no list constraints.
  `end` covers every record. `zero` counts completely resolved
  interiors. `sum` counts remaining bits or disclosures as indicated
  by the metric. The order comparisons use every 128th record starting
  at index 63. The phase choices concern internal feedback cells.
* `*.overlap` uses 2,048 midpoints of equal-size ranges of the
  chronological trial list. A value of 5 in `lists` includes the
  initial domains. `bits` transmits only individual values. `both`
  retains horizontal and vertical intersections. `full` additionally
  retains joint intersections with the domains. `sum` is the total
  unknown cells over n records, `zero` counts records fully resolved,
  `correlated` counts contacts whose relation is stricter than the
  product of its unary projections. `reports` counts cumulative
  tuple projections including initial closure and all previous pins.
* `*.pack` counts the shared binary questions needed to encode
  exactly the recorded members. Use `min_size=0` for totals. Other
  rows give groups of sizes [m, 2m). `independent` charges each
  question to all its records. `questions` charges once per group.
  `assignments` includes consequences. `contacts` counts their
  incident factor updates too. `negative_groups` counts children
  with no kept descendants of a parent that still had some. This
  diagnostic uses outcomes only on the trial list.
* `complete`, `islands`, their traces and `prefixes` refer to known
  paths. Use `closure=1` for propagation after each question.
  `old125` returns to the oldest undecided cell when open equations
  exceed 125% of 2pw. `ends125` adds the terminal bits before scaling.
  `failed` means broken equations under the current default assignment.
  The signed entries in `E20.steps` are ±(1 + 10 × row + x), positive
  for live. Step −1 records the initial anchor and implications.
* `*.flips`, `*.degree`, `*.cubes`, `*.faces`, `*.distance`,
  `*.obstructions`, `*.corners` and `*.corner_check` concern
  literal changes and lookup of combinations in finite relations.
  Use the disjoint subsets of the physical population for the
  interpretation in the main note. `interaction` examines how far
  the effects of those edits predict membership.
* `*.seams`, `*.irregular` and `*.policy*` give the fixed and
  moving separator measurements. For the comparison in the note,
  select population lag, metric pairs, balanced, stride 1 and fee 1
  (fixed uses fee 0). Divide `charged_x16` by 16. A move costs the
  number of descendant records in the affected group.

## Can a global blacklist of small patterns work?

`E20.reuse` compares literal and functional observations with older
material. For two central columns at phases 5, 0, 3, 6, 20.09% of
the 1,185,275 outputs at depth 1,898 have a literal match in the
older, unrelated prefixes. Using signatures raises this to 49.84%.
The earlier range starts at 80 and ends at 1,834. Relatives under
the earlier prefix's 64-row ancestor are excluded. The signature
contains the four-bit mask for the sum of the next three inputs,
and the three-cell sum already known for the following period.
Where the target is still unknown, the mask gives the output as
a function of the new sum. The exterior has a smaller encoding.
This preserves the selected physical equations for arbitrary
remaining inputs. Queued search restrictions remain separate.

In `*.clauses` even a hindsight test using every absent assignment
of up to four of the 160 rolling bits covers just 10.49% and 11.80%
of rejected probe work. In `*.semantic` use one joint signature
per phase and column, including the halo, giving 88 sites. Missing
combinations on up to three sites compared with kept records of
the same family cover 76% and 90% of rejected work. But a random
reference subset of the same size also covers 62% and 84% while
flagging 61% and 84% of kept paths. A greedy classifier using the
`atom` features in `partitions40` trained on A flags 95.61% of B's
rejected work and 95.37% of its kept paths. Sample absence alone
is a poor reason to exclude a future.

A stronger control in `global.semantic` uses 24,423,323 E20 prefixes
at depth at least 24 with explicit 40-row descendants. Every queried
pair of site signatures occurs in that witness collection. Rules
excluding any missing triple could cover at most **0.71% and 6.18%**
of rejected work, or **0.094% and 1.19%** of costly rejected work
(at least 1,024 probe choices). The fraction for rejected work is
`(hit_work − hit_kept_work) / rejected_work`. This upper bound applies
to exclusions depending only on up to three of these sites and valid
for physical continuation by 40 rows. It says little about larger
proofs, additional premises or eventual return to blank.

## Reproduction and status at pause

From the repository root, the saved-table checks and viewer generator
need Python 3 and the earlier case and late-queue CSV files. The second
command rewrites the generated HTML and two charts.

```sh
python3 -B experiments/frontier/fragments/verify_results.py
python3 -B experiments/frontier/fragments/report.py
```

With the original local inputs, the full read-only measurement procedure
builds C++20 programs with OpenMP, checks the manifest, then writes
indexes and tables under a separate scratch directory. It defaults to
12 threads, accepts 1–16 and limits the large partition step to four.
Allow about 5 GiB of scratch disk in addition to the original inputs.
A second optional argument selects the result directory.

```sh
FRAGMENT_THREADS=12 experiments/frontier/fragments/run.sh build/fragment-audit
diff -qr experiments/frontier/search-results/fragments build/fragment-audit/results
```

The completed reproduction took 24 min 23 s on this host. All 129 files
from that batch matched byte for byte, including the separately
regenerated E20 timeline. The two pack and two overlap tables were
measured separately. The wrapper now includes those programs, the
timeline and the two cost-sample checksums. The combined wrapper was
syntax checked and has not been rerun since those additions.

The C++ checks include all 65,535 nonempty four-bit relations, every
local truth-table blocker, reconstruction of archived records from
feedback coordinates and agreement of the two single-cell propagation
implementations. The overlap program verifies the path condition for
all contacts, compares its unary limit against the independent closure
and checks retained tuples on every 64th sampled path. The grouping
program reconstructs every input and checks its counts. The saved-table
checker independently replays all 20,816 signed disclosures on E20
and cross-checks the earlier measurements. The browser controls were
exercised on a temporary copy of the viewer.

No production solver changes were made for this investigation.
At pause the replay had finished and there were no active command
sessions. The older suspended `verify-a11` terminal exited with
status 143. Its PID was gone when checked. The cause is unknown.
No verifier was restarted.
