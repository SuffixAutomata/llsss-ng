# Experiments on general representations

The [overview](../REPRESENTATION.md) interprets the measurements.
All raw results are under [search-results/representation](../search-results/representation).
The C++ tools use fixed archived inputs. No command here starts a
spaceship search or modifies a checkpoint. Paths in commands below
are relative to the repository root.

The [interactive companion](../search-results/representation/explorer.html)
works directly from disk. Its six views cover staggered phases, the
cost of a fixed order, selection across breadth layers, a bounded
pass using [hidden row counts](WEIGHTS.md), the
[routes still accessible](GRID.md) after repeating the pass and
[the cost of giving each family a turn](TURNS.md).
The page contains its data and uses no network.

## Check the published results

Only Python 3.10 or newer and the repository files are needed for the
following command. Leave Python assertions enabled.

~~~sh
python3 -B experiments/frontier/representation/verify.py
~~~

The [checker](verify.py) reads 171 CSVs, 158,501 data rows, plus the
explorer. It checks sizes and inequalities, reconciles the accounting
across independent tools, verifies all 88 potential certificates for
optimal phase motion, and recomputes the 486 finite schedule prices.
It also enumerates all orders for the width lower bounds, checks
selected private-rectangle certificates and checks that the embedded
viewer matches the data. The [weight checks](verify_mass.py) recompute
the next-row distribution at the saved A cut using literal cellular
updates, check the integer budgets and verify the overlapping windows
on seven ships. The [checks on saved paths](verify_volume.py)
reconcile scores for 20,966 tips with later descendants, 567
combined scheduling tests, 150 interval passes and 450 bounds on
later rosters. They also enumerate 18,720 offset combinations on
small trees. The [group checks](verify_turns.py) compare costs to
the original trial and probe totals, test the grouping against
lexical order and check the bounds on allocating missing costs.
These checks use the published tables and small
repository files. The original archives are needed to regenerate
all the measurements.

## Data and scope

See the [archive inventory](../fragments/README.md#inputs) and its
[checksums](../fragments/INPUTS.sha256). The large scratch inputs are
local. Family A at block 7,986 record 54 follows the B36/S245 3c/8
even-20 ship. Family B at block 7,927 record 243 was selected as a
costly outlier in that same checkpoint. These two families supply
a 16-row seed, five incoming domains
and a lower bound, then a lexically ordered list of accepted 24-row
paths. Each path has a saved 40-row probe cost, outcome and budget
flag. The probe used chronological order, Standard joins and an 8,192
trial limit. The automatic frontier policy can do different work.

`record.cpp` recovers only the path to each recorded trial and
replays its probe with the ordinary projected cycle. It checks every
outcome and cost and refuses to try even one option past the archived
count. The file `*.nodes` in local scratch is a preorder array of
40-byte frames, including probe starts. Directly rejected row choices
have no child frame. A successful 40th row terminates the probe without
a frame. The cost includes every attempted row in the whole subtree.
`*.lists` interns sorted row lists by full equality. Scratch is local
little-endian, built with GCC on x86-64. The CSV counts are portable.

`census.cpp` sorts the 160 literal bits in reverse row order and
compares exact common suffixes. The first occurrence is the one with
the smallest preorder index. The failed population includes only
fully discharged subtrees with no residual lexical restriction.
`outermost` and `covered` count maximal later occurrences and their
choices. They avoid double counting nested subtrees. For short keys
these are counterfactual counts assuming every hit is useful. No
lookup time, eviction, or requirement that a previous occurrence was
itself evaluated is charged. The domain tests add all five list IDs
to the last 11 rows and optionally the remaining probe depth.

The supplied ship reaches family A at flattened active row 1,882,
after accounting for the 16 leading blank rows. Its next 24 rows
match zero-based trial **817,249**. That trial used 3,276 choices to
obtain a 40-row witness. The witness need not be that ship's own
continuation.

## Reproduce the measurements

The [driver](run.sh) runs one stage at a time. It recompiles its C++
programs and writes executables, scratch files, logs requested by the
caller and regenerated results under `REPRESENTATION_DIR`. Its default
is `build/representation`. Use a fresh directory for a clean rerun.
An individual stage can replace files in that directory. The reference
tables in the repository are left alone.

### Without the large local archives

The following uses the seven included [RLE files](../ships/) and
standalone combinatorial checks. It regenerates flattened rows from
the RLEs. The two live-support tests use different coordinate systems.

~~~sh
src=experiments/frontier/representation
export REPRESENTATION_DIR=build/check-representation
REPRESENTATION_THREADS=4 bash "$src/run.sh" standalone ship_weights
~~~

This covers [geometry](GEOMETRY.md), [live support](SUPPORT.md),
the direct phase decoder's dependency order, the small interruption
tests including [interval splits and restarts](grid_check.cpp),
the nonmonotonicity example and the small Boolean matrix oracle.
The second stage uses the regenerated rows and one included
seed to compute [physical extension counts](WEIGHTS.md) on known
paths. Together these run in a few minutes on the original machine.
To regenerate the local page using only the published measurements,

~~~sh
src=experiments/frontier/representation
python3 -B "$src/explorer.py" experiments/frontier/search-results/representation
~~~

This last command rewrites `explorer.html` with the current template
and data. The initial verification command checks it without writing.

### With the archived data

The full replay was developed on little-endian x86-64 Linux with
GCC 16.2, C++20, OpenMP, Python 3.14, NumPy 2.4 and AVX2. The scripts
use Bash, `awk`, `sha256sum` and standard command-line tools. The
generic compression control links `liblz4.so.1` and `libzstd.so.1`
by filename. Its byte counts can depend on the library version.
The full scratch area takes about 17 GiB beyond the existing inputs.
Allow extra working space and ample RAM for the larger graphs. The
test machine has 64 GiB. The driver defaults to eight CPU workers,
accepts 1 through 16 and sets numerical library thread counts to one.
The component spectra use at most eight concurrent Python workers.

1. The [source map](../fragments/sources.tsv) names 21 files under
   `build/wave`. The same directory must contain `check-7986-54.trials`,
   `check-7927-243.trials` and the corresponding `lag4-…--1.bin`
   files. These are archived inputs from [the earlier experiments](../LATE.md).
   The `inputs` stage checks the relevant non-CSV, non-ship entries
   in [the manifest](../fragments/INPUTS.sha256), including two small
   [seed files](../search-results/engine/late/). The `weights`
   stage also reads the original [choice totals](../search-results/engine/late/replay.csv)
   to bound work on unrecorded branches.
2. The matched replay comparison additionally reads the 14
   `benchmarks/frontier/even20/*.frontier` files listed in the
   [replay checksums](../search-results/engine/replay/inputs.sha256)
   and the [stored consistency, family and child tables](../search-results/engine/replay/).
   [value.py](value.py) verifies those input files as it reads them.
3. The local binary inputs and the generated multi-gigabyte indexes
   are excluded from the published result tables. A missing input
   is a reason to use the standalone or table checks. No automatic
   fallback runs a search.

~~~sh
src=experiments/frontier/representation
export REPRESENTATION_DIR=build/check-representation
export REPRESENTATION_THREADS=12
bash "$src/run.sh"
~~~

The complete driver checks rebuilt tables against the reference set,
including row order and integer fields. It skips elapsed times and
allows a small tolerance on floating values. There is no elapsed-time
test for a speedup. Example checks on the fresh build include
unpacking O25 h28 with the incoming predictor in 3.35 s, compared
with 3.31 s in the published run. For the full ring the times were
47.09 s and 46.87 s respectively. These are in-memory measurements.

The 12-worker verification took 43 min 33 s from a fresh scratch
directory for the initial 168 tables. After adding the three
group and cost tables, rerunning `weights volumes explorer verify`
in that directory took 4 min 18 s. All 171 tables agreed under
the comparison above. The regenerated page was byte-identical.
The second time includes recomputing earlier tables in those stages.

For a separate comparison of regenerated results,

~~~sh
python3 -B experiments/frontier/representation/verify.py \
    "$REPRESENTATION_DIR/tables" experiments/frontier/search-results/representation
~~~

### Select stages

Pass stage names as arguments to run a subset in that order. The
driver assumes prerequisites are already present when stages are
skipped. For example, the following rebuilds the verified offline
archive encodings from the 21 local files.

~~~sh
REPRESENTATION_THREADS=8 bash experiments/frontier/representation/run.sh storage
~~~

| Stage | Useful result and programs | Related notes |
|---|---|---|
| `standalone` | Phase schedules, small exact cases, grid arithmetic and the two ship checkers | [Geometry](GEOMETRY.md), [support](SUPPORT.md), [restarts](GRID.md#checks-and-implementation-decision) |
| `ship_weights` | Count explicit and hidden assignments along each ship from `standalone`, then price blocks of 8 to 40 rows | [Row probabilities](WEIGHTS.md#why-use-short-blocks) |
| `inputs` | Check hashes and build the five union trees under `index/` with [import.cpp](../fragments/import.cpp) | [Provenance](../fragments/README.md#inputs) |
| `probes` | Reconstruct both record tapes, intern lists and measure domains, using the ship rows | [Failure proofs](PROOFS.md) |
| `weights` | Compare counters and orders, price paths from `probes`, check encoded endpoints with [grid_tape.cpp](grid_tape.cpp), measure unscored suffixes and early stops | [Bounded pass](WEIGHTS.md#a-bounded-first-pass-that-can-be-resumed), [intervals](GRID.md), [turns](TURNS.md) |
| `predictions` | Mark tips and bound trajectories, rank groups and price probe stops on the tapes, indexes and smaller replay files | [Approximate priority](APPROX.md) |
| `volumes` | Count extensions along the tips and their descendants using `inputs` and `predictions`. Analyze the rankings and paths with [motion.py](motion.py), [passage.py](passage.py) and [grid_archive.py](grid_archive.py) | [Count by job](VOLUME.md), [saved routes](GRID.md#across-the-breadth-first-queue) |
| `lineage` | Link the marks along exact prefixes and propagate selection and tie bounds | [Repeated selection](LINEAGE.md) |
| `scheduling` | Use the tapes, trial features, reference and matched child records | [Deferred choices](TRIAGE.md) |
| `proofs` | Suffix census, premise tracking and lookup of earlier guarded proofs on the tapes | [Failure proofs](PROOFS.md) |
| `filters` | Test approximate reachability on the tapes and estimate the feedback threshold | [Positive closure](REACHABILITY.md) |
| `strips` | Restore local questions and test interval certificates and code sizes | [Three transfers](STRIPS.md) |
| `languages` | Compile the trial and physical parent files, price orders and products | [Residual relations](LANGUAGES.md) |
| `ranks` | Independent tests of interfaces on those same path sets, including 48 actual diagrams and 234 spectra | [Approximate rank](APPROX_RANK.md) |
| `cuts` | Analyze shapes, preimages, policies and retained phase links on the archived paths | [Order prices](CUTS.md) |
| `neighborhoods` | Incidence graphs, following successful trials and testing witnesses on the tapes | [Mobility](MOBILITY.md) |
| `lists` | Recover constraints using the index, probe features and tapes, then compare known descendants | [Reconstruction](REBUILD.md) |
| `storage` | Three stream encodings, all 63 full round trips and [filesystem tests](archive_test.py) on A12 | [Queue encoding](QUEUE.md) |
| `generic` | Whole-file and block compression controls on the same sources | [Compression](QUEUE.md#how-much-can-an-ordinary-compressor-recover) |
| `explorer` | Build the page from `standalone`, `cuts`, `lineage`, `ship_weights`, `weights` and `volumes` tables | [Template](explorer.in) |
| `verify` | Check all tables, the embedded page and agreement with the reference results | [Checker](verify.py) |

The filename starts with `A.` or `B.` for the two late families.
`all`, `lag` and `kept` denote T, L and K. A table about one file
in the checkpoint series uses its series name and tag from the map.
In the older matched replays the letters A, B and C instead identify
three smaller samples. Keep those separate when interpreting results.
For packing a **copy** of a single supported checkpoint, see the
[standalone CLI and limitations](QUEUE.md#running-the-offline-archive-tool).
