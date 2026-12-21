# Experiments on adaptive return search

[Search, scope and completeness](../../ADAPTIVE_SEARCH.md) · [Cases](cases.csv)

## Reproduce the comparisons

Use Bash from the repository root on Linux. The scripts use only the
Python standard library and the neighboring boundary experiment tools.
The reference revision includes the previous implicit terminal join and
the three-row boundary sweeps. Compile both with the same native flags.

```bash
e=experiments/adaptive
d=$(mktemp -d)
mkdir -p "$d/base"
git archive aef9f05b6a71babb14c03bfb50dbc99d621e3989 Makefile src | tar -C "$d/base" -xf -
make -C "$d/base" -j4
cmake -S . -B "$d/build" -DCMAKE_BUILD_TYPE=Release
cmake --build "$d/build" -j4
ctest --test-dir "$d/build" --output-on-failure
bin=$d/build/rlife
python3 -B "$e/check.py" "$bin"
python3 -B "$e/check.py" "$bin" --full
```

The small physical-board checks can briefly use several GiB. The
reference search and the wider cases can use much more. The solver's
RSS cap is soft and the harness adds a separate address-space ceiling.
Run expensive cases individually on a host with spare RAM.

```bash
python3 -B "$e/measure.py" "$d/comparison" --binary "$bin" --reference "$d/base/rlife" \
  --cases o1,o2,o3,q1,q2,p3 --modes fixed,auto --threads 10 --repeat 3
python3 -B "$e/measure.py" "$d/engines" --binary "$bin" \
  --cases q1,q14,p7,p8 --modes rows,slices --threads 10
```

Each output directory must be new. The harness alternates method order,
uses a fresh process per observation, times wall seconds with a monotonic
clock and collects peak RSS via `wait4`. The command log includes SHA-256
binary digests and CPU affinity. It also keeps stdout, stderr, the final
status and any witness. A timeout kills the child and leaves the result
inconclusive. Do not treat the deadline as a measured time to decision.

| Mode | Executable and controls |
|---|---|
| `ordinary` | Reference with the ordinary single-row search for open cases |
| `fixed` | Reference with `--boundary-rows 3 --boundary-gap 3` for open cases, reference `--return-by` defaults for bounded cases |
| `three` | Reference with `--boundary-rows 3` |
| `probeN` | Reference with `--probe-returns N` |
| `auto`, `rows`, `slices` | New executable with the corresponding adaptive setting |
| `spanN` | New executable with adaptive slices and an explicit upper limit of N free rows |

In the case matrix `by` is a W position. Blank entries mean unbounded.
Widths use the solver's edge and padding conventions. The `o` group
compares open searches and `d` includes longer ones. The `q` and `x`
groups ask bounded questions of increasing cost. The `p` group exercises
witnesses and a bound just below a first return. The `b` group tests
when to switch from ordinary row choices to the implicit ending.

For Life 3c/8, the [spaceship search table](https://mail.conwaylife.com/wiki/LifeWiki%3ASpaceship_Search_Status_Page)
lists physical widths 11, 21 and 22 for asymmetric, odd and even searches.
The three next tests use twelve independent bits each. The physical
width is the full envelope over all eight phases. These choices also
allow a comparison with the [older LSSS runs](https://conwaylife.com/wiki/User%3ASokwe/Spaceship_searches)
at odd width 23 and even width 24. Their author marks those older
negatives as unreliable. The table guided case selection. It cannot
establish priority for a result.

| ID | Left edge | Solver width | Physical width | Question |
|---|---|---:|---:|---|
| d17 | bg | 16 | 12 | Any symmetry |
| d16 | odd | 14 | 23 | Mirror through a cell |
| d18 | even | 15 | 24 | Mirror between cells |

Cases d34–d51 use HighLife, B36/S23. The [HighLife catalogue](https://mail.conwaylife.com/wiki/OCA%3AHighLife)
lists orthogonal c/7 and 3c/7 as gaps in its collection of elementary
spaceship speeds. This motivated testing these two speeds. Catalogues
can be incomplete, and an exhaustive search in one strip says nothing
about the existence of a wider ship.

For slice runs, the cut list gives prefix height plus free rows for
each attempt, excluding the final blank window. Message and visit counts
refer to completed layers. In row runs, choices count explicit candidate
rows and joins count successful proofs of failure from a single time
phase. The `reordered` column counts choices of the later row in a
swapped pair that survived to the second decision, including pairs
that failed there. Early measurements used chronological order.
The units differ between engines. Compare wall time and RSS across
engines, and use the counters to explain work within an engine.

## Diagonal and glide searches

The [lattice matrix](lattice.csv) uses the same N and W conventions.
`diagonal=1` selects the diagonal geometry. The open cases ask for
exhaustion or a witness at any length. The bounded cases include
a pair of adjacent bounds for a diagonal odd glide, two orthogonal
ships with genuine glide symmetry, and shallow cases where slices win.

```bash
python3 -B tests/lattice_rows.py "$bin" --full
taskset -c 0-15 python3 -B "$e/measure.py" "$d/lattice" --matrix "$e/lattice.csv" \
  --cases all --binary "$bin" --modes rows,slices,auto --repeat 3 --threads 16 \
  --memory 2GiB --address-gib 8 --timeout 25
python3 -B "$e/report.py" --root "$d" lattice --counters choices,phase_trials,kept
```

`phase_trials` counts nonempty assignments of a whole physical phase
in short searches. These assignments exclude ghosts and count any
shared axis once. A search using this shortcut can have zero row
choices. The harness replays emitted phases in physical coordinates,
checks each glide after half a period and records the least period.
The C++ regression test also checks the row mapping, individual
transfers and whether known ships survive at every cut.

## Repeat a series

```bash
python3 -B "$e/controls.py" "$d/controls" --jobs 4
export THREADS=16 OMP_THREAD_LIMIT=16 OMP_NUM_THREADS=16
taskset -c 0-15 bash "$e/suite.sh" "$d" open support closing witnesses
python3 -B "$e/report.py" --root "$d/results" open support --counters choices,kept
```

Adjust the affinity mask to the machine. Other series are `orders`, `chains`, `strong`, `filters`, `near`,
`bounded`, `contexts`, `pressure`, `stretch`, `sharing` and individual long cases such as `d17`.
The latter allow 12 hours per process by default. Set `TIMEOUT` in
seconds to change this. [suite.sh](suite.sh) gives the exact cases,
time limits, memory caps and numbers of repetitions. Controls are
isolated copies of the source with one change each.

| Control | Change relative to the corresponding new engine |
|---|---|
| `ring` | Use just the ordinary rolling cycle, skipping the stronger local join |
| `one_step` | Use that join but forget the conditional lower rows after one step |
| `far_only` | Use the stronger local join only when more than 4p free rows remain |
| `forward` | Projected rows in order with only forward propagation |
| `chronological` | Keep bidirectional pruning on the first link, disable adjacent swaps |
| `adjacent` | Enable adjacent swaps, leave out the extra 3c/8 test |
| `one_lower` | Check the common lower row Q at 3c/8 but skip the test on N and U |
| `unrestricted` | Same as `at_zero`, omitting all tables specialized for the blank end |
| `two_rows` | Same as `at_zero`, keeping only the two-row ending tables |
| `at_zero` | Try the implicit single-phase ending only at zero free rows |
| `always` | Try it at every eligible distance |
| `no_context` | Keep the phase compatibility masks, omit the list of actual predecessor columns |
| `layered` | Do every join at the original horizontal position, disabling cross-position reuse |
| `regular` | Keep the normal probe schedule even when a block is likely to exceed the memory cap |
| `prior_transfer` | Earlier arithmetic for the same projected links, including enumeration of five-bit Y strings at 15 bits |

[report.py](report.py) checks that the measured queries agree with the
matrix and checks for conflicting positive and negative decisions,
including witnesses that also fit a wider or longer query. It prints
medians. A missing time indicates at least one inconclusive run. The CSVs
retain elapsed time and memory for these runs. Linux can charge the
child for memory inherited from the Python process before exec. Small
RSS readings can therefore reflect the launcher's footprint.

## HighLife 3c/7 with odd symmetry

The axis goes through bit zero of each row. The solver's width includes
two fixed background columns at the other end.

| Case | Full physical width | Free bits | Solver width |
|---|---:|---:|---:|
| d49 | 21 | 11 | 13 |
| d38 | 23 | 12 | 14 |
| d40 | 25 | 13 | 15 |
| d50 | 27 | 14 | 16 |
| d51 | 29 | 15 | 17 |

### Running and monitoring from a terminal

From the repository root on Linux, use the [launcher](highlife) in a
terminal independent of the coding session. It builds the native binary
if needed, copies it into the run directory and starts a detached search.

```bash
./experiments/adaptive/highlife start 29
./experiments/adaptive/highlife watch 29
```

The launcher takes the first 16 available logical CPUs, or fewer when
necessary. Width 29 uses 32 parts in sequence, no depth limit and a
7 GiB soft RSS cap. It saves the unfinished work every three minutes
of search and whenever you request a pause.
The parts can differ considerably in cost. The number completed does
not measure the fraction of work done.

| Command after `./experiments/adaptive/highlife` | Effect |
|---|---|
| `status 29` | Print the run state and latest log lines once |
| `watch 29` | Follow the log. Ctrl-C leaves the search running |
| `pause 29` | Request a save within the active part. Wait for `Stopped` |
| `start 29` | Start or resume from the last saved branches |
| `verify 29` | Audit an exhaustive negative or verify a saved completion |

The default run directory is `saves/highlife-3c7-odd29/`. It contains
`run.log`, `parts.jsonl`, the pinned executable and worker traces.
Keep this directory intact. The current checkpoint names a trace
containing the remaining branches and its SHA-256 digest. If the
process is killed, repeat `start 29`. An interruption before the
first save restarts the first part. Keep the terminal session or
host logged in if local policy kills background jobs on logout.
After a complete negative audit, `deepest.rle` holds the longest
recorded partial. A return stops the run early and is saved as
`parts.completion.rle` after checking all seven physical generations,
the translation, reflection and width. Use a different `ODD7_SAVEDIR` for a separate run.
Use the same directory, CPU set and executable for a restart.

The rate in millions of candidate rows per second is aggregated across
all workers. Recent rate spans about ten seconds. Workers report in
batches of 2²⁰ choices, so individual intervals fluctuate. Overall
speed includes table setup and branch reconstruction in each process.
Paused time and discarded attempts are excluded. The depth is a count
of flattened rows including the initial 14 blanks. Height rounds up
to a full group of seven. Reaching a reported partial depth such as
714 is not a stopping condition.

### Comparing implementations

The single-process command below leaves checkpoints disabled. See the
[general manager](../../README.md#long-searches) for restartable runs. Omit
`--return-by` to search at all lengths. The progress log shows the
deepest prefix reported so far. The final `deepest_prefix` includes
all workers' maxima, including branches between reports.

```bash
taskset -c 0-15 "$bin" llsss --threads 16 --adaptive-returns --phase-progress \
  --phase-timings --status-output "$d/w29.json" --rule B36/S23 \
  --left-edge odd --right-edge bg 3c7-f2b '@bg(17)'
```

To measure the cost of the same pruning decisions, build the
`prior_transfer` control and use `--modes prior_transfer,rows` with
[measure.py](measure.py). Both builds use the current table layout.
The control uses scalar words for two middle cells, enumerates strings
for three, computes both outer masks before joining and omits the
early restriction of high bits when enumerating the inverse.

For a shorter comparison on this host, [compare_odd7.py](compare_odd7.py)
times six complete parts of width 27 with alternating build order.
It checks the counts and maximum depth against the archived run.
These parts were chosen to finish in seconds and span several first
rows. The [measurements](profiles/high3c7_odd27_transfer.csv) cover
only those parts. Pass `--indices` with a comma-separated list of
zero-based part numbers to change them.

```bash
e=experiments/adaptive
d=$(mktemp -d)
make build/odd7
python3 -B "$e/controls.py" "$d/builds" --variants prior_transfer --jobs 4
src="$d/builds/prior_transfer/src"
g++ -O3 -march=native -DNDEBUG -fopenmp -std=c++20 -I"$src" \
  "$e/odd7.cpp" "$src/rlife/indexed_executor.cpp" -o "$d/prior"
taskset -c 0-15 python3 -B "$e/compare_odd7.py" "$d/measure" --prior "$d/prior"
taskset -c 0-15 python3 -B "$e/compare_odd7.py" "$d/reverse" --prior "$d/prior" \
  --indices 28,8,6,17,30,1
```

### Dividing a long run

[odd7.cpp](odd7.cpp) uses the same search, local constraints and work
distribution as the row engine. It specializes the query to this strip
and records one deepest prefix per part. [odd7.py](odd7.py) runs parts
sequentially, with all the specified workers on each. Its width
argument is the full physical width.

```bash
g++ -O3 -march=native -DNDEBUG -fopenmp -std=c++20 -Isrc \
  "$e/odd7.cpp" src/rlife/indexed_executor.cpp -o "$d/odd7"
taskset -c 0-15 python3 -B "$e/odd7.py" "$d/w21.jsonl" \
  --binary "$d/odd7" --threads 16 --width 21 --parts 4
taskset -c 0-15 python3 -B "$e/odd7.py" "$d/w27.jsonl" \
  --binary "$d/odd7" --threads 16 --width 27 --parts 32
python3 -B "$e/odd7.py" "$d/w21.jsonl" --rle "$d/w21.rle"
```

Repeating the same command after interruption skips completed parts.
Use one writer per file and keep the same binary and CPU allocation.
The first line identifies the query, executable digest, workers,
affinity and initial domain. Subsequent lines contain completed parts
and at most one unfinished part marked with `resume`.
The script installs each result by atomic rename after a clean child
exit and a check of the recorded prefix. Run without `--binary` to
audit an existing manifest. An incomplete file fails the final audit.
Each part takes every Nth supported nonzero first row in ascending
order, starting at its index. Each possible ship belongs to exactly
one part. A negative requires exhausting all parts.

Add `--interval 180 --progress` to save work within a part. In this
3c/7 geometry the DFS chooses rows in order, and each candidate list is
sorted. When a worker shares work, it gives away the entire untried
suffix of a list. The recipient owns that suffix exclusively. On a
save, record each remaining suffix as a prefix and its first untried
choice. A worker records the choice it has just taken before testing
it, then leaves it out of the trial count. Ancestors contribute only
suffixes still owned by that worker. The workers also drain the queue.

On restart the solver replays each saved prefix from the initial
domain and checks each choice, including the first untried one.
Earlier siblings cannot affect the result of extending a given row.
Both input lists used to extend it belong to other phases, and its
own list drops out of the child. This reconstructs the same untried
suffixes, including any transferred to other workers. Replayed steps
add time but no choices. A missing or damaged checkpoint trace stops
the run without writing a negative result.

The audit rebuilds the initial domain in Python. It reads a free lower
row one bit at a time, keeps all possible outputs for each overlapping
pair and propagates those sets around the four explicit phases. It
also checks the partition, repeats the HighLife equations on the
recorded prefixes by direct neighbor counts and compares combined
counters with any saved single-process result. Checking the interior
of every subtree requires rerunning it.

The optional RLE shows the seven phases of a partial, left to right.
A prefix of h flattened rows includes 14 initial blanks. The montage
contains `ceil(h/7)` rows. The final group can be incomplete, and
cells beyond the cut are unknown. The script decodes its own RLE
and checks all seven panels against the saved row values.

## Correctness checks

Run `make build/odd7` followed by
`python3 -B experiments/adaptive/check_odd7.py` to exercise a pause,
one-second checkpoints, a timed-out restart and damaged files at
width 21. The recovered search must match the unsplit d49 run.

Run `"$d/build/boundary_regression" --all-middle` for an exhaustive
local HighLife check. It enumerates U and both free ends of Y for
each pair of middle equations. It then checks the projected answer for
every single left and right assignment and every requested output
at gaps of one, two and three cells. The ordinary regression covers
each input on either side once and tests whole rows as well.

[check.py](check.py) uses the [physical oracle](../boundary-relations/physical_oracle.py)
to enumerate every possible initial board for six small first-return
queries. It also compares unbounded results with breadth-first search
on literal rolling windows, including cycles. The full run adds 4,096
generated finite problems, [extra positive examples](examples.csv)
found in a rule scan, and wide embeddings of narrow ships. Every emitted
RLE in these checks is decoded and evolved on the whole plane.

The wider Life tests also have a separate differential check. Choose
the number of independent row bits at compile time.

```bash
g++ -O3 -march=native -std=c++20 -Isrc -DWIDTH=12 "$e/projected_check.cpp" -o "$d/projected_check"
"$d/projected_check" 4096 499
```

[projected_check.cpp](projected_check.cpp) walks actual 3c/8 search
branches. At sampled cuts a separate Life evaluator counts live cells
in four-bit lanes and tries all possible lower rows (4,096 at width 12). It rebuilds
all eight domains from the last two known rows in each phase, including
the intermediate cut of a reordered pair. Forward support gives an upper
bound on the surviving values. For the lower bound, start with
bidirectional arc consistency. Where 3c/8 removes additional values,
the checker enforces consistency on triples crossing a wrap, then on
pairs of physical rows at each nonwrapping phase. The `joined` count
reports how often ordinary one-row consistency could not explain the
trimming. Every explicit domain and every rejection must respect the
bounds. Sampling is a differential test. The exhaustive search runs
separately in the solver. Use `-DHIGHLIFE` to check B36/S23,
`-DPERIOD=7 -DJUMP=2` for 2c/7 or `-DPERIOD=7 -DJUMP=3` for 3c/7.
Run `python3 -B "$e/cut_orders.py"` to enumerate the legal orders for a
block under different limits on consecutive eliminated rows.

The [four-cell T](three-eighths.rle) is a separate 3c/8 test. Its
non-totalistic rule was obtained by choosing small successive physical
boards, assigning the result of each neighborhood up to rotation and
reflection, and rejecting contradictory assignments. Run
`python3 -B experiments/adaptive/three_eighths.py` to enumerate the 512
possible phase-zero masks through W=55 on the odd width-five strip.
Exactly one returns. Both engines must fail at 54 and succeed at 55.

## Standalone all-length checks

[verify_strip.cpp](verify_strip.cpp) is an independent check. Its only
dependencies are a C++20 compiler and OpenMP. It explores whole physical
rows, keeps all p domains, and uses no mirror pruning, cycle pruning,
projected links or ending heuristic. It stores the image of every pair of
whole rows by trying every possible third row. At width 12 this table
alone takes 8 GiB. Reduce `WIDTH` or use a host with sufficient RAM.

```bash
for b in 11 12
do
  g++ -O3 -march=native -fopenmp -std=c++20 -DWIDTH=$b "$e/verify_strip.cpp" -o "$d/verify$b"
  taskset -c 0-15 "$d/verify$b" bg 16 512 > "$d/bg$b.txt" || break
done
python3 -B "$e/profiles.py" --compare "$e/profiles" "$d/bg11.txt" "$d/bg12.txt"
```

The program accepts `bg`, `odd` or `even`, a thread count and a cutoff.
Compile with `-DHIGHLIFE -DPERIOD=7 -DJUMP=3` for HighLife 3c/7, or
use `-DJUMP=1` instead for c/7. The default is Life 3c/8. Use
`-DB36S245` for B36/S245. The verifier supports coprime k,p at periods
7 through 9, with 0 < 2k < p and 6 to 12 free bits. For example, the
following command checks 3c/8 with odd symmetry at physical width 19.

```bash
g++ -O3 -march=native -fopenmp -std=c++20 -DB36S245 -DWIDTH=10 \
  experiments/adaptive/verify_strip.cpp -o build/verify-odd19
build/verify-odd19 odd 4 1024
```

To check continuations of a particular partial, append `--window`
followed by exactly 2p decimal row masks, oldest first. This mode
assumes the earlier activity and reconstructs the domains from the
given rows alone. The next choice may be blank. The cutoff and
reported depths include the supplied 2p rows. A `window empty`
result rules out a continuation of this boundary only. The
[even-20 example](../frontier/exchange.py) checks a shared window
from two partials and also exercises a known ship's closing rows.

The cutoff counts unrolled rows **including** the initial 2p blanks.
At a cut h keep a set for each row from h through h+p−1. For every index
i, the necessary equation is

    F(row[i−2p], row[i−p], row[i]) = row[i−p+k].

For the first p−k unknowns the right side is already assigned. For
these rows also require support for the result at i+k, allowing any
lower neighbor. For the other k unknowns the equation links two
members of the ring directly. The program deletes values without a
supporting predecessor. It splits at h=2p+3 and recomputes each worker's
three-row prefix. A job that has tried 2²⁰ choices yields the rest of
its work. At each level it saves the path and the first untried row
value for the next round. The sets are deterministic and traversed in
increasing order, so these jobs partition the untried choices exactly.
Replay does not add to the depth counts. A branch dies only when a
necessary set is empty.

Any finite spaceship would have a first nonblank row, which can be put
at index 2p since k and p are coprime. Appending background forever
would then produce valid prefixes through **every** cutoff. If no
prefix reaches a given cutoff, the strip is empty at all lengths.
Reaching the cutoff gives `inconclusive` and exit code 1, even for an
apparently blank tail. Exit code 0 with `empty` establishes the
refutation. This is a different question from requiring a blank return
by a certain W.

The program compares its bit-parallel rule with direct neighbor
counts and checks inverse masks at sampled row pairs before the search.
[profiles.py](profiles.py) checks the split, depth counts and totals.
With `--compare DIR` it checks every level against a previous run in
`DIR`, ignoring timing and worker count. The profiles are reproducible
counts. To verify that no branch was omitted, rerun the enumerator.
