# Reproducing the boundary experiments

[Results and recommendations](../../BOUNDARY_SEARCH.md) · [Algorithm details and proofs](ALGORITHMS.md) · [Other graphs](OTHER_GRAPHS.md) · [Original four-row experiment](../../BOUNDARY_RELATIONS.md)

Work from the repository root in Bash. The test scripts use only the Python 3 standard library. The timing harness uses Linux `wait4`, `SIGALRM` and `RLIMIT_AS`. Run it on an otherwise idle machine. Several cases allocate gigabytes. The solver's `--max-memory` is a soft limit, so choose a host with spare memory above it.

## Run one search

```bash
e=experiments/boundary-relations
d=$(mktemp -d)
cmake -S . -B "$d/cmake" -DCMAKE_BUILD_TYPE=Release
cmake --build "$d/cmake" -j4
ctest --test-dir "$d/cmake" --output-on-failure
"$d/cmake/rlife" llsss --threads 20 --rule B3/S23 --left-edge odd \
    --probe-returns 12 --return-strip 3 --phase-timings --status-output "$d/result.json" \
    --partial-output "$d/ship.rle" c4-f2b '@bg(16)'
cat "$d/result.json"
```

In the measured run the final probe used cut 33 and twelve free rows. [witness.py](witness.py) evolves the RLE phases on the whole plane, recovers the flattened half-strip and independently enumerates all 4,096 possible fillings of each free column with its two right neighbors fixed.

```bash
python3 -B "$e/witness.py" "$d/ship.rle" 16 33 12
python3 -B "$e/witness.py" "$e/life-c4-odd-12.rle" 12 69 10
python3 -B "$e/witness.py" "$e/life-c4-odd-16.rle" 16 33 12
python3 -B "$e/witness.py" "$e/highlife-c4-odd-14.rle" 14 45 10
python3 -B "$e/witness.py" "$e/life-c4-bg-25.rle" 25 29 16 --left bg
```

### Reproduce the two possible return heights

The [B3/S35 example](../../BOUNDARY_SEARCH.md#a-probe-can-find-a-different-ship) illustrates the order of witnesses. First verify the stored RLEs and exhaust both physical starting phases. Phase 0 has 25 bits and this bit-parallel calculation can use about 1.5 GiB. Phase 1 alone needs only 20 bits.

```bash
PYTHONPATH="$e" python3 -B - <<'PY'
from pathlib import Path
from physical_oracle import enumerate_boards
from montage import verify
for name, h in [('first', 15), ('later', 17)]:
    path = Path('experiments/boundary-relations') / f'b3s35-{name}.rle'
    print(verify(path.read_text(), 'B3/S35', 1, 2, 7, 'odd', False, h))
for phase in (1, 0):
    bits, counts = enumerate_boards('B3/S35', 1, 2, False, 7, 'odd', 17, maximum=25, phase=phase)
    assert counts == {15: 1, 17: 3}
    print(bits, counts)
PY
```

Launch the solver checks from a fresh Python process so they start with a small resident set. Both builds gave 126 bounded negatives, 111 returns at 15 and 15 at 17. The test permits any physically valid return in range.

```bash
PYTHONPATH="$e" python3 -B - "$d/cmake/rlife" <<'PY'
from collections import Counter
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
import json, sys
from terminal_oracle import run
case = ('B3/S35', 1, 2, 7, 'odd', 'bg')
results = Counter()
with TemporaryDirectory() as tmp:
    work = Path(tmp)
    for h, g, rows, probe in product(range(12, 18), range(7), (1, 2, 3), (None, 2)):
        run(sys.argv[1], work, case, False, h, 15 if h >= 15 else 0,
            variant=(rows, 0, 0, g), probe=probe)
        data = json.loads((work / 'status.json').read_text())
        if data['completion']:
            assert data['height'] in (15, 17)
            results[data['height']] += 1
        else:
            results[data['reason']] += 1
print(results)
PY
```

## Compare builds

The original comparison used two native Make builds. Pin both revisions because the control builder below matches source fragments from the boundary experiments. For measurements of the subsequent adaptive return search, see [the adaptive experiments](../adaptive/README.md).

```bash
mkdir -p "$d/old" "$d/new"
git archive b3e98b4593cd6369c60c6929726664ce2cd22593 Makefile src | tar -x -C "$d/old"
git archive aef9f05b6a71babb14c03bfb50dbc99d621e3989 Makefile src | tar -x -C "$d/new"
make -C "$d/old" -j4
make -C "$d/new" -j4
g++ -O3 -DNDEBUG -march=native -std=c++20 -Wall -Wextra -Wpedantic -I"$d/new/src/rlife" \
    "$e/width_graph.cpp" -o "$d/width_graph"
python3 -B "$e/controls.py" "$d/new" "$d/controls"
```

The [control builder](controls.py) rewrites copies of the terminal or boundary translation unit and its private tables, then links the same other native objects. It checks that each source replacement has exactly one match. Use a fresh output directory. For a smaller build append `--only signature mirror` or any other list of desired controls. The resulting executables live at `$d/controls/NAME/rlife`. Use the controls only on the inputs described here. For the general CLI use the ordinary Make or CMake build.

The original five local checkpoints live outside version control. Use the first of these alternatives to verify those files. If absent, use the second to generate equivalent search states elsewhere. Serialized job paths can change the resulting bytes.

```bash
c=benchmark-artifacts/checkpoints
python3 -B "$e/checkpoints.py" "$c"
```

```bash
c="$d/recreated"
python3 -B "$e/checkpoints.py" "$c" --create "$d/old/rlife"
```

[suite.py](suite.py) defines each group and its exact flags. It calls [benchmark.py](benchmark.py), whose `CASES` dictionary lists all workload parameters. A case specification is `id`, `id:W` or `id:W:width`. For example `4:24:240` uses case 4 with W position 24 and width 240. In an open search the W field is ignored.

```bash
suite=(python3 -B "$e/suite.py" --old "$d/old/rlife" --new "$d/new/rlife" \
       --graph "$d/width_graph" --controls "$d/controls" --checkpoints "$c" -o "$d/runs")
"${suite[@]}" fresh hard resume
"${suite[@]}" open miss bound gap gap_long pairs triples
"${suite[@]}" cyclic wide wide20 schedule larger ablation
"${suite[@]}" cuts sharing sharing_big phase phase_big transfer
"${suite[@]}" decision budget budget_end mixed
"${suite[@]}" compatible cycles_base deeper long_bounds
"${suite[@]}" reflected reflect_big reflect_hit highlife
"${suite[@]}" asymmetric open25 no_share
"${suite[@]}" high_bound learn learn_open long_phase room
"${suite[@]}" room23 room25 middle16
"${suite[@]}" high_open learn_control compact25 cache masks
```

Each group needs a new output subdirectory and retains raw stderr, stdout, status files, commands, executable hashes and a CSV. Omit groups as desired. To run a smaller experiment directly, for example, use

```bash
python3 -B "$e/benchmark.py" -o "$d/small" -r 3 -c '1 4' --exact \
    -v "original=$d/old/rlife" -v "three=$d/new/rlife --boundary-rows 3"
```

For a complete run, export all individual observations with the first command below. For partial runs add `--groups fresh hard` or a similar list. The second command reads the [published measurements](runs.csv) without running the searches.

```bash
python3 -B "$e/summarize.py" "$d/runs" --export "$d/runs.csv"
python3 -B "$e/summarize.py" "$e/runs.csv"
```

### What the measurements mean

The main [trial data](runs.csv) cover 50 groups and 800 processes. Of those, 275 returned a ship, 49 exhausted the search, 172 ruled out a return through the given bound, and 271 reached an ordinary halt. The other 33 stopped on a memory cap or timeout. Each of the 275 completions passed the independent physical check. The summary checks the executable hash per build, trial counts, milestones, and consistency of existence and nonexistence results across widths and horizons.

- `resume` times exactly one step from the old checkpoint. Use `row_s` for the solver's row timer, `wall_s` for the whole process including load and initialization. `fresh` and `hard` use whole-process time through the corresponding halt, exhaustion or first return. `ablation` compares this tree's ordinary default with two-row extension.
- `open`, `miss`, `larger` and `schedule` give no length hint to the solver. `bound` asks for existence through a finite W position. `gap`, `gap_long`, `pairs` and `triples` add necessary conditions and can change the frontier. `cyclic` uses a ten-second process timeout. `wide` uses one worker, `wide20` uses twenty. The standalone graph is single-threaded.
- `cuts` varies the number of free rows. `sharing` disables horizontal suffix reuse in one variant, while `sharing_big` tries forcing it on larger graphs. `phase` compares whole phase products with enumerated columns and weaker forms of one-column lookahead. `transfer` tries one fixed probe interval on six more open problems. The process limits for `miss` and `transfer` are respectively 50 and 15 seconds. Treat any `timeout` or `memory_cap` outcome as inconclusive.
- `decision` measures the complete ordinary prefix through three of the negative bounds in `bound`. `budget` and `budget_end` apply the same 1 GiB soft cap to ordinary extension and terminal joins on three other negative bounds. The soft cap may be exceeded within one step.
- `cycles_base` uses the same one-worker, ten-second budget as `cyclic`, with the rolling cover off. `compatible` adds the old-column compatibility test in the `signature` build. `join_excluded` counts skipped visits in that build. `deeper` and `long_bounds` are two-trial finite queries with longer bounds and time limits of 180 and 300 seconds respectively. `mixed` combines the edge and gapped-row tests.
- `reflected` compares the ordinary join with a meet in the middle on two-blank-edge searches. `reflect_big` and `reflect_hit` add the gap and edge filters. The latter widens the bound from 23 to 25 columns, enough for the previously verified width-16 odd ship. `highlife` gives the earlier HighLife timeout a longer run with both filters and probes.
- `learn` compares the three-row sweep with two versions of precomputed adjacent-pair tables. `learn_open` combines the cheaper table with edge checks and probes. `long_phase` uses the regular twelve-row join as a control for the larger phase alphabet at 12, 14 and 16 free rows. `room` gives the `signature` build a larger workspace on the two cases that needed retries. The limit per layer changes from 16 to 64 million emitted records and from one to six billion visits. The cumulative limit on retained records doubles each corresponding layer limit.
- `asymmetric` tries the 16-row ending on Life c/4 with blank edges. `open25` tries probes every ten W positions with the same alphabet. `no_share` turns off sharing across positions on the smaller reflection tests. `room23`, `room25` and `compact25` compare doubling the retained-record budget with reducing the records after their last use. `middle16` tests the reflection algorithm with 16 free rows. `high_bound` and `high_open` test bounded and open HighLife searches beyond the 15-second transfer limit.
- `learn_control` compares the learned pair table on and off while forcing both probes to use separate layers. Its joint build uses the same two objects as the individual controls. Building `--only walks_layered` also builds the two prerequisite controls.
- `cache` tries a 4,096-entry negative cache per worker and layer. `cache_hits` and `cache_writes` count reused and newly stored failures. `masks` compares the ordinary search, an adjacent-phase test, the older-column compatibility test and both tests together. `join_blocked` counts early rejections of nonempty phase matrices after restricting both arguments. `join_excluded` counts the older-column rejections, which are tried first.
- The harness alternates program order on successive repeats. All timed solver runs use BCAF, stop on completion, disable saves and partials, and enable phase timings. `--exact` checks the stop reason, flattened height, total nodes and all numeric leaf and arc counts at every reported height against the first ordinary run. This checks aggregate counts. Independent small instances test the existence claims.
- `rss_mib` is the high-water mark for the whole process, from status when available and otherwise from `wait4`. `peak_nodes` and `peak_edges` are maxima over **reported** rows. Intermediate levels can be absent in a joint step. An exhausted row itself has no live graph. A timeout records the last visible row and is inconclusive.
- `end_s` and `terminal_s` are cumulative times in the end-tag and terminal join phases, respectively. `queries` records each join as `cut+free->target` with all three quantities in flattened rows. The target also includes the final blank window.
- `height` is the flattened result position. For a negative bounded join it is the prefix at which the proof finished. `cut` is `frontier_height` for the terminal modes. `mode` lists the successive joins. `limited` counts attempts that triggered the fallback. `join_states` counts new suffix messages, `join_visits` counts old triple/message combinations examined, `join_emitted` counts raw outputs before deduplication and `join_reused` counts combinations skipped using an earlier position. These sums cover all **reported** layers of all probes. They are neither peak live sizes nor counts of ships.
- `phase_populations` comes from [montage.py](montage.py) after the timer. It uses the physical extent of each phase, undoes the 16-column separators and evolves the actual totalistic rule on an unbounded plane. A successful return must translate by the requested displacement after one period. `dropped` is the sum of old vertices excluded by the rolling cover.

### How many distinct products occur?

The `boxes` control forces a position-dependent join. It measures the union of phase products after ordinary equality deduplication at each horizontal position. These are diagnostic runs. Do not use their elapsed times for the solver comparison.

```bash
python3 -B "$e/benchmark.py" --threads 5 --goal return -c '7:82 13:53 16:55 5:65 8:75' \
    -o "$d/boxes-data" -v "boxes=$d/controls/boxes/rlife"
python3 -B "$e/boxes.py" "$d/boxes-data" > "$d/boxes.csv"
diff -u "$e/boxes.csv" "$d/boxes.csv"
```

Each row of [boxes.csv](boxes.csv) is a layer. `domains` counts distinct phase products and `patterns` distinct pairs of product and concrete column. These two counts ignore old histories. For the other counts, group messages by the same old leaf, concrete column and witness bit. `multiple` counts groups with more than one product. `dominated` counts products contained in some other product in that group. `exact_savings` counts the number of messages saved if every group whose union is a single product is reduced to one message. `unsafe` counts groups where this would introduce new assignments. `incidences` sums individual product sizes. `assignments` counts their union inside each group. `envelope` counts assignments in the product of the phase-wise unions. `enumerated` counts example unions cross-checked by generating and sorting the actual columns.

## Independent checks

[rolling_oracle.py](rolling_oracle.py) uses explicit tuples of the last `2p` complete rows and a separate Python neighbor counter. [rolling_cases.csv](rolling_cases.csv) and [rolling_stress.csv](rolling_stress.csv) give the expected outcomes, counts and search depths. The script recomputes these before testing the solver. For two reflecting boundaries it checks the physical phases on the corresponding periodic strip.

[terminal_oracle.py](terminal_oracle.py) uses this oracle for coprime orthogonal instances, tests bounds just before and at the first hits, and varies the cuts, worker counts and filters. Extra instances include glide reflection, diagonal motion and multiple subtiles. They use the original solver for the comparison and an independent check of each physical phase for positive answers.

[The rule-family check](family_check.py) tests complete sets of survival counts in two small geometries. For each case it uses the physical enumeration below from every phase, then compares a three-period ending with shorter joins, probes, gap and rolling cover. On each positive problem it also checks the first possible return and the immediately preceding bound with a zero-free-row join. In [the data](family.csv), `first` is zero on a negative query. `join` and `probes` give the returned W position or the stopping reason. Run with `-j 1` to reduce concurrent subprocesses.

[physical_oracle.py](physical_oracle.py) independently enumerates all starting boards on small physical supports. Its [histograms](physical_boards.csv) count solutions at the first bound that contains each solution. The largest tested bound in each row is `goal + 1`. `--rotate` repeats the count from every physical phase and checks equality. `initial_bits` and `other_phase_bits` record the numbers of independent starting cells in the corresponding boxes.

```bash
for opts in '' '--stress' '--strips' '--stress --strips'; do
    python3 -B "$e/rolling_oracle.py" "$d/new/rlife" $opts
done
python3 -B "$e/terminal_oracle.py" "$d/new/rlife" --reference "$d/old/rlife"
python3 -B "$e/terminal_oracle.py" "$d/new/rlife" --probes
python3 -B "$e/physical_oracle.py" "$d/new/rlife" --rotate > "$d/physical_boards.csv"
diff -u "$e/physical_boards.csv" "$d/physical_boards.csv"
python3 -B "$e/family_check.py" "$d/new/rlife" -j 6 > "$d/family.csv"
diff -u "$e/family.csv" "$d/family.csv"
python3 -B "$e/splice.py"
python3 -B "$e/compat.py" "$d/old/rlife" "$d/new/rlife"
for variant in concrete layered no_history no_probe force_sharing large_cap mirror_cap failures adjacent combined_mask; do
    python3 -B "$e/terminal_oracle.py" "$d/controls/$variant/rlife" --quick --reference "$d/old/rlife"
done
python3 -B "$e/terminal_oracle.py" "$d/controls/signature/rlife" --reference "$d/old/rlife"
python3 -B "$e/terminal_oracle.py" "$d/controls/mirror/rlife" --reference "$d/old/rlife"
python3 -B "$e/terminal_oracle.py" "$d/controls/roomy/rlife" --quick --reference "$d/old/rlife"
python3 -B "$e/control_check.py" "$d/controls"
python3 -B "$e/terminal_oracle.py" "$d/controls/low_limits/rlife" --reference "$d/old/rlife"
python3 -B "$e/terminal_oracle.py" "$d/controls/low_limits/rlife" --probes
```

The last two commands deliberately shrink join budgets to exercise retries. A `retried` count means at least one attempt exceeded a work limit in that run. The expected result stays the same.

The normal CTest targets include [boundary_regression.cpp](../../tests/boundary_regression.cpp) for the core operations and [boundary_search.py](../../tests/boundary_search.py) for the CLI, checkpoints, scheduling, partials, partitioning and final results. Use `-DRLIFE_NATIVE=OFF` in a second CMake build to test the scalar implementation. [compat.py](compat.py) adds cross-version restarts, including a partition in each direction.

## Investigate sharing

[window_product.cpp](window_product.cpp) needs read access to private objects in the original slice graph. Compile in a temporary directory with copied headers. The [four-row note](../../BOUNDARY_RELATIONS.md#reproduce) gives the additional commands for [motif.cpp](motif.cpp), [memo.cpp](memo.cpp) and [toy.cpp](toy.cpp).

```bash
sed 's/^private:/public:/' src/rlife/solver.hpp > "$d/probe.hpp"
sed '/^#include "solver.hpp"/d' src/rlife/checkpoint.hpp > "$d/checkpoint.hpp"
g++ -O3 -DNDEBUG -march=native -std=c++20 -I"$d" -Isrc/rlife "$e/window_product.cpp" \
    "$d"/new/src/rlife/{partition,boundary_search,terminal_search,indexed_executor}.o \
    -fopenmp -o "$d/window_product"
python3 -B "$e/checkpoints.py" "$c" --probe "$d/window_product" --cases 1
```

Omit `--cases 1` to check every histogram. Add `--product` for the exact whole-window path intersections. The latter materializes one input graph and replays earlier heights, which can require tens of GiB for cases 3 and 5. Use only ordinary, unpartitioned, right-background BCAF inputs. For tiny inputs `window_product --check FILE` additionally enumerates path pairs. It can be exponentially expensive.

- [window_labels.csv](window_labels.csv) counts distinct suffixes within a slice, then sums over positions. A tagged suffix also includes one local bit for activity in the first long window.
- [window_matches.csv](window_matches.csv) counts matched **endpoint pairs** in the product, separately tracking both first-tile witnesses. It omits case 2, decided directly by its fixed zero prefix.
- [column_histories.csv](column_histories.csv) groups full histories across *different* positions. `adjacent_repeats` counts occurrences at consecutive pairs of positions. `noncontiguous` counts histories with at least one gap in their set of positions. The final columns give the histogram by multiplicity.

For exact comparison of live graphs, rebuild the old input heights by three-row extension. The helper uses `window_product --equal` to compare complete tries and the endpoints of every arc. This requires temporary space for the checkpoints and eight bytes per arc of the largest single layer, in addition to the graphs themselves. The largest tested layer, in case 2, has 1,168,348,004 arcs.

```bash
python3 -B "$e/frontiers.py" "$d/new/rlife" "$d/window_product" "$c" > "$d/frontiers.csv"
diff -u "$e/frontiers.csv" "$d/frontiers.csv"
python3 -B "$e/more_windows.py" "$d/new/rlife" "$d/window_product" \
    1:84 7:45 10:35 11:35 12:25 10:55 7:69 --timeout 700 > "$d/more_windows.csv"
diff -u "$e/more_windows.csv" "$d/more_windows.csv"
python3 -B "$e/residuals.py" "$d/window_product" "$c" --plans > "$d/residuals.csv"
```

[frontiers.csv](frontiers.csv) records the counts checked and differing bytes of historical witness information. [more_windows.csv](more_windows.csv) contains intersections at additional heights. [residuals.csv](residuals.csv) gives neighbor-class and repeated-list counts at every historical slice in both directions. `--plans` also groups each list by its necessary inputs from the outside column for K = 1, 2 and 3. Omit it to skip the transfer cost estimates. To try a small case first pass `--cases 1` to `frontiers.py` or `residuals.py`.

## Experiments with alternative graphs

[width_graph.cpp](width_graph.cpp) accepts `RULE GEOMETRY WIDTH LEFT FLAT_LIMIT [ARC_CAP]` with a fixed right background. The bound is in flattened rows. The implementation requires a stable zero background, width 3 through 251 and a long window of at most 33. Its explicit graph supports fewer than 2²⁴ vertices and defaults to 40 million arcs. A capacity stop is inconclusive.

```bash
"$d/width_graph" B36/S245 2c7-f2b 240 bg 24 --positions
"$d/width_graph" B3/S23 2c7-f2b 10 odd 25 --positions --order 17 23075416
python3 -B "$e/width_check.py" "$d/new/rlife" "$d/window_product" "$d/width_graph"
python3 -B "$e/order_profile.py" "$d/width_graph" > "$d/order_costs.csv"
diff -u "$e/order_costs.csv" "$d/order_costs.csv"
```

[width_check.py](width_check.py) checks the union of histories and the total occurrences at each checkpoint against a separate solver. It also tests whole-row outcomes, permutations, a return spanning a hole and phase montages. [order_profile.py](order_profile.py) uses subset dynamic programming on training widths. Each transition costs the number of input arcs of its source subset. It minimizes that total among measured subsets, with a 4-million-arc training cap, then measures those orders on larger widths. The [costs](order_costs.csv) exclude the training work. They measure transitions in the combinatorial search, without claiming a wall-time gain.

The optional [adaptive scheduler](sample_order.cpp), [two-ended search](meeting.cpp), [explicit rolling search](rolling_strips.cpp) and [symbolic rolling search](residual_search.cpp) are standalone programs. They are independent alternatives to the regular solver. They share geometry and rule infrastructure and have their own, more restrictive input domains.

```bash
for program in sample_order meeting rolling_strips residual_search; do
  g++ -O3 -DNDEBUG -march=native -std=c++20 -Wall -Wextra -Wpedantic -Isrc/rlife \
      "$e/$program.cpp" -o "$d/$program"
done
python3 -B "$e/sample_orders.py" "$d/sample_order" > "$d/schedules.csv"
python3 -B "$e/meeting_check.py" "$d/meeting" > "$d/meet.csv"
python3 -B "$e/meeting_check.py" "$d/meeting" --stress > "$d/meet-stress.csv"
python3 -B "$e/strip_check.py" "$d/rolling_strips" --cap 4500000 --unique > "$d/strips.csv"
python3 -B "$e/strip_check.py" "$d/rolling_strips" --life 7 8 9 10 --cap 3000000 \
    --policies plain pairs partial only_partial only_three only_dual three chain paths dual path_dual both_dual > "$d/strips_life.csv"
python3 -B "$e/strip_check.py" "$d/rolling_strips" --life 10 11 12 --cap 45000000 \
    --policies path_dual both_dual > "$d/strips_large.csv"
python3 -B "$e/strip_check.py" "$d/rolling_strips" --life 11 --cap 80000000 \
    --policies path_dual both_dual | tail -n +2 >> "$d/strips_large.csv"
python3 -B "$e/strip_check.py" "$d/rolling_strips" --life 9 10 11 12 --cap 80000000 \
    --policies triple_dual | tail -n +2 >> "$d/strips_large.csv"
python3 -B "$e/residual_check.py" "$d/residual_search" --reference "$d/rolling_strips" > "$d/residual_search.csv"
python3 -B "$e/rolling_performance.py" "$d/new/rlife" "$d/rolling_strips" "$d/residual_search" "$d/rolling-times"
python3 -B "$e/rolling_performance.py" "$d/new/rlife" "$d/rolling_strips" "$d/residual_search" "$d/growth-times" \
    --growth --cap 80000000 --timeout 125
```

- `sample_order RULE GEOMETRY WIDTH LEFT END FIRST SAMPLES WALK WEIGHT` measures a permutation of [FIRST, END) on the actual graph. The comparison expects no completion or exhaustion during the block. For each row, use one sample per stratum of the current arc list, then score the surviving assignments to a walk of the indicated number of arcs. Weight zero uses the raw count. For a single arc and positive weight, also minimize over a possible second choice when at least three rows are left. The score is WEIGHT times the first count plus that second count. The [driver](sample_orders.py) checks final graph sizes against chronological order.
- `meeting RULE GEOMETRY WIDTH LEFT H [auto|ROWS] [CAP]` tries to close by H with two explicit graphs. ROWS gives the number of rows added to the rear blank window. A split of 0 builds all the way forward. A split of H−2p−1 builds all but the first active row backward. Use coprime orthogonal velocities with 0 < k < p ≤ 8. [meeting_check.py](meeting_check.py) uses the same four splits on every tested horizon. CAP limits the arcs per graph and distinct product states. The matching work also has a cap.
- `rolling_strips RULE GEOMETRY WIDTH LEFT K [PASSES] [NODE_CAP] [I [J]]` uses two-column tables. K is the number of consecutive equations to impose, from 1 through min(p,3), with 2p+K ≤ 15. Use a totalistic rule with a stable zero background, coprime 0 < k < p, orthogonal motion, a background right edge, and width 3 through 16. The [driver](strip_check.py) checks against the rolling oracle on all test rows with a background right edge and p ≤ 5. Its `prior` count includes every state discovered **before** the layer that found the ship, exhausted the queue or reached the cap. `stored` includes insertions during that final layer.
- Exit code 3 is an inconclusive capacity stop in these programs. Physical output uses `#` for live cells and `.` for dead cells. The search checkers independently evolve every successful completion. Time measurements from `rolling_strips` separate constructing the tables from BFS. Enabling pass counters adds full table scans.

### Options for rolling searches

In `rolling_strips`, the positional arguments after NODE_CAP describe offsets **in addition to** the actual next row at zero. Omit both to test just the full equations, give a single 0 to include partial projections, or supply positive offsets I and optionally J in increasing order through 2p. PASSES limits alternating horizontal and vertical consistency tests on whole strip words. Zero disables refinement. Construction time is charged even when the search turns out to be very short.

| Flag | Effect |
|---|---|
| `--triples N` | Also refine on three-column histories, for K = 1 and p ≤ 4. |
| `--paths` | With offsets 1 and 2, K = 1 and p ≤ 5, project all three consecutive pair transitions onto a 64-bit mask. |
| `--also I J` | Add a second three-row test. Intersect on the whole first row while keeping the hidden rows independent. |
| `--both` | Expand a second search from the rear, meeting on complete rolling rectangles. |

[Reference runs](strips.csv) include each distinct applicable problem from the two small sets once per policy. [Life runs](strips_life.csv) and [larger runs](strips_large.csv) include capped attempts. These are state-count experiments. Some ran alongside other diagnostics, so use the separate single-worker trials for time comparisons. For two-ended runs `front_depth` and `rear_depth` are step counts from the respective blank windows. `prior` and `stored` include both sides.

The other program has syntax `residual_search RULE GEOMETRY WIDTH LEFT [CAP] [HEIGHT]`. HEIGHT zero or omitted means continue to a hit, exhaustion or resource stop. Use a coprime orthogonal velocity with 0 < k < p ≤ 8, width 3 through 128, stable blank, bg, odd or even left edge, and background right edge. CAP limits the queue and the number of suffix nodes. Additional limits on arcs and operations scale with CAP. Pairs of suffix graphs can have large products.

| Flag | Effect |
|---|---|
| `--deterministic` | Union suffixes having the same next letter. The default interns child sets directly. |
| `--subtract` | Use deterministic diagrams and subtract previously reached individual words. |
| `--flip` | Build from the right edge when the rule permits horizontal reflection. |
| `--look I J` | Project two further rows at these offsets. |
| `--passes N` | Add N passes of learned pair constraints, requiring a totalistic rule and p ≤ 5. |

[residual_check.py](residual_check.py) exports [one record per search](residual_search.csv). `prior` counts discovered families before the final expansion layer. With subtraction, `prior_paths` counts distinct full words at the same point. `matching_bfs_prior` comes from the explicit search. New dictionary nodes and arcs persist across layers, including those created temporarily while combining sets. [rolling_performance.py](rolling_performance.py) uses the Linux harness to measure all setup, search and reconstruction time in separate processes with one worker. Its [output](rolling_times.csv) is `$d/rolling-times/measurements.csv`. The meaning of `prior` follows the solver in that row. The [growth comparison](growth_times.csv) uses `--growth` to run open searches at widths 9 through 11 with three-row extension, probes plus the edge filter, and an explicit rolling BFS with two projections. The first timing set uses a W halt of 200 on the slice runs, which none reached.

For a small comparison on a cyclic problem, followed by additional tests of finite bounds just before and at each first solution, run

```bash
"$d/rolling_strips" B368/S0135678 c3-f2b 7 odd 1 12 3000000 1 2 --paths --also 2 4
"$d/residual_search" B368/S0135678 c3-f2b 7 odd 3000000 96 --look 1 2 --subtract
python3 -B "$e/residual_check.py" "$d/residual_search" --near --plans one three --modes subtract \
    --reference "$d/rolling_strips" > "$d/bounds-check.csv"
```

