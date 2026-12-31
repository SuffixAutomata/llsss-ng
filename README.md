# LLSSS spaceship search

Run from the repository root with a C++20 compiler and OpenMP. Edit the first
line to set the rule, speed, symmetry, full width and worker count.

```sh
rule='B3/S23' search=3c8-w27 symmetry=odd threads=16
make -j8 && ./rlife llsss --adaptive-returns --threads "$threads" --phase-progress \
  --rule "$rule" --symmetry "$symmetry" "$search"
```

`--adaptive-returns` automatically selects the engine to find one ship at
any length. Use a B/S or Hensel rule with a stable blank background.
For speed Kc/P, use `KcP-wD` for orthogonal motion or `KcPd-wDhd` for
diagonal motion. Omit K when it equals one, as in `c4d-w8hd`.

The row engine prints an RLE partial whenever a branch sets a new depth
record. Use `--partial-output records.rle` to send the patterns to a file.
Only a block marked `#C llsss completion` is a verified ship. Add
`--partials none` to keep just the completion. Resuming a checkpoint
starts a fresh depth record.

Use `--deepest-output best.rle` to keep one file with all phases of the
deepest prefix. Rows and frontier refresh it at most once per minute
by default and flush the last record at a safe stop. This suppresses
per-record partials unless you add `--partials record`. On success every
engine replaces the file immediately with the verified completion, even
when a previous partial was deeper. Repeat the option on direct resume.
The manager repeats it automatically.

For rule scans, `--slices-first 2` gives slices a two-second trial before
starting rows from scratch if the search is unresolved. The trial can run
up to four times as long when the frontier shrinks. Its soft memory cap
is 2 GiB or half your specified cap, whichever is smaller. The trial
writes no prefixes or checkpoints. Use this with `--adaptive-returns`
or `--adaptive-returns=rows`. Resume and gutter searches skip the trial.

## Long searches

Use the same parameters with the manager for automatic checkpoints and
partitioning. Choose a new directory for each search. Leave headroom
above the soft memory cap for a sweep, a split and checkpoint I/O.

```sh
python3 scripts/rlife_manager.py start runs/ship --max-memory 7GiB -- \
  --adaptive-returns --threads "$threads" --phase-progress \
  --rule "$rule" --symmetry "$symmetry" "$search"
```

Press **Ctrl+C** once and wait for `state=paused`. The manager also saves
every 180 seconds at the next safe point. Use `--checkpoint-seconds 60`
before `--` to change the interval. Add `--return-by W` after `--` for a
bounded search. The manager collects partials and any ship in `runs/ship/results.rle`.

```sh
python3 scripts/rlife_manager.py status runs/ship
python3 scripts/rlife_manager.py resume runs/ship
```

If a branch cannot split further, the manager pauses. You can add
`--max-memory 12GiB` or `--threads 8` to `resume`. Keep the run directory
intact. See [checkpoint details](ADAPTIVE_SEARCH.md#checkpointing-and-partitioning)
for storage options and how the engines split work.

## Breadth-first search

Use `--adaptive-returns=frontier` to explore short bands of rows across
the whole queue. This experimental engine is useful when an open search
spends a long time on deep branches. It can use considerably more memory.
Automatic selection still uses the existing row and slice engines.

```sh
python3 scripts/rlife_manager.py start runs/frontier20 --max-memory 4GiB -- \
  --adaptive-returns=frontier --rule B36/S245 --symmetry even 3c8-w20 \
  --threads 16 --frontier-step 16 --frontier-lookahead 40 --frontier-cache 0 \
  --phase-progress --phase-timings --partials none
```

This example advances up to 16 rows per round and tests survival for
another 40. Omit `--frontier-lookahead` for automatic adjustment. A
printed `frontier depth` is a completed round. The deepest individual
probe may be well ahead of it. The first witness can come from a probe.
Use `--return-by W` to require a blank return by W. To stop at a
particular queue depth and resume later, use `--frontier-until H`.
This leaves longer continuations open. Probes can still find a ship
past H. Omit the option on resume to continue.

Frontier supports orthogonal speed `0 < 2K < P <= 9` and 1–20 free bits
per row. Depth-first rows also support this range. Automatic selection
uses rows for open searches in this range at periods 7–9. Maximum
physical widths are 20 asymmetric, 39 odd, 40 even or 41 gutter. Large
row domains can still make a search expensive.
At 2c/6, 2c/8 and 3c/9 one W tile contains two, two
and three rows respectively. The queue depth counts individual rows.
Here is a small period-9 test that returns at W = 82.

```sh
./rlife llsss --adaptive-returns=frontier --threads 4 --rule B37/S24678 \
  --symmetry odd 2c9-w7 --return-by 82 --partials none --partial-output p9.rle
```

See [frontier options and correctness](ADAPTIVE_SEARCH.md#breadth-first-frontier),
[engine measurements](experiments/frontier/search-results/engine/README.md)
and the [live scheduling and storage experiments](experiments/frontier/live/README.md).
The experiments are opt-in. Independent Zstandard blocks require a
build with `-DRLIFE_ZSTD=ON` and `--frontier-storage zstd` at runtime.

## Width and symmetry

**D** is the maximum full physical width across all phases, including
the reflected half. The solver handles padding and symmetry internally.
For example, `3c8-w27` with odd symmetry allows 27 columns, with 14
columns from the mirror axis through the right edge.

For diagonal motion, `hd` means **half diagonal**. Count consecutive
`x−y` values, including both endpoints. For example, `c4d-w5hd` allows
five values such as −2 through 2. The solver enforces this limit without
rounding up to the next pair of diagonals.

| `symmetry` | Orthogonal D | Diagonal D |
|---|---|---|
| `asymmetric` (no symmetry required) | any positive | any positive |
| `odd` (mirror through cells) | odd | odd |
| `gutter` (odd mirror with a permanently dead axis) | odd, at least 3 | unsupported |
| `even` (mirror between cells) | even | unsupported |
| `gso` (odd glide) | odd | odd |
| `gse` (even glide) | even | even |

Gutter requires adaptive rows or frontier and saves one free bit compared
with odd symmetry at the same physical width. For example, `3c8-w31`
with `--symmetry gutter` uses 15 free bits.

Glides require even P and even K, except diagonal `gse`, which requires
even P and odd K.

The automatic setting can use rolling rows for diagonal motion and both
kinds of glide. To require that engine, use `--adaptive-returns=rows`.
This example finds the Life glider at its first return, W = 24.

```sh
./rlife llsss --adaptive-returns=rows --threads 4 --rule B3/S23 --symmetry gse \
  --return-by 24 --partials none --partial-output glider.rle c4d-w8hd
```

For [diagonal and glide rows](ADAPTIVE_SEARCH.md#diagonal-and-glide-rows)
use `0 < K < P <= 8`, a background right edge and up to 12 encoded
bits per row. Count active positions in the widest stored row and add
one neighbor bit for glides. Keep `--adaptive-returns` for automatic
fallback on wider strips. Use `--adaptive-returns=slices` to require slices.

A return can have extra symmetry or a shorter period. For example,
an odd mirror-symmetric c/4 ship also satisfies 2c/8 odd glide.

## Search options

Add flags before `"$search"` for a direct `./rlife llsss` run.
With checkpointing off (the adaptive default), **Ctrl+C** normally exits
immediately and skips the final status file. Rows and frontier with
`--deepest-output` wait for a safe point to write the prefix. Use
`--save pause` to save resumable work too.

| Flag | Effect |
|---|---|
| `--return-by 85` | Limit the search to 85 [W tiles](ADAPTIVE_SEARCH.md#what-the-search-decides), including both blank windows. |
| `--max-memory 7GiB` | Set a soft memory cap. Hitting it leaves the search inconclusive. |
| `--save pause` | Save unfinished work on Ctrl+C or a memory stop. Resume with `./rlife llsss --load FILE` using the printed path. |
| `--checkpoint-seconds 180` | Also refresh `saves/save_latest` periodically. Use `--savedir DIR` to separate runs. |
| `--partials record` | Emit new depth records (default for rows). Use `--partials none` for completions only. |
| `--partial-output records.rle` | Write partials and completions here. Specifying the path clears the file at startup. |
| `--deepest-output best.rle` | Keep the deepest row prefix and replace it with the solution on success. |
| `--deepest-every 60` | Set the minimum seconds between prefix updates. |
| `--status-output result.json` | Save the final outcome and search statistics. |
| `--phase-timings` | Print timings and work counts. |
