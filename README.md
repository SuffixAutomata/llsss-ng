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

Supported searches have orthogonal speed `0 < 2K < P <= 9`,
asymmetric, odd or even symmetry and 1–20 free bits per row. That gives
maximum physical widths of 20 asymmetric, 39 odd or 40 even. Large row
domains can still make a search expensive. Select `=frontier` explicitly
for these limits. At 2c/6, 2c/8 and 3c/9 one W tile contains two, two
and three rows respectively. The queue depth counts individual rows.
Here is a small period-9 test that returns at W = 82.

```sh
./rlife llsss --adaptive-returns=frontier --threads 4 --rule B37/S24678 \
  --symmetry odd 2c9-w7 --return-by 82 --partials none --partial-output p9.rle
```

See [frontier options and correctness](ADAPTIVE_SEARCH.md#breadth-first-frontier)
and [measurements](experiments/frontier/search-results/engine/README.md).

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
| `even` (mirror between cells) | even | unsupported |
| `gso` (odd glide) | odd | odd |
| `gse` (even glide) | even | even |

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
With checkpointing off (the adaptive default), **Ctrl+C** exits immediately
and skips the final status file. Use `--save pause` to save at the next
safe point before exiting.

| Flag | Effect |
|---|---|
| `--return-by 85` | Limit the search to 85 [W tiles](ADAPTIVE_SEARCH.md#what-the-search-decides), including both blank windows. |
| `--max-memory 7GiB` | Set a soft memory cap. Hitting it leaves the search inconclusive. |
| `--save pause` | Save unfinished work on Ctrl+C or a memory stop. Resume with `./rlife llsss --load FILE` using the printed path. |
| `--checkpoint-seconds 180` | Also refresh `saves/save_latest` periodically. Use `--savedir DIR` to separate runs. |
| `--partials record` | Emit new depth records (default for rows). Use `--partials none` for completions only. |
| `--partial-output records.rle` | Write partials and completions here. Specifying the path clears the file at startup. |
| `--status-output result.json` | Save the final outcome and search statistics. |
| `--phase-timings` | Print timings and work counts. |
