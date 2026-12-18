# LLSSS spaceship search

Run from the repository root with a C++20 compiler and OpenMP. Edit the first
line to set the rule, speed, symmetry, solver width and worker count.

```sh
rule='B3/S23' speed=3c8-f2b symmetry=odd N=11 threads=16
make -j8 && ./rlife llsss --adaptive-returns --threads "$threads" --phase-progress \
  --rule "$rule" --symmetry "$symmetry" "$speed" "@bg($N)"
```

`--adaptive-returns` automatically selects the engine to find one ship at
any length. Use a B/S or Hensel rule with a stable blank background.
For speed Kc/P use `KcP-f2b` orthogonally or
`KcPd-f2b` diagonally. Omit K when it equals one, as in `c4d-f2b`.

## Long searches

Use the same parameters with the manager for automatic checkpoints and
partitioning. Choose a new directory for each search. Leave headroom
above the soft memory cap for a sweep, a split and checkpoint I/O.

```sh
python3 scripts/rlife_manager.py start runs/ship --max-memory 7GiB -- \
  --adaptive-returns --threads "$threads" --phase-progress \
  --rule "$rule" --symmetry "$symmetry" "$speed" "@bg($N)"
```

Press **Ctrl+C** once and wait for `state=paused`. The manager also saves
every 180 seconds at the next safe point. Use `--checkpoint-seconds 60`
before `--` to change the interval. Add `--return-by W` after `--` for a
bounded search. The manager writes any ship to `runs/ship/results.rle`.

```sh
python3 scripts/rlife_manager.py status runs/ship
python3 scripts/rlife_manager.py resume runs/ship
```

If a branch cannot split further, the manager pauses. You can add
`--max-memory 12GiB` or `--threads 8` to `resume`. Keep the run directory
intact. See [checkpoint details](ADAPTIVE_SEARCH.md#checkpointing-and-partitioning)
for storage options and how the two engines split work.

## Width and symmetry

Let **D** be the full width across all phases, including the reflected half.
Count columns for orthogonal motion or consecutive `x−y` values for diagonal
motion. **N** includes padding. The example above searches Life at 3c/8 with
odd symmetry and D = 17.

| `symmetry` | Orthogonal N | Diagonal N |
|---|---:|---:|
| `asymmetric` (no symmetry required) | D + 4 | D/2 + 4 |
| `odd` (mirror through cells) | (D + 1)/2 + 2 | (D + 3)/4 + 2 |
| `even` (mirror between cells) | D/2 + 3 | unsupported |
| `gso` (odd glide) | (D + 1)/2 + 2 | (D + 3)/4 + 2 |
| `gse` (even glide) | D/2 + 3 | D/4 + 3 |

Use an integer N. Rounding up admits wider ships. Glides require even P
and even K, except diagonal `gse`, which requires even P and odd K.

The automatic setting can use rolling rows for diagonal motion and both
kinds of glide. To require that engine, use `--adaptive-returns=rows`.
This example finds the Life glider at its first return, W = 24.

```sh
./rlife llsss --adaptive-returns=rows --threads 4 --rule B3/S23 --symmetry gse \
  --return-by 24 --partial-output glider.rle c4d-f2b '@bg(5)'
```

For [diagonal and glide rows](ADAPTIVE_SEARCH.md#diagonal-and-glide-rows)
use `0 < K < P <= 8`, a background right edge and up to 12 encoded
bits per row. Count active positions in the widest stored row and add
one neighbor bit for glides. Keep `--adaptive-returns` for automatic
fallback on wider strips. Use `--adaptive-returns=slices` to require slices.

A return can have extra symmetry or a shorter period. For example,
an odd mirror-symmetric c/4 ship also satisfies 2c/8 odd glide.

## Search options

Add flags before `"$speed"` for a direct `./rlife llsss` run.

| Flag | Effect |
|---|---|
| `--return-by 85` | Limit the search to 85 [W tiles](ADAPTIVE_SEARCH.md#what-the-search-decides), including both blank windows. |
| `--max-memory 7GiB` | Set a soft memory cap. Hitting it leaves the search inconclusive. |
| `--save pause` | Save unfinished work on Ctrl+C or a memory stop. Resume with `./rlife llsss --load FILE` using the printed path. |
| `--checkpoint-seconds 180` | Also refresh `saves/save_latest` periodically. Use `--savedir DIR` to separate runs. |
| `--partial-output ship.rle` | Save all phases of a found ship. The file is cleared at startup. |
| `--status-output result.json` | Save the final outcome and search statistics. |
| `--phase-timings` | Print timings and work counts. |
