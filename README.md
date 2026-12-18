# LLSSS spaceship search

Run from the repository root with a C++20 compiler and OpenMP. Edit the first
line to set the rule, speed, symmetry, solver width and worker count.

```sh
rule='B3/S23' speed=3c8-f2b symmetry=odd N=11 threads=16
make -j8 && ./rlife llsss --adaptive-returns --threads "$threads" --phase-progress \
  --rule "$rule" --symmetry "$symmetry" "$speed" "@bg($N)"
```

`--adaptive-returns` automatically selects the engine to find one ship at
any length. This mode has no checkpoints. Use a B/S or Hensel rule with a
stable blank background. For speed Kc/P use `KcP-f2b` orthogonally or
`KcPd-f2b` diagonally. Omit K when it equals one, as in `c4d-f2b`.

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

## Search options

Add flags before `"$speed"`.

| Flag | Effect |
|---|---|
| `--return-by 85` | Limit the search to 85 [W tiles](ADAPTIVE_SEARCH.md#what-the-search-decides), including both blank windows. |
| `--max-memory 7GiB` | Set a soft memory cap. Hitting it leaves the search inconclusive. |
| `--partial-output ship.rle` | Save all phases of a found ship. The file is cleared at startup. |
| `--status-output result.json` | Save the final outcome and search statistics. |
| `--phase-timings` | Print timings and work counts. |
