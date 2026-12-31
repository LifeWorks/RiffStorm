# Differences from the original Hydroplane

## Compat mode (`--compat`)

Hits and statistics match the original. Checked by `tests/compat.rs` against `tests/golden`.
Everything below is a difference outside those numbers.

| Original | RiffStorm |
|---|---|
| Contigs are visited in random order, so row order varies between runs | File order |
| A single hit gives a NaN variance, and the whole JSON file is written empty | `variance_matches` is `null`; the file is complete |
| Reading stops silently at a line of 64 KiB or more | Same result, with a warning |
| `firstseq` is compared again if the search also finds it | Each file is read and compared once |
| Files with the same name overwrite each other's results | Error |
| k can be any length | k is at most 31; larger values are an error |
| Hits in `<ref>/<target>_<params>_Stormhits.xls`, statistics in `weather_forecast.json` | `<ref>__<target>.hits.tsv` and `summary.json` |
| JSON includes timings and plot points | Timings go to stderr; points are in the hit tables |
| kcounts and pcounts files containing only a header | Not written |
| PNG plots drawn during the run | SVG, from `plot-hits` and `plot-heatmap`; no overlay or timing plots |

Legacy `mode` and `control` files are read by `--legacy-control`. Relative paths are resolved
against the control file, not the working directory. `dofilter = true`, `kmerizemode = false`,
`build_storms = false`, `minline > 0` and `linelimit` below 10^9 are errors. Parameters without
effect are listed on stderr. `factory` is not read; the original never read it either.

## Default mode

Not implemented yet.
