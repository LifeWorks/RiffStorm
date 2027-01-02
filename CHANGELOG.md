# Changes

## 0.1.3 (2027-01-01)

- E-values of hits count matches that overlap in the target once. Before, tandem repeats gave false hits that looked significant, above all
  with short storms ([#18](https://github.com/LifeWorks/RiffStorm/issues/18)). The hits themselves and the other columns do not change.
  Comparisons take about 10% longer.
- `corrected` is right also if random hits are frequent, as with a small k for a large genome, and `reliable` is false if the data
  fit both no missing regions and many ([#17](https://github.com/LifeWorks/RiffStorm/issues/17)). Hits and blocks do not change.
  Kappa of distant genomes can rise, by about 0.02 for some pairs of *Prochlorococcus* with a kappa above 0.2. Large comparisons take about 15% longer.

## 0.1.2 (2027-01-01)

- E-values of hits and `expected_clouds` follow the composition along the target. With expanded clouds, far fewer random hits look
  significant ([#8](https://github.com/LifeWorks/RiffStorm/issues/8)). E-values and corrected divergence change slightly everywhere; hits and blocks do not.
  Comparing genomes without expanded clouds takes up to 1.6 times as long.
- The tests also run on macOS (Intel).

## 0.1.1 (2027-01-01)

- `reads` gives no fraction for references without hits of their own, instead of a meaningless one
  ([#14](https://github.com/LifeWorks/RiffStorm/issues/14)).
- `reads` no longer misses rare references because of chance hits of reads from others, and reports `hits_by_chance`
  ([#15](https://github.com/LifeWorks/RiffStorm/issues/15)).
- `reads` gives only `detected` and an upper limit, `at_most`, instead of a fraction if more than nine of ten reads would be missed
  ([#16](https://github.com/LifeWorks/RiffStorm/issues/16)).

Only `reads` changed. In `reads.json`, `fraction`, the kappas and `groups` can now be empty for a reference that was found.

## 0.1.0 (2027-01-01)

First version: a Rust rewrite of Hydroplane.

- `run --compat` reproduces the hits and statistics of the original.
- `run` corrects its known defects, searches both strands, and reports exact positions, E-values, corrected divergence and
  collinear blocks.
- `expand` and `run --clouds` add variants of k-mers from related genomes.
- `reads` estimates the fraction of the reads of a sample that comes from given genomes.
- Gzipped input, parallel runs, SVG plots, and a TOML configuration file.

All differences from the original are in [docs/DIFFERENCES.md](docs/DIFFERENCES.md).

Known limits: issues [#6](https://github.com/LifeWorks/RiffStorm/issues/6),
[#8](https://github.com/LifeWorks/RiffStorm/issues/8) and [#9](https://github.com/LifeWorks/RiffStorm/issues/9).
