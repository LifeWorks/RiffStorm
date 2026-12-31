# Golden data

Output of the original Go program at commit bc32746, built with Go 1.23.4. Used to check `--compat`.

    GO=/path/to/go tests/golden/generate.sh OUTPUT_DIR   # then: diff -r OUTPUT_DIR tests/golden/data

- `data/<case>/<ref>__<target>.tsv`: Stormhits table. `stats.json`: statistics, without timings.
- `data/inputs/`: synthetic genomes from `make_inputs.py`. `prochlorococcus` uses the genomes in `references/`.
- Parameters: k=12, stormsize=100, boundary=6000, extendtoside=10, goodmin=5, except
  `mutated_s20` (stormsize=20, goodmin=3, boundary=240) and
  `mutated_k8` (k=8, stormsize=30, goodmin=2, boundary=400, extendtoside=3).

These record what the original does, bugs included; several cases are wrong on purpose
(`revcomp`, `longline`, `lowercase`, `nrun`, `shortline`, `multicontig`, `singlehit`).

- `multicontig` rows are sorted, because the original writes them in random contig order. Compare sorted.
- `null` in `stats.json` means the original wrote an empty JSON file (NaN variance).
- `firstseq` is disabled and plots are shrunk. For the four `prochlorococcus` comparisons, hit tables
  were checked to be identical to a run with the shipped configuration.
