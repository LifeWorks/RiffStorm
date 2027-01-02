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
| JSON includes timings and plot points | Time and memory per stage are in `performance.json` and on stderr; points are in the hit tables |
| Plain text input only | Gzip is also accepted, in both modes (`gzipped_input_gives_the_same_results`) |
| One comparison at a time | Comparisons run in parallel (`--threads`); results are the same for any number (`results_do_not_depend_on_threads`) |
| kcounts and pcounts files containing only a header | Not written |
| PNG plots drawn during the run | SVG, from `run --plots`, `plot-hits` and `plot-heatmap`; no overlay or timing plots |

Legacy `mode` and `control` files are read by `--legacy-control`. Relative paths are resolved
against the control file, not the working directory. `dofilter = true`, `kmerizemode = false`,
`build_storms = false`, `minline > 0` and `linelimit` below 10^9 are errors. Parameters without
effect are listed on stderr. `factory` is not read; the original never read it either.

## Default mode

Checked by `tests/default.rs`, which first shows each defect in compat mode, and by
`tests/naive_check.py`, which compares with a naive implementation on random genomes.

| Original | Default mode | Test |
|---|---|---|
| Reverse-complement matches are not found | Both strands are searched separately, with a `strand` column | `reverse_complement_is_found`, `reversing_the_target_mirrors_the_hits` |
| Reference positions are per contig, target positions run on through the file and lose k-1 at each contig; contigs are not named; row order is random | Contig names and 0-based positions within the contig, for both genomes; rows are sorted by reference position, target contig, target position and strand | `coordinates_are_local_to_each_contig` |
| Lines of 64 KiB or more end the file silently | No limit | `long_lines_are_read` |
| Lower-case bases do not match upper case | Case is ignored | `lower_case_matches` |
| k-mers with N match each other | k-mers with anything but ACGT never match and do not count in match rates; a warning gives the number of such bases | `runs_of_n_do_not_match` |
| A single hit makes the variance NaN and the JSON empty | Undefined values are `null` | `a_single_hit_has_a_summary` |
| Lines shorter than k shift positions | Line breaks have no effect | `lines_shorter_than_k_do_not_shift_positions` |
| kcounts and pcounts contain only a header | Optional: `--kmer-counts`, `--kmer-positions`, `--kmer-min`; k-mers are counted on the given strand | `kmer_files_have_contents` |
| `firstseq` is compared again if the search also finds it | Compared once | `real_genomes_end_to_end` |
| The match count includes every position, so repeats inflate it | `clouds` counts distinct clouds, and `good_min` applies to it; the original count is kept as `matchcount` and in `mean_matches`, `variance_matches` and `max_matches` | `repeats_do_not_inflate_the_score` |
| The proportion of storms hit counts distinct reference positions, which contigs share | `storms_hit` counts storms | `coordinates_are_local_to_each_contig` |
| Mean over hits only | `over_hits` and `over_storms` (best hit per storm, 0 without one), each with kappa for uniform (`kappa_ud`) and codon-dominated (`kappa_cud`) divergence | `reproduces_the_values_in_the_paper`, `tests/naive_check.py` |
| No significance | `expected_clouds` and `evalue` for each hit, `expected_random_hits` for each comparison; see [STATISTICS.md](STATISTICS.md) | `evalues_tell_homology_from_chance`, `evalues_follow_the_local_composition_of_the_target`, `expected_hits_agree_with_simulation` |
| Divergence is biased by the hit threshold and by missing regions | `corrected`, with 95% intervals | `bench/validate_statistics.py` |
| No advice on k; frequent k-mers slow the search | A warning if k is small for the genome; `--max-occurrences` | `small_k_gives_a_warning`, `frequent_kmers_can_be_skipped` |
| Hits can be misplaced by repeats, share matches, and have no exact positions | `blocks.tsv` with collinear blocks, their positions, divergence and E-values; see [BLOCKS.md](BLOCKS.md). `hits.tsv` keeps the original definition of a hit | `blocks_are_not_misplaced_by_repeats`, `blocks_show_rearrangements`, `one_match_is_not_a_block`, `blocks_cross_diverged_regions` |
| Clouds are single k-mers | `expand` and `run --clouds` add variants seen in related genomes; off by default; see [CLOUDS.md](CLOUDS.md) | `expanded_clouds_find_more_and_do_not_depend_on_order`, `shared_kmers_are_not_variants` |
| Reads are treated as a genome of many contigs | `reads` streams them and estimates the fraction that comes from each reference; `run` is unchanged; see [READS.md](READS.md) | the tests in `mod reads` of `tests/default.rs` |
| The last k-mer of a contig is not used; the seed of a short last storm is off centre and part of the storm is not searched | All k-mers are used and the seed is the middle cloud | `default_seed_is_in_the_middle` |
| Malformed input and settings that cannot give hits are accepted | Error | `malformed_input_is_an_error`, `bad_input_and_settings_are_errors` |
| FASTQ: the line after a line starting with `@`, even if that is a quality line | Strict four-line records | `fastq_records` |

Storms that could never have a hit (fewer than `good_min` usable clouds, or none near the seed) are
not counted in `storms`; their number is `unsearchable_storms`.

Each k-mer index covers a whole genome instead of one contig, which changes speed but not hits.
A genome can have at most 2^32 - 1 bases; larger files are an error.

Defects that remain are listed in [ISSUES.md](ISSUES.md).
