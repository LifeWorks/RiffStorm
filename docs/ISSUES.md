# Defects

Every known defect of the original algorithm and of RiffStorm, with its status in the default mode.
`--compat` keeps the original's defects on purpose. Open defects have an issue at
[LifeWorks/RiffStorm](https://github.com/LifeWorks/RiffStorm/issues), which is closed by the commit that
fixes them.

## Algorithm

| Issue | Defect | Origin | Status |
|---|---|---|---|
| [#1](https://github.com/LifeWorks/RiffStorm/issues/1) | A hit can be anchored to a repeat copy of the seed k-mer and lose matches | Original | Fixed in `blocks.tsv`: blocks are placed correctly; hits are unchanged; see [BLOCKS.md](BLOCKS.md) |
| [#2](https://github.com/LifeWorks/RiffStorm/issues/2) | Matching time grows with the number of contigs | Original | Fixed: one index per genome; see [PERFORMANCE.md](PERFORMANCE.md) |
| [#3](https://github.com/LifeWorks/RiffStorm/issues/3) | A match can count in several overlapping hits | Original | Fixed in `blocks.tsv`: each match is in one block at most; hits are unchanged; see [BLOCKS.md](BLOCKS.md) |
| [#4](https://github.com/LifeWorks/RiffStorm/issues/4) | Kappa is biased by the hit threshold and by missing regions | Original | Corrected by `corrected` in `summary.json`; remaining errors are in [VALIDATION.md](VALIDATION.md) |
| [#5](https://github.com/LifeWorks/RiffStorm/issues/5) | `target_pos` is not aligned with `ref_pos` | Original | Fixed in `blocks.tsv`: blocks have exact positions; hits are unchanged; see [BLOCKS.md](BLOCKS.md) |
| [#6](https://github.com/LifeWorks/RiffStorm/issues/6) | Matching time grows faster than genome length for a fixed k | Original | Open; measured in [PERFORMANCE.md](PERFORMANCE.md#genome-length). A warning and `--max-occurrences` help |
| [#7](https://github.com/LifeWorks/RiffStorm/issues/7) | A single match counts for every cloud with the same k-mer | Original | Fixed in `blocks.tsv`: a target position counts once in a block; hits are unchanged; see [BLOCKS.md](BLOCKS.md) |
| [#8](https://github.com/LifeWorks/RiffStorm/issues/8) | E-values of hits are too optimistic with expanded clouds | RiffStorm | Fixed: chance matches follow the composition along the target; test `evalues_follow_the_local_composition_of_the_target`, measured in [VALIDATION.md](VALIDATION.md#e-values-with-expanded-clouds). Blocks were not affected |
| [#9](https://github.com/LifeWorks/RiffStorm/issues/9) | Intervals of read fractions are too narrow for diverged reads and several references | RiffStorm | Open: causes #12 and #13 are fixed, and what remains is near the limit of detection, at a kappa of 0.15; measured in [VALIDATION.md](VALIDATION.md#reads-of-a-sample) |
| [#10](https://github.com/LifeWorks/RiffStorm/issues/10) | Unknown bases in reads are counted as divergence | RiffStorm | Fixed; test `unknown_bases_are_not_divergence` |
| [#11](https://github.com/LifeWorks/RiffStorm/issues/11) | Read fractions are wrong for a mixture of close and distant relatives | RiffStorm | Fixed with a second group of relatives; test `close_and_distant_relatives`, measured in [VALIDATION.md](VALIDATION.md#close-and-distant-relatives-together) |
| [#12](https://github.com/LifeWorks/RiffStorm/issues/12) | Mates that are not found count as covering too many clouds | RiffStorm | Fixed; test `mates_that_are_not_found_cover_as_many_clouds_as_others` |
| [#13](https://github.com/LifeWorks/RiffStorm/issues/13) | Reads are split arbitrarily between nearly identical references | RiffStorm | Fixed: reported in `similar`; test `nearly_identical_references_are_not_told_apart`, measured in [VALIDATION.md](VALIDATION.md#nearly-identical-references) |
| [#14](https://github.com/LifeWorks/RiffStorm/issues/14) | References without hits of their own get a large read fraction | RiffStorm | Fixed: they have no fraction; test `references_without_hits_of_their_own_have_no_fraction`, measured in [VALIDATION.md](VALIDATION.md#a-sample-of-known-composition) |
| [#15](https://github.com/LifeWorks/RiffStorm/issues/15) | Chance hits of reads from other references are subtracted from rare ones | RiffStorm | Fixed: chance hits are split between references like other hits, and do not count where another reference explains the read better; tests `chance_hits_of_reads_*`, measured in [VALIDATION.md](VALIDATION.md#a-sample-of-known-composition) |
| [#16](https://github.com/LifeWorks/RiffStorm/issues/16) | Extrapolated read fractions can be far too high when nearly all reads would be missed | RiffStorm | Fixed: with a chance of a hit below 0.1 only `detected` and an upper limit are given; test `fraction_is_not_extrapolated_if_nearly_all_reads_are_missed`, measured in [VALIDATION.md](VALIDATION.md#a-sample-of-known-composition) |
| [#17](https://github.com/LifeWorks/RiffStorm/issues/17) | Corrected kappa is wrong but marked `reliable` if k is too small | RiffStorm | Fixed: the fit uses the chance of the best random hit, and `reliable` is false if none or many storms may be absent; tests `kappa_is_right_if_random_hits_are_frequent`, `none_absent_is_not_certain_if_many_may_be` and `not_reliable_if_none_or_many_may_be_absent`, measured in [VALIDATION.md](VALIDATION.md#divergence-in-other-bacteria) |
| [#18](https://github.com/LifeWorks/RiffStorm/issues/18) | E-values are too optimistic for storms with tandem repeats | RiffStorm | Fixed: matches that overlap in the target count once; test `overlapping_matches_are_one_coincidence`, measured in [VALIDATION.md](VALIDATION.md#random-hits-in-other-bacteria). Repeats in both genomes can still give a few false hits with short storms |

## Bugs of the original fixed before issues were used

The corrected behaviour and the test of each are in [DIFFERENCES.md](DIFFERENCES.md#default-mode).

| Bug | Fixed in |
|---|---|
| Reverse-complement matches are not found | Stage 2 |
| Coordinates of multi-contig genomes are wrong, unnamed and in random order | Stage 2 |
| Lines of 64 KiB or more silently end the file | Stage 2 |
| Lower-case bases do not match | Stage 2 |
| k-mers with N match each other and give false hits | Stage 2 |
| A single hit makes the variance NaN and the JSON empty | Stage 1 (also in compat mode) |
| Lines shorter than k shift positions | Stage 2 |
| kcounts and pcounts contain only a header | Stage 2 |
| `firstseq` is compared twice | Stage 1 (also in compat mode) |
| Repeats inflate the match count | Stage 2 |
| The proportion of storms hit counts positions that contigs share | Stage 2 |
| The seed of a short last storm is off centre, and the last k-mer of a contig is unused | Stage 2 |
