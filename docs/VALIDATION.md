# Validation of the statistics

Measured on 2027-01-01 with `bench/validate_statistics.py`, after the corrections for the local composition (issue #8) and for overlapping matches (issue #18); kappa again after that for frequent random hits (issue #17). The model is described in
[STATISTICS.md](STATISTICS.md). The acceptance criteria are those of [STAGE4_PLAN.md](STAGE4_PLAN.md).

## Summary

| Criterion | Result |
|---|---|
| Random hits within 2 times the expectation for E thresholds of 0.01 to 10 | Met: at most 1.6 times. With other bacteria **not met** for storms of 20 with k = 13 |
| Bias of corrected kappa at most 0.005 for kappa of 0.02 to 0.2 | **Partly met**: 67 of 80 conditions; 64 of the 65 in which at least 90% of the runs are `reliable` |
| 95% intervals cover the true value in 90% to 98% of the runs | **Not met**: 86% over all runs with kappa of 0.02 to 0.2; below 90% in 33 of 80 conditions |

In practice: with short storms, use an E-value threshold stricter than the error rate you want if the genomes have many repeats, and read the kappa
intervals as sampling error only. They leave out a systematic error of about 0.001 to 0.002.

These results are for *Prochlorococcus*. [Other bacteria](#other-bacteria) give similar results with storms of 100.

## Random hits

Targets are real *Prochlorococcus* genomes reversed without complementing, which keeps composition and
repeats but removes homology. 12 reference genomes, not used while the model was developed, were each
compared with 109 reversed genomes (1308 comparisons per row). The reversed genomes were also used during
development, and they are related to each other, so the comparisons are not independent.

Mean number of hits per comparison with an E-value up to the threshold. A perfect model gives the
threshold itself.

| Background | Parameters | 0.01 | 0.1 | 1 | 10 | All hits | Expected |
|---|---|---|---|---|---|---|---|
| markov | default | 0.00841 | 0.0612 | 0.612 | 5.95 | 114 | 138 |
| composition | default | 0.202 | 1.22 | 8.15 | 54.7 | 114 | 13.3 |
| uniform | default | 106 | 107 | 113 | 114 | 114 | 0.451 |
| markov | good_min 3 | 0.00765 | 0.0673 | 0.651 | 7.36 | 2.94e+03 | 3.44e+03 |
| composition | good_min 3 | 0.199 | 1.27 | 8.38 | 53.6 | 2.94e+03 | 974 |
| uniform | good_min 3 | 109 | 110 | 609 | 903 | 2.94e+03 | 13.6 |
| markov | storm 20, boundary 240, good_min 3 | 0.0161 | 0.14 | 1.12 | 4.91 | 8.25 | 6.91 |
| composition | storm 20, boundary 240, good_min 3 | 0.0436 | 0.364 | 2.01 | 6.24 | 8.25 | 3.85 |
| uniform | storm 20, boundary 240, good_min 3 | 1.32 | 1.32 | 3.04 | 8 | 8.25 | 2.23 |
| markov | storm 20, boundary 240, good_min 2 | 0.0115 | 0.114 | 0.844 | 7.97 | 508 | 477 |
| composition | storm 20, boundary 240, good_min 2 | 0.0474 | 0.384 | 2.12 | 15.2 | 508 | 176 |
| uniform | storm 20, boundary 240, good_min 2 | 1.54 | 2.01 | 2.01 | 420 | 508 | 15.3 |

For storms of 20 the total number of hits with `good_min` 3 is below 10, so the column for 10 is limited by
that. Matches that overlap in the target count as one (issue #18); before, the values at 0.01 and 0.1 were 0.0382 and 0.21 (storm 20, good_min 3), and
0.0283 and 0.18 (storm 20, good_min 2). With a single composition for the whole target, as before issue #8 was fixed, the values of the Markov background at 0.01 and 0.1 were
0.0245 and 0.107 (default), 0.0275 and 0.141 (good_min 3), 0.0398 and 0.182 (storm 20, good_min 3), and 0.0306 and 0.167 (storm 20, good_min 2).

Only the Markov background is usable; with uniform base frequencies almost every random hit looks
significant.

## Divergence

Simulated pairs with known kappa: 8 scenarios, 7 values of kappa, 20 runs each. They start from a random
sequence of 1.9 Mb or from one real genome (GCA_027359595.1). "Varying" means that kappa differs along the genome, "missing" that part of the
reference is absent from the target. In codon scenarios kappa is the CUD value, otherwise the UD value.

- **Error**: mean estimate minus the true value, for the average over hits, the average over all storms,
  and the corrected estimate.
- **Coverage**: how often the 95% interval contains the true value.
- **Reliable**: how often the estimate is marked `reliable`.

### Random starting sequence

| Scenario | Kappa | Over hits | Over storms | Corrected | Coverage | Reliable |
|---|---|---|---|---|---|---|
| uniform | 0.02 | +0.0000 | -0.0000 | -0.0000 | 100% | 100% |
| uniform | 0.05 | +0.0001 | +0.0000 | +0.0001 | 90% | 100% |
| uniform | 0.10 | -0.0002 | -0.0001 | -0.0000 | 80% | 100% |
| uniform | 0.15 | -0.0010 | +0.0019 | -0.0000 | 100% | 100% |
| uniform | 0.20 | -0.0090 | +0.0156 | -0.0000 | 100% | 100% |
| uniform | 0.25 | -0.0397 | +0.0696 | -0.0007 | 95% | 15% |
| uniform | 0.30 | -0.0828 | +0.1654 | +0.0007 | 95% | 10% |
| varying | 0.02 | -0.0005 | -0.0006 | -0.0000 | 100% | 100% |
| varying | 0.05 | -0.0034 | -0.0034 | -0.0002 | 100% | 100% |
| varying | 0.10 | -0.0160 | -0.0125 | -0.0017 | 100% | 100% |
| varying | 0.15 | -0.0406 | -0.0250 | -0.0037 | 95% | 60% |
| varying | 0.20 | -0.0726 | -0.0402 | -0.0060 | 100% | 15% |
| varying | 0.25 | -0.1121 | -0.0581 | -0.0150 | 80% | 5% |
| varying | 0.30 | -0.1602 | -0.0829 | -0.0224 | 90% | 0% |
| missing 20% | 0.02 | +0.0004 | +0.0188 | +0.0005 | 20% | 100% |
| missing 20% | 0.05 | +0.0003 | +0.0184 | +0.0004 | 50% | 100% |
| missing 20% | 0.10 | +0.0000 | +0.0172 | +0.0002 | 85% | 100% |
| missing 20% | 0.15 | -0.0006 | +0.0184 | +0.0005 | 75% | 100% |
| missing 20% | 0.20 | -0.0089 | +0.0315 | +0.0010 | 85% | 95% |
| missing 20% | 0.25 | -0.0393 | +0.0826 | +0.0033 | 75% | 5% |
| missing 20% | 0.30 | -0.0825 | +0.1757 | +0.0010 | 85% | 0% |
| missing 50% | 0.02 | +0.0009 | +0.0563 | +0.0010 | 0% | 100% |
| missing 50% | 0.05 | +0.0008 | +0.0547 | +0.0010 | 10% | 100% |
| missing 50% | 0.10 | +0.0006 | +0.0515 | +0.0009 | 55% | 100% |
| missing 50% | 0.15 | -0.0004 | +0.0506 | +0.0008 | 75% | 100% |
| missing 50% | 0.20 | -0.0089 | +0.0606 | +0.0008 | 95% | 50% |
| missing 50% | 0.25 | -0.0394 | +0.1099 | +0.0059 | 85% | 0% |
| missing 50% | 0.30 | -0.0824 | +0.1995 | +0.0055 | 65% | 0% |
| varying, missing 50% | 0.02 | +0.0004 | +0.0558 | +0.0012 | 100% | 100% |
| varying, missing 50% | 0.05 | -0.0024 | +0.0514 | +0.0010 | 100% | 100% |
| varying, missing 50% | 0.10 | -0.0148 | +0.0401 | +0.0005 | 100% | 90% |
| varying, missing 50% | 0.15 | -0.0367 | +0.0273 | -0.0010 | 95% | 40% |
| varying, missing 50% | 0.20 | -0.0779 | +0.0055 | +0.0196 | 85% | 0% |
| varying, missing 50% | 0.25 | -0.1189 | -0.0155 | +0.0120 | 85% | 5% |
| varying, missing 50% | 0.30 | -0.1579 | -0.0342 | +0.0054 | 95% | 0% |
| varying, missing 20%, indels | 0.02 | +0.0008 | +0.0192 | +0.0015 | 85% | 100% |
| varying, missing 20%, indels | 0.05 | -0.0007 | +0.0173 | +0.0028 | 100% | 100% |
| varying, missing 20%, indels | 0.10 | -0.0130 | +0.0084 | +0.0048 | 95% | 95% |
| varying, missing 20%, indels | 0.15 | -0.0361 | -0.0025 | +0.0055 | 95% | 25% |
| varying, missing 20%, indels | 0.20 | -0.0748 | -0.0194 | +0.0203 | 90% | 5% |
| varying, missing 20%, indels | 0.25 | -0.1170 | -0.0394 | +0.0322 | 90% | 0% |
| varying, missing 20%, indels | 0.30 | -0.1570 | -0.0603 | +0.0254 | 95% | 0% |
| codon | 0.02 | +0.0003 | +0.0000 | +0.0000 | 100% | 100% |
| codon | 0.05 | +0.0002 | +0.0000 | +0.0001 | 100% | 100% |
| codon | 0.10 | +0.0001 | -0.0001 | +0.0001 | 100% | 100% |
| codon | 0.15 | +0.0001 | -0.0000 | +0.0002 | 100% | 100% |
| codon | 0.20 | +0.0000 | -0.0001 | +0.0002 | 95% | 100% |
| codon | 0.25 | -0.0002 | -0.0003 | +0.0001 | 100% | 100% |
| codon | 0.30 | -0.0006 | -0.0002 | -0.0001 | 100% | 100% |
| codon, varying, missing 20% | 0.02 | +0.0011 | +0.0554 | +0.0012 | 95% | 100% |
| codon, varying, missing 20% | 0.05 | +0.0004 | +0.0523 | +0.0014 | 100% | 100% |
| codon, varying, missing 20% | 0.10 | -0.0027 | +0.0474 | +0.0008 | 100% | 100% |
| codon, varying, missing 20% | 0.15 | -0.0090 | +0.0391 | +0.0008 | 100% | 100% |
| codon, varying, missing 20% | 0.20 | -0.0178 | +0.0300 | -0.0011 | 100% | 100% |
| codon, varying, missing 20% | 0.25 | -0.0319 | +0.0196 | -0.0049 | 100% | 100% |
| codon, varying, missing 20% | 0.30 | -0.0590 | +0.0039 | -0.0151 | 90% | 100% |

### Real starting sequence

| Scenario | Kappa | Over hits | Over storms | Corrected | Coverage | Reliable |
|---|---|---|---|---|---|---|
| uniform | 0.02 | +0.0045 | -0.0002 | -0.0001 | 85% | 100% |
| uniform | 0.05 | +0.0030 | -0.0006 | -0.0003 | 80% | 100% |
| uniform | 0.10 | +0.0008 | -0.0013 | -0.0005 | 70% | 100% |
| uniform | 0.15 | -0.0018 | -0.0002 | -0.0004 | 80% | 100% |
| uniform | 0.20 | -0.0114 | +0.0118 | +0.0006 | 95% | 100% |
| uniform | 0.25 | -0.0426 | +0.0597 | +0.0043 | 100% | 30% |
| uniform | 0.30 | -0.0903 | +0.1314 | +0.0400 | 100% | 0% |
| varying | 0.02 | +0.0040 | -0.0008 | -0.0002 | 100% | 100% |
| varying | 0.05 | -0.0002 | -0.0039 | -0.0005 | 100% | 100% |
| varying | 0.10 | -0.0155 | -0.0144 | -0.0024 | 100% | 100% |
| varying | 0.15 | -0.0397 | -0.0261 | -0.0062 | 85% | 75% |
| varying | 0.20 | -0.0748 | -0.0437 | -0.0072 | 85% | 15% |
| varying | 0.25 | -0.1150 | -0.0627 | -0.0074 | 90% | 5% |
| varying | 0.30 | -0.1582 | -0.0838 | -0.0066 | 100% | 0% |
| missing 20% | 0.02 | +0.0047 | +0.0183 | +0.0002 | 80% | 100% |
| missing 20% | 0.05 | +0.0036 | +0.0174 | +0.0001 | 95% | 100% |
| missing 20% | 0.10 | +0.0010 | +0.0158 | -0.0000 | 90% | 100% |
| missing 20% | 0.15 | -0.0017 | +0.0161 | +0.0002 | 100% | 100% |
| missing 20% | 0.20 | -0.0108 | +0.0271 | +0.0078 | 60% | 5% |
| missing 20% | 0.25 | -0.0420 | +0.0734 | +0.0102 | 80% | 5% |
| missing 20% | 0.30 | -0.0896 | +0.1438 | +0.0558 | 90% | 5% |
| missing 50% | 0.02 | +0.0054 | +0.0556 | +0.0010 | 25% | 100% |
| missing 50% | 0.05 | +0.0040 | +0.0534 | +0.0007 | 60% | 100% |
| missing 50% | 0.10 | +0.0016 | +0.0501 | +0.0008 | 75% | 100% |
| missing 50% | 0.15 | -0.0012 | +0.0486 | +0.0008 | 90% | 100% |
| missing 50% | 0.20 | -0.0112 | +0.0573 | +0.0093 | 85% | 15% |
| missing 50% | 0.25 | -0.0425 | +0.0988 | +0.0240 | 75% | 5% |
| missing 50% | 0.30 | -0.0892 | +0.1717 | +0.0349 | 70% | 0% |
| varying, missing 50% | 0.02 | +0.0047 | +0.0553 | +0.0016 | 85% | 100% |
| varying, missing 50% | 0.05 | +0.0004 | +0.0504 | +0.0014 | 100% | 100% |
| varying, missing 50% | 0.10 | -0.0127 | +0.0392 | +0.0007 | 100% | 95% |
| varying, missing 50% | 0.15 | -0.0394 | +0.0232 | +0.0072 | 95% | 20% |
| varying, missing 50% | 0.20 | -0.0731 | +0.0067 | +0.0334 | 95% | 0% |
| varying, missing 50% | 0.25 | -0.1153 | -0.0154 | +0.0503 | 90% | 0% |
| varying, missing 50% | 0.30 | -0.1543 | -0.0362 | +0.0160 | 95% | 0% |
| varying, missing 20%, indels | 0.02 | +0.0053 | +0.0188 | +0.0015 | 85% | 100% |
| varying, missing 20%, indels | 0.05 | +0.0020 | +0.0161 | +0.0028 | 100% | 100% |
| varying, missing 20%, indels | 0.10 | -0.0110 | +0.0075 | +0.0060 | 95% | 100% |
| varying, missing 20%, indels | 0.15 | -0.0365 | -0.0048 | +0.0106 | 85% | 15% |
| varying, missing 20%, indels | 0.20 | -0.0730 | -0.0221 | +0.0278 | 70% | 10% |
| varying, missing 20%, indels | 0.25 | -0.1156 | -0.0418 | +0.0095 | 95% | 0% |
| varying, missing 20%, indels | 0.30 | -0.1537 | -0.0642 | +0.0119 | 90% | 0% |
| codon | 0.02 | +0.0155 | -0.0002 | -0.0001 | 95% | 100% |
| codon | 0.05 | +0.0134 | -0.0006 | -0.0003 | 85% | 100% |
| codon | 0.10 | +0.0105 | -0.0012 | -0.0007 | 70% | 100% |
| codon | 0.15 | +0.0077 | -0.0019 | -0.0010 | 70% | 100% |
| codon | 0.20 | +0.0052 | -0.0026 | -0.0013 | 65% | 100% |
| codon | 0.25 | +0.0028 | -0.0030 | -0.0013 | 65% | 100% |
| codon | 0.30 | +0.0007 | -0.0034 | -0.0015 | 50% | 100% |
| codon, varying, missing 20% | 0.02 | +0.0165 | +0.0542 | +0.0013 | 80% | 100% |
| codon, varying, missing 20% | 0.05 | +0.0140 | +0.0515 | +0.0011 | 100% | 100% |
| codon, varying, missing 20% | 0.10 | +0.0079 | +0.0460 | +0.0013 | 100% | 100% |
| codon, varying, missing 20% | 0.15 | +0.0004 | +0.0383 | +0.0001 | 100% | 100% |
| codon, varying, missing 20% | 0.20 | -0.0123 | +0.0271 | -0.0007 | 100% | 100% |
| codon, varying, missing 20% | 0.25 | -0.0310 | +0.0144 | -0.0071 | 100% | 100% |
| codon, varying, missing 20% | 0.30 | -0.0518 | +0.0022 | -0.0139 | 85% | 95% |

## What the results show

- For kappa of 0.02 to 0.2 the averages are off by up to 0.078 (over hits) and 0.061 (over storms). The
  corrected estimate is off by at most 0.011 up to a kappa of 0.15.
- At a kappa of 0.2 the correction fails when divergence varies and regions are missing: errors reach
  0.033. In the conditions with errors above 0.01, at most 15% of the runs are marked reliable.
- `reliable` lowers the risk but does not remove it. For kappa up to 0.2, single estimates marked reliable
  were off by up to 0.051; above that, by up to 0.10.
- The rule against fits of either none or many absent storms (issue #17) has a price: at a kappa of 0.15, 77% of the runs are marked reliable instead
  of 82%, and 51% instead of 60% at 0.2. Most of the runs lost have varying divergence and nothing missing, with a mean error below 0.008.
- Coverage is low mainly where the intervals are very narrow. In 24 of the 26 conditions with a kappa up
  to 0.15 and coverage below 90%, at least 90% of the runs are reliable; there a small systematic error is
  larger than the sampling error.
- With indels, kappa is overestimated by 0.0015 to 0.0060 up to 0.10: k-mers broken by an indel count as
  divergence.

## Blocks

Measured on 2026-12-31 with `bench/validate_blocks.py`, `bench/short_kmers.py` and
`bench/compare_minimap2.py`. The method is described in [BLOCKS.md](BLOCKS.md).

| Criterion | Result |
|---|---|
| At least 95% of inversions and translocations found (kappa up to 0.1, at least 5 kb) | Met: 99% to 100% |
| Median breakpoint error at most 1200 bases | Met: 6 to 20 bases |
| No block with E < 0.01 on decoys | Met with default parameters. With other parameters 4 to 10 in 1308 comparisons, where up to 13 are expected |
| Issue #1: all clouds match when a genome is compared with itself | Met: one block of 1,898,940 bases. This is `over_genome`; `over_storms` still depends on hits and is 0.9998 |

### Rearrangements

Genomes of 1.9 Mb, starting from random or real sequence, with 10 inversions and 10 translocations of 5 to
50 kb; 20 genomes per row and starting sequence. "Varying" means that kappa differs along the genome, with
indels. An event counts as found if blocks with E of at most 0.01 on the right strand and within 500 bases of the right diagonal
cover at least half of it. Breakpoint errors are only measured for events found.

| Start | Scenario | Kappa | Event | Found | Breakpoint error, median | 95% | Genome in blocks |
|---|---|---|---|---|---|---|---|
| random | uniform | 0.02 | inversion | 100.0% | 6 | 23 | 100.0% |
| random | uniform | 0.02 | translocation | 100.0% | 7 | 23 | 100.0% |
| random | uniform | 0.05 | translocation | 100.0% | 9 | 45 | 99.9% |
| random | uniform | 0.05 | inversion | 100.0% | 10 | 41 | 99.9% |
| random | uniform | 0.10 | inversion | 100.0% | 19 | 77 | 99.9% |
| random | uniform | 0.10 | translocation | 100.0% | 19 | 89 | 99.9% |
| random | uniform | 0.15 | translocation | 100.0% | 32 | 122 | 99.8% |
| random | uniform | 0.15 | inversion | 100.0% | 35 | 133 | 99.8% |
| random | uniform | 0.20 | translocation | 100.0% | 51 | 227 | 99.7% |
| random | uniform | 0.20 | inversion | 100.0% | 50 | 203 | 99.7% |
| random | uniform | 0.25 | inversion | 85.5% | 73 | 339 | 97.5% |
| random | uniform | 0.25 | translocation | 86.5% | 72 | 314 | 97.5% |
| random | varying, indels | 0.02 | inversion | 100.0% | 6 | 27 | 100.0% |
| random | varying, indels | 0.02 | translocation | 100.0% | 7 | 27 | 100.0% |
| random | varying, indels | 0.05 | inversion | 100.0% | 9 | 46 | 99.9% |
| random | varying, indels | 0.05 | translocation | 100.0% | 9 | 45 | 99.9% |
| random | varying, indels | 0.10 | inversion | 100.0% | 18 | 105 | 99.7% |
| random | varying, indels | 0.10 | translocation | 99.0% | 20 | 136 | 99.7% |
| random | varying, indels | 0.15 | inversion | 92.0% | 27 | 409 | 95.7% |
| random | varying, indels | 0.15 | translocation | 95.5% | 28 | 505 | 95.7% |
| random | varying, indels | 0.20 | inversion | 80.0% | 39 | 5556 | 83.4% |
| random | varying, indels | 0.20 | translocation | 79.0% | 45 | 6816 | 83.4% |
| random | varying, indels | 0.25 | translocation | 72.0% | 51 | 7603 | 70.3% |
| random | varying, indels | 0.25 | inversion | 67.5% | 52 | 8535 | 70.3% |
| real | uniform | 0.02 | translocation | 100.0% | 6 | 22 | 100.0% |
| real | uniform | 0.02 | inversion | 100.0% | 7 | 27 | 100.0% |
| real | uniform | 0.05 | inversion | 100.0% | 11 | 43 | 99.9% |
| real | uniform | 0.05 | translocation | 100.0% | 11 | 48 | 99.9% |
| real | uniform | 0.10 | inversion | 100.0% | 20 | 93 | 99.9% |
| real | uniform | 0.10 | translocation | 100.0% | 19 | 70 | 99.9% |
| real | uniform | 0.15 | inversion | 100.0% | 34 | 169 | 99.8% |
| real | uniform | 0.15 | translocation | 100.0% | 34 | 151 | 99.8% |
| real | uniform | 0.20 | translocation | 100.0% | 54 | 288 | 99.7% |
| real | uniform | 0.20 | inversion | 100.0% | 58 | 263 | 99.7% |
| real | uniform | 0.25 | inversion | 86.5% | 68 | 324 | 97.9% |
| real | uniform | 0.25 | translocation | 89.5% | 70 | 360 | 97.9% |
| real | varying, indels | 0.02 | translocation | 100.0% | 7 | 29 | 100.0% |
| real | varying, indels | 0.02 | inversion | 100.0% | 6 | 29 | 100.0% |
| real | varying, indels | 0.05 | inversion | 100.0% | 10 | 45 | 99.9% |
| real | varying, indels | 0.05 | translocation | 100.0% | 11 | 52 | 99.9% |
| real | varying, indels | 0.10 | translocation | 99.0% | 16 | 123 | 99.5% |
| real | varying, indels | 0.10 | inversion | 99.0% | 18 | 122 | 99.5% |
| real | varying, indels | 0.15 | inversion | 93.0% | 26 | 385 | 95.8% |
| real | varying, indels | 0.15 | translocation | 94.0% | 26 | 262 | 95.8% |
| real | varying, indels | 0.20 | inversion | 85.0% | 45 | 3953 | 85.5% |
| real | varying, indels | 0.20 | translocation | 80.5% | 37 | 2925 | 85.5% |
| real | varying, indels | 0.25 | translocation | 64.0% | 65 | 5608 | 70.2% |
| real | varying, indels | 0.25 | inversion | 70.5% | 48 | 6826 | 70.2% |

From a kappa of 0.15 on, varying divergence leaves events unfound or found only in part: the most diverged
segments have no hits.

What each step adds, for uniform divergence and a random starting sequence (inversions found, genome in
blocks):

| Kappa | Storms with hits only | And nearby storms | And extension with 8-mers |
|---|---|---|---|
| 0.10 | 100.0%, 99.3% | 100.0%, 99.8% | 100.0%, 99.9% |
| 0.15 | 100.0%, 98.6% | 100.0%, 99.6% | 100.0%, 99.8% |
| 0.20 | 93.0%, 88.9% | 100.0%, 98.9% | 100.0%, 99.7% |
| 0.25 | 3.0%, 18.0% | 72.5%, 67.3% | 85.5%, 97.5% |

### Choice of the shorter k-mer

Fraction of homologous windows of 1200 bases that are recognised next to a known diagonal, in a band of 100
bases, if at most 1% of windows in a reversed genome are. No indels / one indel per 20 substitutions:

| Kappa | k = 6 | k = 7 | k = 8 | k = 9 | k = 10 | k = 12 |
|---|---|---|---|---|---|---|
| 0.20 | 100% / 100% | 100% / 100% | 100% / 100% | 100% / 100% | 100% / 100% | 100% / 100% |
| 0.25 | 100% / 100% | 100% / 100% | 100% / 100% | 100% / 100% | 99% / 98% | 96% / 93% |
| 0.30 | 100% / 99% | 100% / 98% | 100% / 94% | 97% / 90% | 86% / 69% | 74% / 69% |
| 0.35 | 100% / 85% | 96% / 78% | 86% / 59% | 77% / 57% | 47% / 29% | 43% / 38% |
| 0.40 | 92% / 38% | 77% / 34% | 48% / 18% | 40% / 22% | 17% / 7% | 20% / 14% |

k = 6 and 7 find more, but need thresholds of 6 and 3 random matches; k = 8 was chosen as the more
specific. Bands of 50 to 250 bases gave nearly the same result with k = 8, and 500 bases a worse one.

### Decoys

The reversed genomes as above, with 12 other reference genomes. Number of blocks in 1308 comparisons with an
E-value up to the threshold; the expected number is at most 1308 times the threshold.

| Parameters | 1e-6 | 0.0001 | 0.01 | 0.1 | 1 | 10 |
|---|---|---|---|---|---|---|
| default | 0 | 0 | 0 | 0 | 3 | 3 |
| good_min 3 | 0 | 0 | 4 | 14 | 17 | 17 |
| storm 20, boundary 240, good_min 3 | 0 | 1 | 5 | 15 | 18 | 18 |
| storm 20, boundary 240, good_min 2 | 0 | 1 | 10 | 27 | 107 | 314 |

E-values of blocks are upper bounds, so fewer random blocks than the threshold says are normal.

### Comparison with minimap2

Ten random pairs of real genomes, minimap2 2.31 with `-x asm20`. "Placed alike" is the fraction of the bases
aligned by minimap2 that a block puts at the same place, within 200 bases plus the length difference of the
block.

| Reference | Target | Aligned by minimap2 | In blocks | Placed alike |
|---|---|---|---|---|
| GCA_017696175.1 | GCA_027359415.1 | 0.3% | 13.7% | 99.8% |
| GCA_017644405.1 | GCA_027359415.1 | 0.3% | 17.7% | 99.7% |
| GCA_000015705.1 | GCA_027359525.1 | 0.4% | 1.2% | 96.1% |
| GCA_000760255.1 | GCA_017644605.2 | 0.1% | 10.7% | 96.7% |
| GCA_017644645.1 | GCA_019324925.1 | 90.6% | 90.9% | 99.0% |
| GCA_000759885.1 | GCA_017696015.1 | 86.7% | 90.8% | 99.1% |
| GCA_017644485.1 | GCA_000760035.1 | 86.7% | 88.0% | 98.8% |
| GCA_000015665.1 | GCA_019325115.1 | 29.9% | 82.4% | 99.6% |
| GCA_003208055.1 | GCA_019325105.1 | 0.3% | 13.7% | 98.5% |
| GCA_019324885.1 | GCA_027359575.1 | 0.4% | 14.4% | 99.5% |

The larger share in blocks is expected, as `asm20` is meant for divergence up to a few percent. Whether the
additional regions are all homologous has not been checked independently; the decoys suggest so.

## Expanded clouds

Measured on 2027-01-01 with `bench/validate_clouds.py`. The method is described in [CLOUDS.md](CLOUDS.md).
Genomes used for evaluation were never used to expand the clouds.

| Criterion | Result |
|---|---|
| At the same rate of false hits, more sensitive than seeds on genomes not used for expansion | Met on real and simulated genomes |
| Compared with all k-mers at one difference | More storms are hit in every test but one (71.0% against 68.4% for the middle genomes with default parameters). **Less of the genome is in blocks** |
| The order of the genomes does not matter | Met: identical files (`expanded_clouds_find_more_and_do_not_depend_on_order`) |

Each table shows the fraction of storms with a hit. For each kind of clouds, the E-value threshold is the one that
gives 0.1 hits per comparison with the reversed evaluation genomes. "In blocks" is the fraction of the
reference in blocks with an E-value up to 0.01.

### Real genomes

Four random references. For each, 54 random genomes were used for expansion and 30 others for
evaluation. Genomes are grouped by the fraction of the reference in blocks found with seeds, so the groups differ
between the two sets of parameters. The threshold rests on 12 false hits in 120 comparisons, so it is
uncertain.

Parameters: default

| Clouds | Threshold | Far (55): storms hit | Middle (6): storms hit | Near (59): storms hit | Far: in blocks | Middle: in blocks | Near: in blocks |
|---|---|---|---|---|---|---|---|
| Seeds only | 0.13 | 1.4% | 66.0% | 87.0% | 5.7% | 69.3% | 90.0% |
| Observed variants, 1 round | 0.1 | 7.4% | 68.3% | 90.0% | 19.4% | 71.0% | 90.2% |
| Observed variants, 2 rounds (default) | 0.1 | 9.3% | 68.4% | 90.0% | 20.2% | 71.0% | 90.2% |
| Observed variants, 4 rounds | 0.1 | 9.5% | 68.4% | 90.0% | 20.4% | 71.0% | 90.2% |
| All k-mers at one difference | 0.27 | 3.4% | 70.9% | 88.8% | 27.1% | 73.5% | 90.5% |

Parameters: storm 20, boundary 240, good_min 2

| Clouds | Threshold | Far (37): storms hit | Middle (23): storms hit | Near (60): storms hit | Far: in blocks | Middle: in blocks | Near: in blocks |
|---|---|---|---|---|---|---|---|
| Seeds only | 0.084 | 0.6% | 12.6% | 77.6% | 3.2% | 41.1% | 90.0% |
| Observed variants, 1 round | 0.16 | 1.3% | 21.6% | 87.6% | 8.5% | 58.4% | 90.1% |
| Observed variants, 2 rounds (default) | 0.16 | 1.8% | 23.8% | 87.6% | 9.1% | 58.5% | 90.2% |
| Observed variants, 4 rounds | 0.16 | 2.0% | 23.9% | 87.7% | 9.2% | 58.5% | 90.2% |
| All k-mers at one difference | 0.13 | 1.3% | 17.7% | 85.6% | 19.3% | 60.2% | 90.6% |

Far, middle and near: below 30%, 30% to 80%, and above 80% of the reference in blocks of seeds. The number
of genomes is in brackets.

### Simulated genomes

The first 1 Mb of a real genome with five clades at the given kappa, each with 8 genomes for expansion and 4
for evaluation that differ from their clade by a kappa of 0.03. Rates vary along the genome and are higher at every third
site. The evaluation genomes thus have close relatives among those used for expansion, which favours
observed variants. Only hits at the true position count.

Parameters: default

| Clouds | Threshold | Kappa 0.15 (20): storms hit | Kappa 0.2 (20): storms hit | Kappa 0.25 (20): storms hit | Kappa 0.3 (20): storms hit | Kappa 0.15: in blocks | Kappa 0.2: in blocks | Kappa 0.25: in blocks | Kappa 0.3: in blocks |
|---|---|---|---|---|---|---|---|---|---|
| Seeds only | 0.14 | 78.4% | 61.2% | 46.8% | 35.5% | 100.0% | 98.2% | 94.1% | 81.9% |
| Observed variants, 1 round | 0.078 | 97.9% | 89.4% | 78.0% | 65.1% | 100.0% | 98.5% | 95.3% | 85.7% |
| Observed variants, 2 rounds (default) | 0.078 | 97.9% | 89.4% | 78.1% | 65.5% | 100.0% | 98.6% | 95.3% | 86.0% |
| Observed variants, 4 rounds | 0.078 | 97.9% | 89.4% | 78.1% | 65.5% | 100.0% | 98.6% | 95.3% | 86.0% |
| All k-mers at one difference | 0.2 | 92.7% | 79.9% | 64.8% | 54.4% | 100.0% | 99.7% | 98.0% | 95.5% |

Parameters: storm 20, boundary 240, good_min 2

| Clouds | Threshold | Kappa 0.15 (20): storms hit | Kappa 0.2 (20): storms hit | Kappa 0.25 (20): storms hit | Kappa 0.3 (20): storms hit | Kappa 0.15: in blocks | Kappa 0.2: in blocks | Kappa 0.25: in blocks | Kappa 0.3: in blocks |
|---|---|---|---|---|---|---|---|---|---|
| Seeds only | 0.12 | 50.7% | 36.4% | 26.7% | 18.9% | 100.0% | 98.3% | 94.7% | 85.0% |
| Observed variants, 1 round | 0.12 | 94.9% | 84.0% | 70.8% | 58.4% | 100.0% | 98.6% | 95.4% | 86.4% |
| Observed variants, 2 rounds (default) | 0.12 | 95.0% | 84.1% | 70.9% | 58.8% | 100.0% | 98.6% | 95.4% | 86.6% |
| Observed variants, 4 rounds | 0.12 | 95.0% | 84.1% | 70.9% | 58.8% | 100.0% | 98.6% | 95.4% | 86.6% |
| All k-mers at one difference | 0.12 | 81.4% | 64.2% | 50.3% | 39.4% | 100.0% | 99.7% | 98.0% | 95.4% |

### What the results show

- Observed variants help most where they are needed: far genomes. Near genomes change little.
- The second round adds little and further rounds almost nothing. No round found a variant in a reversed
  genome.
- Trying all k-mers at one difference covers more of the genome with blocks, up to 27% against 20% for far real
  genomes, but takes about 15 times as long (measured with default parameters) as observed variants. No false block appeared.
- With observed variants, hits are at most twice as many as E-values of 0.01 to 10 say; see [below](#e-values-with-expanded-clouds).
  With all k-mers at one difference and storms of 20, E-values were too small (0.1 false hits needed a threshold of 0.017) until overlapping
  matches counted as one (issue #18); now it is 0.13.
  Blocks are not affected: none of the 120 comparisons with reversed genomes had one with E <= 0.01.
- In the simulation, 2% to 5% of the hits with default parameters are not at the true position, also with seeds
  alone (1% to 3%). The sequence is real, so these may be repeats; this was not checked.

### E-values with expanded clouds

Issue [#8](https://github.com/LifeWorks/RiffStorm/issues/8): with one composition for the whole target, expanded clouds had too many
significant hits in reversed genomes. The most significant ones lay in regions with about 34% GC of genomes with about 50% GC, where k-mers of a
reference with 31% GC are much more common than in the rest of the genome. Now the model follows the composition along the target.

Eight random references that were used neither for the development of the correction nor above, each expanded with 54 genomes and
compared with the 54 others, reversed: 432 comparisons. Mean number of hits per comparison with an E-value up to the
threshold; a perfect model gives the threshold itself.

| Parameters | Clouds | Model | 0.001 | 0.01 | 0.1 | 1 | 10 |
|---|---|---|---|---|---|---|---|
| default | Expanded | One composition | 0.028 | 0.095 | 0.41 | 2.2 | 14 |
| default | Expanded | Local composition | 0 | 0.014 | 0.074 | 0.64 | 5.7 |
| default | Expanded | Local, overlaps count once | 0 | 0.0093 | 0.065 | 0.56 | 5.2 |
| default | Seeds | One composition | 0.0023 | 0.019 | 0.10 | 0.93 | 7.6 |
| default | Seeds | Local composition | 0 | 0.0046 | 0.074 | 0.62 | 5.5 |
| default | Seeds | Local, overlaps count once | 0 | 0.0046 | 0.069 | 0.59 | 5.2 |
| storm 20, boundary 240, good_min 2 | Expanded | One composition | 0.0093 | 0.021 | 0.15 | 1.6 | 12 |
| storm 20, boundary 240, good_min 2 | Expanded | Local composition | 0.0069 | 0.019 | 0.13 | 1.3 | 10 |
| storm 20, boundary 240, good_min 2 | Expanded | Local, overlaps count once | 0.0023 | 0.0069 | 0.051 | 0.81 | 8 |
| storm 20, boundary 240, good_min 2 | Seeds | One composition | 0.0069 | 0.025 | 0.14 | 1.6 | 10 |
| storm 20, boundary 240, good_min 2 | Seeds | Local composition | 0.0093 | 0.021 | 0.10 | 1.3 | 9.3 |
| storm 20, boundary 240, good_min 2 | Seeds | Local, overlaps count once | 0.0023 | 0.0069 | 0.065 | 0.98 | 8 |

At the same rate of 0.1 false hits per comparison, the correction finds slightly more in the same genomes, not reversed. Mean number of storms with a hit in
the 209 distant genomes (fewer than 300 storms with a hit of seeds with E <= 1e-6): 226 instead of 207 with expanded clouds and 42.5 instead of 40.5 with seeds
(default parameters), and 684 instead of 679 and 105 instead of 103 (storm 20). In the other genomes the change is below 0.3%.
Counting overlapping matches once (issue #18) gives 227 and 42.5 (default parameters), and 708 and 107 (storm 20).

The values at 0.001 and 0.01 rest on 0 to 41 hits. All genomes are *Prochlorococcus* and relatives; others were not tested.

## Reads of a sample

Measured on 2027-01-01 with `bench/validate_reads.py`, 100 repeats per condition. The method is described in
[READS.md](READS.md). A sample has 100,000 fragments with reads of 150 bases and 0.5% errors. A known fraction of them
comes from a diverged copy of a random real genome, the rest from elsewhere. If kappa varies, it does so between
regions of 5 to 20 kb, with a coefficient of variation of 0.5.

| Criterion | Result |
|---|---|
| Intervals cover the true fraction in 90% to 98% of the samples, for fractions of 0.1% to 50% and kappa up to 0.15 | **Partly met.** With pairs and unrelated background, 96.6% over all 32 conditions together. Of the single conditions, 22 are within the range, 10 above it, and none below it. Single reads at a kappa of 0.15 reach only 72% for a fraction of 0.1% |
| Bias at a larger kappa is reported | See the table |
| Memory does not depend on the number of reads | Met: see [PERFORMANCE.md](PERFORMANCE.md#reads) |

The tables show the median of the estimated fraction divided by the true one and, in brackets, how often the 95%
interval covers the true fraction. With 100 repeats, a true coverage of 95% gives 91% to 99%.

### Pairs, with unrelated background

| Kappa | Varies | 0.1% of reads | 1.0% of reads | 10.0% of reads | 50.0% of reads | Chance of a hit | Reliable |
|---|---|---|---|---|---|---|---|
| 0.02 | no | 1.00 (91%) | 1.00 (98%) | 1.00 (100%) | 1.00 (99%) | 100% | 99% |
| 0.02 | yes | 1.00 (96%) | 1.00 (98%) | 1.00 (97%) | 1.00 (99%) | 100% | 99% |
| 0.05 | no | 1.00 (96%) | 1.00 (95%) | 1.00 (100%) | 1.00 (100%) | 100% | 100% |
| 0.05 | yes | 1.00 (95%) | 1.00 (95%) | 1.00 (100%) | 1.00 (99%) | 99% | 100% |
| 0.1 | no | 1.01 (95%) | 1.00 (98%) | 1.00 (99%) | 1.00 (100%) | 95% | 100% |
| 0.1 | yes | 1.00 (96%) | 0.99 (98%) | 0.99 (98%) | 0.99 (97%) | 84% | 78% |
| 0.15 | no | 1.08 (90%) | 1.03 (93%) | 1.01 (98%) | 1.00 (100%) | 54% | 0% |
| 0.15 | yes | 0.86 (90%) | 0.95 (91%) | 0.97 (95%) | 0.94 (95%) | 62% | 7% |
| 0.2 | no | 1.88 (85%) | 1.21 (84%) | 1.05 (87%) | 1.05 (92%) | 13% | 0% |
| 0.2 | yes | 0.85 (86%) | 0.90 (86%) | 0.98 (95%) | 0.89 (91%) | 43% | 0% |
| 0.3 | no | 960 (25%) | 96 (72%) | 1.30 (62%) | 1.97 (46%) | 0% | 0% |
| 0.3 | yes | 0.39 (76%) | 0.76 (73%) | 0.70 (84%) | 0.94 (73%) | 25% | 0% |

### Single reads, with unrelated background

| Kappa | Varies | 0.1% of reads | 1.0% of reads | 10.0% of reads | 50.0% of reads | Chance of a hit | Reliable |
|---|---|---|---|---|---|---|---|
| 0.05 | yes | 0.99 (90%) | 1.00 (96%) | 1.00 (99%) | 1.00 (99%) | 97% | 90% |
| 0.15 | yes | 1.14 (72%) | 0.93 (90%) | 0.95 (92%) | 0.96 (99%) | 53% | 1% |

### Pairs, with background from related genomes that are also references

The background comes from up to five other real genomes, given as references too.

| Kappa | Varies | 0.1% of reads | 1.0% of reads | 10.0% of reads | 50.0% of reads | Chance of a hit | Reliable |
|---|---|---|---|---|---|---|---|
| 0.05 | yes | 1.01 (90%) | 1.00 (98%) | 1.00 (99%) | 1.00 (99%) | 99% | 93% |
| 0.15 | yes | 0.85 (91%) | 0.91 (89%) | 0.93 (93%) | 0.90 (91%) | 65% | 7% |

### Pairs, with background from related genomes that are not references

The same background, but only one reference. Measured on 2026-12-31 with an earlier version, and not repeated.

| Kappa | Varies | 0.1% of reads | 1.0% of reads | 10.0% of reads | 50.0% of reads | Chance of a hit | Reliable |
|---|---|---|---|---|---|---|---|
| 0.05 | yes | 568 (0%) | 56 (0%) | 5.07 (4%) | 1.49 (14%) | 92% | 83% |
| 0.15 | yes | 601 (0%) | 55 (0%) | 5.99 (4%) | 1.47 (24%) | 78% | 61% |

### Close and distant relatives together

Another 10% of the pairs come from a second copy of the same reference, diverged independently at a kappa of 0.13. The
estimate should be the sum of both groups. 40 repeats of 200,000 pairs; "was" is the version with only one group of
relatives, on other samples ([issue #11](https://github.com/LifeWorks/RiffStorm/issues/11)).

| Kappa of the close group | 0.1% of reads | 1% of reads | 10% of reads | 50% of reads |
|---|---|---|---|---|
| 0 | 0.99 (95%); was 1.21 (60%) | 0.96 (100%); was 9.09 (0%) | 0.98 (92%); was 1.55 (10%) | 0.99 (90%); was 0.95 (5%) |
| 0.02 | 1.00 (92%); was 1.05 (95%) | 1.06 (92%); was 1.33 (22%) | 0.99 (92%); was 0.90 (8%) | 1.00 (98%); was 0.95 (2%) |
| 0.05 | 0.97 (98%); was 0.99 (92%) | 1.00 (95%); was 1.00 (95%) | 0.95 (85%); was 0.92 (10%) | 0.96 (68%); was 0.96 (5%) |
| 0.1 | 0.95 (92%); was 0.97 (92%) | 0.96 (98%); was 0.97 (88%) | 0.96 (90%); was 0.97 (88%) | 0.98 (98%); was 0.97 (85%) |

- Over all conditions, 92% of the intervals cover the truth (47% before), and 86% of those of `reliable` estimates (41%
  before). On the same samples, this is slightly less than just before the correction of the number of clouds (94% and 89%,
  [issue #12](https://github.com/LifeWorks/RiffStorm/issues/12)), which lowers all estimates a little.
- The weakest case is a kappa of 0.05 with 50% of the reads: 4% too low, and covered in 68%. The groups are then too alike
  to tell them apart, and the fit with one group is slightly wrong.
- Measured before that correction: if the distant group has a kappa of 0.25, most of its reads cannot be found. `reliable` is then true in 17% of 640
  samples (42% before). All these intervals overlap the range from the close group alone to the sum of both, a weak
  criterion. The estimate itself can be more than 10% below the sum.

The limit for the kappa of each group, 0.2, was added after a first round, in which the second group was sometimes fitted
to reads that leave no hits. The numbers here are from new random samples.

### Nearly identical references

If two references are nearly identical, nothing in the reads tells which one they come from
([issue #13](https://github.com/LifeWorks/RiffStorm/issues/13)). In 480 samples with several references, the genome of interest
shared at least 90% of its 24-mers with another reference in 27. Their reads were then split at random: 1 of these 27 intervals
covered the truth, and estimates were up to 112 times too high. Below 50%, 97% to 98% were covered at a kappa of 0.05.

Such references are now listed in `similar`, never marked `reliable`, and their interval goes from 0 to the sum of the upper ends. The
limit, 80% of the sequence in exact matches of 24 bases, was chosen from those samples. On new samples, 400 for both
versions, except that the last two rows count all 800 samples of the new version:

| Samples | Before | Now |
|---|---|---|
| All, covered | 88.0% | 93.2% |
| All `reliable` ones, covered | 83% | 90% |
| With a nearly identical reference (22), covered | 9% | 100%, with very wide intervals |
| Others at a kappa of 0.05, covered | 96.2% | 96.2% (372 samples) |
| Others at a kappa of 0.15, covered | 89.1% | 90.6% (382 samples) |

### What the results show

- Up to a kappa of 0.1, the median estimate is within 2% of the truth with unrelated background.
- At 0.15, 40% to 50% of the reads have no hit. Estimates are right if the divergence is the same everywhere, except for the smallest
  fraction. If it varies, they are 3% to 15% too low, because the shape of the variation is not known. Some intervals are too
  narrow ([issue #9](https://github.com/LifeWorks/RiffStorm/issues/9)).
- At 0.2 and above, fractions cannot be used. Small ones can be wrong by orders of magnitude, and
  `reliable` is almost always false.
- `reliable` is not a guarantee. With unrelated background and a kappa up to 0.1 it is right in 97% of the samples. At
  0.15 it is rarely true (29 of 800 samples), and then only 45% of the intervals cover the truth.
- **If relatives of the reference are in the sample but not among the references, their reads are counted too**, and
  the fraction can be hundreds of times that of the genome itself. `reliable` does not detect this.
  With these relatives as references, this bias is gone, unless two references are nearly identical.
- Not tested in the simulations: uneven coverage of genomes, trimmed reads, and other read lengths.

## Reads of a real sample

Measured on 2026-12-31 with `bench/check_real_reads.py` on one sample: SRR5720288, 12,150,878 pairs of 150 bases from
seawater at 5 m depth, station ALOHA in the North Pacific, 20 August 2003. The files match the checksums of the European
Nucleotide Archive. The reads were not trimmed. The true composition is unknown, so the tests below
check consistency and known additions.

The first look at the reads showed a defect, which is fixed: unknown bases (`N`) were counted as divergence
([issue #10](https://github.com/LifeWorks/RiffStorm/issues/10)). Results for reads without them, as in the simulations above, do not change.

### Known additions

Simulated pairs from a diverged genome were added to 20 disjoint parts of 200,000 pairs, with six references, one for
each ecotype. The expected value is what the part had before plus the addition. Before means the estimate if most of its
reads have a hit (MIT9312) and otherwise the fraction `detected` (the other two). The table shows the median of the estimate
divided by the expected value and, in brackets, how often the interval covers the expected value.

| Added genome | In the sample before | Added | Kappa 0.02 | Kappa 0.05 | Kappa 0.1 | Kappa 0.15 |
|---|---|---|---|---|---|---|
| SS120 (LLII) | 0.006% | 1% | 1.00 (100%) | 1.01 (100%) | 1.01 (100%) | 1.00 (85%), not reliable |
| SS120 (LLII) | 0.006% | 10% | 1.00 (100%) | 1.00 (100%) | 1.00 (95%) | 0.99 (95%), not reliable |
| MED4 (HLI) | 0.25% | 1% | 1.40 (0%) | 1.43 (0%), not reliable | 1.56 (0%), not reliable | 3.65 (0%), not reliable |
| MED4 (HLI) | 0.25% | 10% | 1.06 (0%), not reliable | 1.01 (70%) | 1.03 (90%) | 1.10 (100%), not reliable |
| MIT9312 (HLII) | 11.5% | 1% | 0.97 (95%) | 0.99 (100%) | 1.00 (100%) | 0.99 (100%) |
| MIT9312 (HLII) | 11.5% | 10% | 1.00 (100%) | 0.95 (95%) | 0.99 (100%) | 0.95 (100%), not reliable |

"Not reliable" means in more than half of the parts. Measured on 2027-01-01.

- A genome that is nearly absent from the sample is found at the right fraction, up to a kappa of 0.1 with
  good intervals.
- With only one group of relatives, close relatives of MIT9312 added to its distant ones were estimated 7% too low
  without any interval covering the expected value, although `reliable` was true
  ([issue #11](https://github.com/LifeWorks/RiffStorm/issues/11)). With two groups this is fixed.
- The price is that `reliable` is true less often. Of the 20 parts without additions, it was true for MIT9312 in
  all before, and now in 8. In the others a second group is possible but not clear, and the upper end of the interval rises
  from about 13% to as much as 26%. The value changes little: 11.5% instead of 11.6%.
- For MED4 the expected value is itself too low, because the fraction `detected` misses diverged relatives. The estimates are
  0.1 to 0.7 percentage points above it up to a kappa of 0.1, more at 0.15, and may or may not be right. At a kappa of 0.02 and 1% added, they are marked `reliable`.

### Comparison with minimap2

One million pairs, one reference at a time, minimap2 2.31 with the preset `sr`.

| Reference | Hits of RiffStorm | Hits of minimap2 | Of pairs with 200 aligned bases, found by RiffStorm | Same place | Only RiffStorm | Expected by chance |
|---|---|---|---|---|---|---|
| MIT9312 | 86,719 | 71,445 | 98.8% | 94.5% | 17,821 | 8 |
| MED4 | 21,003 | 11,325 | 93.8% | 91.5% | 11,558 | 18 |
| SS120 | 2,109 | 1,550 | 98.5% | 94.1% | 898 | 80 |

"Same place" is within 200 bases, for pairs that both find. Whether the hits that only RiffStorm has are real was
not checked further; the number expected by chance comes from reversed reads and may be too low
(random hits can concentrate in a few regions, as in [issue #8](https://github.com/LifeWorks/RiffStorm/issues/8)). Divergence cannot be compared: minimap2 counts differences only where it can align.

### Repeated estimates

The estimates for MIT9312 in 20 disjoint parts of 200,000 pairs spread over 0.48 percentage points (95% range) around
11.6%. The mean interval is 2.4 points wide. This was measured before the second group of relatives was added; now it
is wider in the parts where a second group is possible. Intervals are thus wider than the sampling error, as they also include
the uneven coverage of the genome and the choice of the model.

### Choice of references

One million pairs.

| References | Pairs with a hit | Reliable estimates |
|---|---|---|
| MIT9312 | 8.7% | 11.6% (10.3% to 13.0%) |
| One for each of six ecotypes | 8.9% | None; MIT9312 is 11.5% (10.5% to 14.7%) |
| These and four more HLII genomes | 10.9% | AS9601 5.1%, MIT9301 4.0%; MIT9312, MIT9215 and MIT9202 found in 1.0% to 1.1% each, not reliable |

Most hits are to HLII genomes, which are known to dominate warm surface water. For the other ecotypes less
than 0.3% of the pairs are found, and the extrapolated `fraction` is meaningless: up to 63% for one reference, and 123% for all
together. All of these were marked as not reliable. The program now prints `detected` instead in such cases.

All 109 genomes of *Prochlorococcus* and relatives at once, with 200,000 pairs: 13.2% of the pairs have a hit. 67 genomes have another one
that is too similar to tell apart, and only 5 estimates are reliable. Give one genome of each group of similar ones.

### Other samples

Measured on 2027-01-01: the first million pairs of each sample, with one reference for each of six ecotypes at once. minimap2 got the
same six genomes together (preset `sr`), and each pair counts for the genomes of its primary alignments. The expectations were
written down before the samples were analysed. All files match the checksums of the archive.

| Sample | Origin | Expected |
|---|---|---|
| ERR599140 | Mediterranean Sea, surface, reads of about 96 bases | mostly HLI |
| SRR5720286 | North Atlantic (BATS), 10 m | mostly HLII |
| SRR5788302 | South Atlantic, 40 degrees south, 6 m | mostly HLI |
| SRR5788244 | South Pacific, 4580 m | almost nothing |
| SRR5720287 | North Pacific (ALOHA), 115 m, same day as SRR5720288 | still much HLII, clearly more LLI |

Fraction of pairs found, RiffStorm (`detected`) / minimap2:

| Reference | SRR5720288 (Pacific, 5 m) | ERR599140 | SRR5720286 | SRR5788302 | SRR5788244 | SRR5720287 (115 m) |
|---|---|---|---|---|---|---|
| MED4 (HLI) | 0.247% / 0.276% | 9.546% / 9.096% | 0.053% / 0.050% | 1.106% / 0.977% | 0.127% / 0.107% | 0.052% / 0.048% |
| MIT9312 (HLII) | 8.610% / 7.023% | 0.101% / 0.113% | 0.979% / 0.790% | 0.029% / 0.030% | 0.051% / 0.036% | 0.447% / 0.361% |
| NATL2A (LLI) | 0.014% / 0.023% | 0.858% / 0.827% | 0.013% / 0.009% | 0.167% / 0.145% | 0.011% / 0.012% | 2.541% / 2.023% |
| SS120 (LLII) | 0.005% / 0.018% | 0.015% / 0.010% | 0.014% / 0.011% | 0.008% / 0.013% | 0.010% / 0.006% | 0.027% / 0.027% |
| MIT9211 (LLIII) | 0.001% / 0.019% | 0.005% / 0.009% | 0.004% / 0.008% | 0.006% / 0.017% | 0.001% / 0.005% | 0.013% / 0.022% |
| MIT9313 (LLIV) | 0.008% / 0.122% | 0.021% / 0.022% | 0.010% / 0.112% | 0.027% / 0.298% | 0.019% / 0.072% | 0.003% / 0.126% |

- In the three other surface samples the dominant ecotype is the expected one, and both programs agree on it. Where both find more than 0.1%
  of the pairs, apart from MIT9313, the two differ by at most 26%.
- At station ALOHA, LLI rises from 0.014% at 5 m to 2.5% at 115 m, as expected. HLII falls from 8.6% to 0.45%, more than expected:
  LLI is found five times as often.
- minimap2 finds 4 to 43 times more pairs for MIT9313, except in ERR599140. In these five samples, 87% to 94% of the
  alignments lie in three pieces of 5 kb, with a median length of 28 to 34 bases. In SRR5788302, where the sequences were looked at,
  they are repeats of three bases (`GCT`, `AAC`). They do not show that this ecotype is present.
- In the six samples, 30% to 93% of the alignments to SS120 and MIT9211 lie in three pieces of 5 kb as well. Hits of
  about 0.01% to such a reference therefore do not show that it is present.
- The deep sample is not empty: 0.13% of the pairs hit MED4. Their alignments are spread over 287 of its 332 pieces of 5 kb, so
  this is DNA of a close relative. Whether it sank from the surface or got into the sample otherwise cannot be seen from the reads.
- Reliable estimates: MED4 9.8% (9.2% to 10.3%) in ERR599140 and MIT9312 1.23% (1.12% to 1.38%) in SRR5720286. All others are
  marked as not reliable, and some of their values are meaningless, up to 38%. This includes NATL2A in SRR5720287, the dominant one: its relatives
  there are so diverged (kappa 0.19) that only 45% of their pairs have a hit. Use `detected`, 2.5%, as a lower bound. For NATL2A in ERR599140 (0.92%, 0.86% to 1.12%) the interval of kappa is
  0.056 wide, just above the limit of 0.05.

Repeated estimates in 20 disjoint parts of 200,000 pairs, for references of which at least half of the pairs have a hit:

| Sample | Reference | Mean | Spread (95% range) | Mean width of the interval | Reliable parts |
|---|---|---|---|---|---|
| ERR599140 | MED4 | 9.81% | 0.31% | 1.14% | 20 |
| ERR599140 | NATL2A | 0.91% | 0.13% | 0.38% | 9 |
| SRR5720286 | MIT9312 | 1.29% | 0.12% | 0.31% | 20 |
| SRR5788302 | MED4 | 1.60% | 2.20% | 1.69% | 8 |
| SRR5788302 | NATL2A | 0.24% | 0.12% | 0.46% | 2 |

The large spread for MED4 in SRR5788302 comes from relatives with a kappa of about 0.11, close to the limit, and mostly from one part with an estimate of 3.8%, which is
marked as not reliable. The reliable parts all lie between 1.28% and 1.41%.

Simulated pairs added to 20 parts of the deep sample, as [above](#known-additions):

| Added genome | In the sample before | Added | Kappa 0.02 | Kappa 0.05 | Kappa 0.1 | Kappa 0.15 |
|---|---|---|---|---|---|---|
| SS120 (LLII) | 0.011% | 1% | 0.99 (100%) | 1.02 (100%) | 1.02 (95%) | 1.07 (85%), not reliable |
| SS120 (LLII) | 0.011% | 10% | 1.00 (100%) | 1.00 (100%) | 1.00 (95%) | 0.99 (95%), not reliable |
| MED4 (HLI) | 0.124% | 1% | 1.12 (55%), not reliable | 1.02 (100%) | 1.15 (55%) | 1.54 (40%), not reliable |
| MED4 (HLI) | 0.124% | 10% | 1.00 (95%) | 1.00 (100%) | 1.00 (100%) | 1.02 (100%), not reliable |
| MIT9312 (HLII) | 0.049% | 1% | 1.05 (80%), not reliable | 1.01 (100%) | 1.06 (95%) | 1.06 (100%), not reliable |
| MIT9312 (HLII) | 0.049% | 10% | 1.00 (100%) | 1.00 (100%) | 1.01 (100%) | 0.92 (100%), not reliable |

The values for MED4 with 1% added compare with an expected value that is too low, as in the first sample: the 0.12% before is the fraction `detected`.

### A sample of known composition

Measured on 2027-01-01 with `bench/check_mock_community.py` on the ZymoBIOMICS standards, which mix eight bacteria and two yeasts:
ERR2984773 (even, pairs of 151 bases) and ERR2935805 (logarithmic, pairs of 101 bases), both from
[Nicholls et al.](https://doi.org/10.1093/gigascience/giz043), first million pairs unless stated otherwise. The genomes of the strains are version 3 of those of the manufacturer;
reads differ from them in at most 0.35% of the bases, so they are the right strains. None of this was used to develop the program.

The DNA that was sequenced differs from the nominal composition, as extraction is not equally good for all species. The estimates are therefore
compared with minimap2, which got all ten genomes together; pairs that fit several strains equally well are divided in proportion to the others.

**The genomes of the strains as references,** together with seven genomes of relatives that are not in the sample:

| Strain | Nominal, even | minimap2 | RiffStorm | Nominal, log | minimap2 | RiffStorm |
|---|---|---|---|---|---|---|
| *Pseudomonas aeruginosa* | 12% | 15.75% | 15.78% (15.53% to 16.03%) | 8.9% | 10.93% | 10.94% (10.67% to 11.24%) |
| *Escherichia coli* | 12% | 12.39% | 12.42% (12.14% to 12.65%) | 0.089% | 0.0754% | 0.0748% (0.0693% to 0.0815%) |
| *Salmonella enterica* | 12% | 12.84% | 12.86% (12.63% to 13.08%) | 0.089% | 0.0795% | 0.0788% (0.0732% to 0.0838%) |
| *Lactobacillus fermentum* | 12% | 10.48% | 10.50% (9.62% to 11.36%) | 0.0089% | 0.0094% | 0.0093% (0.0070% to 0.0114%) |
| *Enterococcus faecalis* | 12% | 11.60% | 11.62% (11.20% to 11.94%) | 0.00089% | 0.0055% | found in 0.0009%, at most 87% |
| *Staphylococcus aureus* | 12% | 9.85% | 9.86% (9.62% to 10.22%) | 0.000089% | 0.00% | none, not reliable |
| *Listeria monocytogenes* | 12% | 11.25% | 11.26% (10.95% to 11.58%) | 89.1% | 87.13% | 87.31% (86.99% to 87.62%) |
| *Bacillus subtilis* | 12% | 11.63% | 11.65% (11.32% to 11.99%) | 0.89% | 0.82% | 0.82% (0.79% to 0.86%) |
| *Saccharomyces cerevisiae* | 2% | 1.57% | 1.56% (1.43% to 1.73%) | 0.89% | 0.61% | 0.60% (0.55% to 0.67%) |
| *Cryptococcus neoformans* | 2% | 1.37% | 1.38% (1.31% to 1.49%) | 0.00089% | 0.0007% | 0.0006% (0.0002% to 0.0032%), not reliable |

- Every reliable estimate is within 2% of that of minimap2, and its interval covers it, from 87% down to 0.009% of the pairs.
- For *E. faecalis* in the logarithmic sample, RiffStorm finds 0.0009% (`detected`), which is the nominal value. The higher value of minimap2
  probably comes from conserved reads of *L. monocytogenes*. With fewer than about 50 pairs, no estimate is reliable.
- The seven relatives that are not in the samples are found in at most 0.0057% of the pairs, and have no reliable estimate.

**Relatives as references,** as if the genomes of the strains were not known: one for each species, even sample. A reference that lacks parts of the
genome of the strain cannot account for their reads. Expected is a range: from the pairs in parts that minimap2 aligns between the two genomes, to
all pairs of the strain.

| Reference | Differences between the genomes | Expected | Estimate | Chance of a hit | Kappa | Reliable |
|---|---|---|---|---|---|---|
| PAO1 | 0.006 | 14.17% to 15.75% | 14.34% (14.04% to 14.60%) | 1.00 | 0.027 | yes |
| K-12 MG1655 | 0.003 | 11.03% to 12.39% | 11.27% (10.93% to 11.57%) | 1.00 | 0.023 | yes |
| LT2 | 0.011 | 12.10% to 12.84% | 12.38% (12.00% to 12.73%) | 1.00 | 0.030 | yes |
| IFO 3956 | 0.006 | 9.42% to 10.48% | 10.01% (9.11% to 11.03%) | 1.00 | 0.027 | yes |
| V583 | 0.009 | 10.41% to 11.60% | 10.66% (9.92% to 11.41%) | 1.00 | 0.029 | yes |
| NCTC 8325 | 0.009 | 9.12% to 9.85% | 9.27% (8.84% to 9.63%) | 1.00 | 0.029 | yes |
| EGD-e | 0.052 | 10.29% to 11.25% | 10.10% (9.76% to 10.66%) | 0.96 | 0.069 | yes |
| 168 | 0.070 | 10.45% to 11.63% | 10.78% (10.35% to 11.18%) | 0.88 | 0.096 | yes |
| P. paraeruginosa PA7 | 0.062 | 13.07% to 15.75% | 13.46% (13.04% to 14.54%) | 0.93 | 0.079 | yes |
| E. fergusonii | 0.088 | 7.78% to 12.39% | 8.20% (7.44% to 9.52%) | 0.82 | 0.100 | yes |
| S. bongori | 0.099 | 9.91% to 12.84% | 10.55% (10.11% to 11.20%) | 0.74 | 0.126 | yes |
| S. epidermidis | 0.183 | 2.68% to 9.85% | 4.42% (1.71% to 4.90%) | 0.18 | 0.426 | no |
| L. innocua | 0.112 | 9.63% to 11.25% | 10.16% (9.25% to 23.02%) | 0.65 | 0.143 | no |
| B. velezensis | 0.183 | 5.22% to 11.63% | none: found in 1.69%, at most 100% | 0.09 | | no |

- In both samples together, 18 estimates are reliable. 16 are in the expected range, the two others (EGD-e here, *E. fergusonii* in the logarithmic sample) less than 2% below it, and
  all intervals overlap it.
- Genomes with 10% differences or less are usually estimated well. Near 11% only some are, and with 18% there is no useful estimate.
- This needs a reference for each species. **One reference alone** also counts reads of other species in the sample, which share conserved
  parts: with only *S. enterica* LT2, the estimate is 16.4%, 28% more than all pairs of this strain, because of *E. coli*, and it
  is marked `reliable`. In the logarithmic sample, *S. aureus* NCTC 8325 alone is found in 0.97% of the pairs, although the strain has almost none;
  these are most likely reads of *L. monocytogenes* in conserved genes, and the estimate is not reliable. Together with the other references, none remain.

These tests showed a defect, which is fixed: a reference without hits of its own got a fraction of up to 99.9%
([issue #14](https://github.com/LifeWorks/RiffStorm/issues/14)). It now has none.

**The whole logarithmic sample,** 47,832,553 pairs, with the genomes of the ten strains as references. 99.53% of the pairs come from them
according to minimap2.

| Strain | Nominal | minimap2 | Found (`detected`) | Estimate | Reliable |
|---|---|---|---|---|---|
| *Listeria monocytogenes* | 89.1% | 87.52% | 87.71% | 87.74% (87.44% to 88.04%) | yes |
| *Pseudomonas aeruginosa* | 8.9% | 10.41% | 10.40% | 10.43% (10.18% to 10.69%) | yes |
| *Bacillus subtilis* | 0.89% | 0.811% | 0.802% | 0.808% (0.773% to 0.832%) | yes |
| *Saccharomyces cerevisiae* | 0.89% | 0.618% | 0.610% | 0.617% (0.573% to 0.669%) | yes |
| *Escherichia coli* | 0.089% | 0.0739% | 0.0730% | 0.0736% (0.0711% to 0.0760%) | yes |
| *Salmonella enterica* | 0.089% | 0.0816% | 0.0805% | 0.0810% (0.0783% to 0.0831%) | yes |
| *Lactobacillus fermentum* | 0.0089% | 0.00752% | 0.00739% | 0.00743% (0.00679% to 0.00810%) | yes |
| *Enterococcus faecalis* | 0.00089% | 0.00454% | 0.00086% | none, at most 10.6% | no |
| *Cryptococcus neoformans* | 0.00089% | 0.00040% | 0.00040% | 0.00040% (0.00034% to 0.00059%) | no |
| *Staphylococcus aureus* | 0.000089% | 0.00012% | 0.00009% | none, at most 0.17% | no |

- All seven reliable estimates are within 1.5% of minimap2, and their intervals cover it.
- *C. neoformans* is found with 196 hits, 6 of them by chance, as many as minimap2 finds (192). Its estimate fits, but its kappa is too uncertain to be
  marked reliable. Before [issue #15](https://github.com/LifeWorks/RiffStorm/issues/15) was fixed, it was missed: 933 chance hits were subtracted, although most
  came from reads that other references explain.
- *S. aureus* is found with 42 hits. Nominal are 43 pairs, and minimap2 has 58: one pair in a million is detected.
- *E. faecalis* and *S. aureus* are found close to their nominal values, but how many of their reads were missed cannot be estimated: a few weak hits also fit
  many very distant relatives. They therefore have only limits. Before [issue #16](https://github.com/LifeWorks/RiffStorm/issues/16) was fixed, they had estimates of 10.2%
  and 0.15%.

The fix of issue #15 was also tested on the other samples of this document. Reliable estimates changed by at most 2.8%, and most not at all. In the simulations with
several references, 763 of 800 intervals cover the true fraction (764 before), and with one reference and a kappa up to 0.15, 3155 of 3200 (3154 before).
The tables above for these samples are from before the fix.

**When fractions are not extrapolated** ([issue #16](https://github.com/LifeWorks/RiffStorm/issues/16)). The estimated chance of a hit (`sensitivity`) shows whether the
fraction can be estimated. In 6,937 simulated samples of the kinds above, estimates with a chance below 0.1 were up to about 1000 times too high. Above 0.1, the only ones more than
10 times too high had a nearly identical reference, which is reported as `similar`. Below 0.1, `reads` therefore gives only `detected` and an
upper limit. Checked with 7,280 new samples:

| | Samples | Result |
|---|---|---|
| With an estimate | 6,513 | 7 are more than 10 times too high, all with a nearly identical reference; their intervals cover the true fraction |
| With limits only | 670 | The true fraction is never above the upper limit, and once below `detected` |
| Nothing found | 97 | All with a kappa of 0.3 |

In the marine and mock samples, all remaining estimates are the same as before. In the tables above, estimates with a chance of a hit below
10% are from before this change; such references now have only limits.

Not tested: samples from soil, the gut or other complex environments, and mixtures of several strains of a species.

## Other bacteria

Measured on 2027-01-01 with `bench/validate_taxa.py`. For each group, 12 complete genomes came from NCBI RefSeq: a
well-known one and 11 drawn at random from the reference genomes of the group (at least 3 Mb, or 2 Mb for *Staphylococcus*).

| Group | Well-known genome | Length (Mb) | GC |
|---|---|---|---|
| *Staphylococcus* | *S. aureus* NCTC 8325 | 2.3 to 2.8 | 33% to 38% |
| *Bacillus* | *B. subtilis* 168 | 3.6 to 5.9 | 35% to 47% |
| Enterobacteriaceae | *E. coli* K-12 MG1655 | 4.2 to 5.8 | 50% to 58% |
| *Pseudomonas* | *P. aeruginosa* PAO1 | 4.3 to 6.9 | 57% to 67% |
| *Streptomyces* | *S. coelicolor* A3(2) | 7.6 to 11.8 | 70% to 73% |

The program recommends k = 13 for genomes longer than 4.2 Mb, which are most of them outside *Staphylococcus*.

### Random hits in other bacteria

Six references of each group against its 12 genomes reversed (72 comparisons per row). Mean number of hits per comparison with an
E-value up to the threshold; a perfect model gives the threshold itself.

| Group | k | Parameters | 0.01 | 0.1 | 1 | 10 |
|---|---|---|---|---|---|---|
| *Staphylococcus* | 12 | default | 0 | 0.0833 | 0.556 | 6.64 |
| *Staphylococcus* | 12 | good_min 3 | 0 | 0.0833 | 0.569 | 6.67 |
| *Staphylococcus* | 12 | storm 20, boundary 240, good_min 3 | 0.0278 | 0.111 | 1.07 | 5.86 |
| *Bacillus* | 12 | default | 0.0139 | 0.167 | 0.889 | 5.6 |
| *Bacillus* | 12 | good_min 3 | 0.0139 | 0.167 | 0.917 | 7.26 |
| *Bacillus* | 12 | storm 20, boundary 240, good_min 3 | 0 | 0.153 | 1.17 | 6.32 |
| Enterobacteriaceae | 12 | default | 0 | 0.0278 | 0.278 | 2.18 |
| Enterobacteriaceae | 12 | good_min 3 | 0 | 0.0278 | 0.5 | 5.69 |
| Enterobacteriaceae | 12 | storm 20, boundary 240, good_min 3 | 0 | 0.0417 | 0.431 | 3.17 |
| *Pseudomonas* | 12 | default | 0.0139 | 0.0417 | 0.5 | 5.38 |
| *Pseudomonas* | 12 | good_min 3 | 0.0139 | 0.0417 | 0.486 | 4.62 |
| *Pseudomonas* | 12 | storm 20, boundary 240, good_min 3 | 0.0139 | 0.139 | 0.889 | 8.11 |
| *Streptomyces* | 12 | default | 0.0139 | 0.0556 | 0.444 | 4.29 |
| *Streptomyces* | 12 | good_min 3 | 0.0139 | 0.0556 | 0.444 | 4.29 |
| *Streptomyces* | 12 | storm 20, boundary 240, good_min 3 | 0 | 0.139 | 0.556 | 6.96 |
| *Staphylococcus* | 13 | default | 0 | 0.0833 | 0.194 | 0.208 |
| *Staphylococcus* | 13 | good_min 3 | 0 | 0.0833 | 0.847 | 8.67 |
| *Staphylococcus* | 13 | storm 20, boundary 240, good_min 3 | 0.0139 | 0.208 | 0.333 | 0.403 |
| *Bacillus* | 13 | default | 0 | 0.0694 | 0.306 | 0.403 |
| *Bacillus* | 13 | good_min 3 | 0 | 0.0972 | 0.806 | 8.75 |
| *Bacillus* | 13 | storm 20, boundary 240, good_min 3 | 0.0417 | 0.264 | 0.764 | 4.18 |
| Enterobacteriaceae | 13 | default | 0 | 0.0139 | 0.0694 | 0.319 |
| Enterobacteriaceae | 13 | good_min 3 | 0 | 0.0417 | 0.528 | 5.25 |
| Enterobacteriaceae | 13 | storm 20, boundary 240, good_min 3 | 0.0556 | 0.111 | 0.306 | 0.542 |
| *Pseudomonas* | 13 | default | 0.0139 | 0.0417 | 0.0556 | 0.0694 |
| *Pseudomonas* | 13 | good_min 3 | 0.0139 | 0.0972 | 0.819 | 7.82 |
| *Pseudomonas* | 13 | storm 20, boundary 240, good_min 3 | 0.0556 | 0.153 | 0.569 | 1.15 |
| *Streptomyces* | 13 | default | 0 | 0.0833 | 0.528 | 6.11 |
| *Streptomyces* | 13 | good_min 3 | 0 | 0.0833 | 0.528 | 6.33 |
| *Streptomyces* | 13 | storm 20, boundary 240, good_min 3 | 0.111 | 0.194 | 1.72 | 7.82 |

The values for 10 are low where there are fewer than 10 hits in all. With 72 comparisons, fewer than one hit is expected at 0.01, so single values there are uncertain.

- With storms of 100, the values are at most 1.7 times the threshold. With all 12 references, *Bacillus* with k = 13 has 5 hits at 0.01 instead of 1.4 (second table).
- With storms of 20 and k = 12 they are at most 2.8 times the threshold at 0.01, and 1.5 times at 0.1.
- With storms of 20 and k = 13 they are still too high: up to 11 times at 0.01, and 2.6 times at 0.1.

Version 0.1.2 had far more false hits: up to 0.19 with default parameters and 11.4 with storms of 20 at the threshold of 0.01 (both *Streptomyces*, k = 13). If a storm contains
tandem repeats, several of its k-mers can be the same sequence shifted by a few bases. They match overlapping places, which was taken for several
coincidences (issue [#18](https://github.com/LifeWorks/RiffStorm/issues/18)). Now such matches count as one. In real pairs of these genomes, at most 0.3% fewer storms have a
hit with E <= 0.01. The table shows the hits with E <= 0.01 of all 12 references
(144 comparisons per row, so 1.4 are expected), for k = 13. A repeat means that at least 70% of 100 neighbouring bases equal the base
1 to 60 positions further on, which is true at 0% to 7% of random places:

| Group | Parameters | Hits, 0.1.2 | With a repeat in the reference | Hits now |
|---|---|---|---|---|
| *Staphylococcus* | default | 7 | 1 | 0 |
| *Bacillus* | default | 30 | 27 | 5 |
| Enterobacteriaceae | default | 22 | 14 | 1 |
| *Pseudomonas* | default | 6 | 4 | 1 |
| *Streptomyces* | default | 37 | 31 | 3 |
| *Staphylococcus* | storm 20, boundary 240, good_min 3 | 65 | 11 | 2 |
| *Bacillus* | storm 20, boundary 240, good_min 3 | 108 | 101 | 13 |
| Enterobacteriaceae | storm 20, boundary 240, good_min 3 | 152 | 124 | 8 |
| *Pseudomonas* | storm 20, boundary 240, good_min 3 | 152 | 92 | 11 |
| *Streptomyces* | storm 20, boundary 240, good_min 3 | 1410 | 1370 | 37 |

In *Staphylococcus* most of the repeats had periods above 60, which this definition misses. What is left are mostly places with the same kind of tandem repeat in both
genomes, where matches need not overlap.

### Divergence in other bacteria

Genomes simulated from the well-known one of each group: 6 scenarios, 5 values of kappa from 0.02 to 0.2, 20 runs each. Missing
segments were replaced by the same segments reversed, which keeps the composition. The table gives the number of conditions with a mean error of
the corrected kappa of at most 0.005, and the largest mean error for kappa up to 0.1.

| Group | k | Conditions within 0.005 | Largest error for kappa <= 0.1 | Coverage of the intervals |
|---|---|---|---|---|
| *Staphylococcus* | 12 | 26 of 30 | 0.0036 | 71% |
| *Bacillus* | 12 | 26 of 30 | 0.0044 | 78% |
| Enterobacteriaceae | 12 | 26 of 30 | 0.0043 | 73% |
| *Pseudomonas* | 12 | 23 of 30 | 0.0079 | 52% |
| *Streptomyces* | 12 | 25 of 30 | 0.0051 | 50% |
| *Staphylococcus* | 13 | 25 of 30 | 0.0036 | 68% |
| *Bacillus* | 13 | 26 of 30 | 0.0048 | 79% |
| Enterobacteriaceae | 13 | 26 of 30 | 0.0045 | 70% |
| *Pseudomonas* | 13 | 27 of 30 | 0.0045 | 61% |
| *Streptomyces* | 13 | 26 of 30 | 0.0041 | 54% |

- **With k = 13** the mean error of the corrected kappa is about as small as for *Prochlorococcus*.
- **With k = 12**, smaller than recommended, it is almost as good, except for *Pseudomonas* and *Streptomyces* at a kappa of 0.15 and 0.2 with missing regions.
- **The intervals** contain the true value less often than for *Prochlorococcus* (86%): 66% of the runs with k = 13. They leave out the systematic error.

Version 0.1.2 was wrong by up to 0.06 for *Streptomyces* and 0.034 for *Pseudomonas* with k = 12, and marked these runs `reliable`
(issue [#17](https://github.com/LifeWorks/RiffStorm/issues/17)). It took the expected number of random hits of a storm as their probability, and
did not notice if the data fit both no absent storms and many. Runs marked `reliable`, by the error of the corrected kappa (6000 runs for both k):

| Version | Up to 0.005 | 0.005 to 0.01 | 0.01 to 0.02 | Above 0.02 |
|---|---|---|---|---|
| 0.1.2 | 4762 | 308 | 203 | 285 |
| Now | 4949 | 281 | 61 | 31 |

The new rule for `reliable` was chosen with four of the ten combinations of group and k. What remains cannot be told from the data: in *Streptomyces* with k = 12, a kappa of 0.2 and
20% missing, no absent storms fit as well as the truth, and kappa comes out about 0.03 too high; 30% of these runs are still marked `reliable`.

The same correction matters for real genomes of *Prochlorococcus*. Of the pairs among 24 genomes, 79 have a kappa of 0.2 to 0.25 with k = 12. It rose
by 0.018 (median), and its median distance from the value with k = 14, where random hits are rare, fell from 0.033 to 0.015. For example, GCA_000759935.1 and
GCA_000015665.1 have 0.205 before and 0.231 now; k = 13 gives 0.229 with both versions. Below 0.15 the median change is at most 0.0002.

Expanded clouds, blocks and `reads` were not tested with the other bacteria.

## Not tested

Real genome pairs with a known kappa (there are none), expanded clouds, blocks and
`reads` with genomes other than *Prochlorococcus* and its relatives, values of k other than 12 and 13, and the effect of rearrangements on the kappa estimates.
