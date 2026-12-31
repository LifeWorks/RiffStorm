# Validation of the statistics

Measured on 2026-12-30 with `bench/validate_statistics.py`. The model is described in
[STATISTICS.md](STATISTICS.md). The acceptance criteria are those of [STAGE4_PLAN.md](STAGE4_PLAN.md).

## Summary

| Criterion | Result |
|---|---|
| Random hits within 2 times the expectation for E thresholds of 0.01 to 10 | Met for 0.1 to 10. **Not met at 0.01**: 2.4 to 4.0 times |
| Bias of corrected kappa at most 0.005 for kappa of 0.02 to 0.2 | **Partly met**: 67 of 80 conditions; 65 of the 67 in which at least 90% of the runs are `reliable` |
| 95% intervals cover the true value in 90% to 98% of the runs | **Not met**: 85% over all runs with kappa of 0.02 to 0.2; below 90% in 32 of 80 conditions |

In practice: use an E-value threshold stricter than the error rate you want, and read the kappa
intervals as sampling error only. They leave out a systematic error of about 0.001 to 0.002.

## Random hits

Targets are real *Prochlorococcus* genomes reversed without complementing, which keeps composition and
repeats but removes homology. 12 reference genomes, not used while the model was developed, were each
compared with 109 reversed genomes (1308 comparisons per row). The reversed genomes were also used during
development, and they are related to each other, so the comparisons are not independent.

Mean number of hits per comparison with an E-value up to the threshold. A perfect model gives the
threshold itself.

| Background | Parameters | 0.01 | 0.1 | 1 | 10 | All hits | Expected |
|---|---|---|---|---|---|---|---|
| markov | default | 0.0245 | 0.107 | 0.939 | 8.54 | 114 | 102 |
| composition | default | 0.235 | 1.33 | 8.65 | 57.7 | 114 | 13.3 |
| uniform | default | 112 | 112 | 113 | 114 | 114 | 0.451 |
| markov | good_min 3 | 0.0275 | 0.141 | 1.21 | 10.9 | 2945 | 3160 |
| composition | good_min 3 | 0.229 | 1.38 | 8.9 | 56.1 | 2945 | 974 |
| uniform | good_min 3 | 114 | 114 | 624 | 922 | 2945 | 13.6 |
| markov | storm 20, boundary 240, good_min 3 | 0.0398 | 0.182 | 1.72 | 5.49 | 8.25 | 6.57 |
| composition | storm 20, boundary 240, good_min 3 | 0.0956 | 0.54 | 2.88 | 7.12 | 8.25 | 3.85 |
| uniform | storm 20, boundary 240, good_min 3 | 2.19 | 2.19 | 3.91 | 8.25 | 8.25 | 2.23 |
| markov | storm 20, boundary 240, good_min 2 | 0.0306 | 0.167 | 1.59 | 10.2 | 508 | 425 |
| composition | storm 20, boundary 240, good_min 2 | 0.128 | 0.63 | 3.24 | 17.8 | 508 | 176 |
| uniform | storm 20, boundary 240, good_min 2 | 2.74 | 3.22 | 3.22 | 485 | 508 | 15.3 |

For storms of 20 the total number of hits with `good_min` 3 is below 10, so the column for 10 is limited by
that. Only the Markov background is usable; with uniform base frequencies almost every random hit looks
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
| uniform | 0.25 | -0.0397 | +0.0696 | -0.0007 | 95% | 45% |
| uniform | 0.30 | -0.0828 | +0.1654 | +0.0006 | 85% | 15% |
| varying | 0.02 | -0.0005 | -0.0006 | -0.0000 | 100% | 100% |
| varying | 0.05 | -0.0034 | -0.0034 | -0.0002 | 100% | 100% |
| varying | 0.10 | -0.0160 | -0.0125 | -0.0017 | 100% | 100% |
| varying | 0.15 | -0.0406 | -0.0250 | -0.0037 | 95% | 100% |
| varying | 0.20 | -0.0726 | -0.0402 | -0.0060 | 100% | 65% |
| varying | 0.25 | -0.1121 | -0.0581 | -0.0150 | 80% | 40% |
| varying | 0.30 | -0.1602 | -0.0829 | -0.0224 | 85% | 0% |
| missing 20% | 0.02 | +0.0004 | +0.0188 | +0.0005 | 20% | 100% |
| missing 20% | 0.05 | +0.0003 | +0.0184 | +0.0004 | 50% | 100% |
| missing 20% | 0.10 | +0.0000 | +0.0172 | +0.0002 | 85% | 100% |
| missing 20% | 0.15 | -0.0006 | +0.0184 | +0.0005 | 75% | 100% |
| missing 20% | 0.20 | -0.0089 | +0.0315 | +0.0010 | 85% | 95% |
| missing 20% | 0.25 | -0.0393 | +0.0826 | +0.0033 | 60% | 30% |
| missing 20% | 0.30 | -0.0825 | +0.1757 | +0.0010 | 75% | 5% |
| missing 50% | 0.02 | +0.0009 | +0.0563 | +0.0010 | 0% | 100% |
| missing 50% | 0.05 | +0.0008 | +0.0547 | +0.0010 | 10% | 100% |
| missing 50% | 0.10 | +0.0006 | +0.0515 | +0.0009 | 55% | 100% |
| missing 50% | 0.15 | -0.0004 | +0.0506 | +0.0008 | 75% | 100% |
| missing 50% | 0.20 | -0.0089 | +0.0606 | +0.0008 | 95% | 55% |
| missing 50% | 0.25 | -0.0394 | +0.1099 | +0.0059 | 70% | 15% |
| missing 50% | 0.30 | -0.0824 | +0.1995 | +0.0055 | 50% | 0% |
| varying, missing 50% | 0.02 | +0.0004 | +0.0558 | +0.0012 | 100% | 100% |
| varying, missing 50% | 0.05 | -0.0024 | +0.0514 | +0.0010 | 100% | 100% |
| varying, missing 50% | 0.10 | -0.0148 | +0.0401 | +0.0005 | 100% | 90% |
| varying, missing 50% | 0.15 | -0.0367 | +0.0273 | -0.0010 | 95% | 40% |
| varying, missing 50% | 0.20 | -0.0779 | +0.0055 | +0.0196 | 75% | 0% |
| varying, missing 50% | 0.25 | -0.1189 | -0.0155 | +0.0120 | 60% | 5% |
| varying, missing 50% | 0.30 | -0.1579 | -0.0342 | +0.0054 | 65% | 0% |
| varying, missing 20%, indels | 0.02 | +0.0008 | +0.0192 | +0.0015 | 85% | 100% |
| varying, missing 20%, indels | 0.05 | -0.0007 | +0.0173 | +0.0028 | 100% | 100% |
| varying, missing 20%, indels | 0.10 | -0.0130 | +0.0084 | +0.0048 | 95% | 95% |
| varying, missing 20%, indels | 0.15 | -0.0361 | -0.0025 | +0.0055 | 95% | 25% |
| varying, missing 20%, indels | 0.20 | -0.0748 | -0.0194 | +0.0203 | 65% | 10% |
| varying, missing 20%, indels | 0.25 | -0.1170 | -0.0394 | +0.0322 | 35% | 0% |
| varying, missing 20%, indels | 0.30 | -0.1570 | -0.0603 | +0.0255 | 55% | 0% |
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
| uniform | 0.02 | +0.0045 | -0.0002 | -0.0001 | 80% | 100% |
| uniform | 0.05 | +0.0030 | -0.0006 | -0.0003 | 80% | 100% |
| uniform | 0.10 | +0.0008 | -0.0013 | -0.0005 | 70% | 100% |
| uniform | 0.15 | -0.0018 | -0.0002 | -0.0005 | 80% | 100% |
| uniform | 0.20 | -0.0114 | +0.0118 | +0.0007 | 90% | 100% |
| uniform | 0.25 | -0.0426 | +0.0597 | +0.0039 | 75% | 75% |
| uniform | 0.30 | -0.0903 | +0.1314 | +0.0285 | 85% | 5% |
| varying | 0.02 | +0.0040 | -0.0008 | -0.0002 | 100% | 100% |
| varying | 0.05 | -0.0002 | -0.0039 | -0.0005 | 100% | 100% |
| varying | 0.10 | -0.0155 | -0.0144 | -0.0024 | 100% | 100% |
| varying | 0.15 | -0.0397 | -0.0261 | -0.0062 | 85% | 100% |
| varying | 0.20 | -0.0748 | -0.0437 | -0.0072 | 90% | 70% |
| varying | 0.25 | -0.1150 | -0.0627 | -0.0078 | 90% | 45% |
| varying | 0.30 | -0.1582 | -0.0838 | -0.0072 | 95% | 0% |
| missing 20% | 0.02 | +0.0047 | +0.0183 | +0.0002 | 80% | 100% |
| missing 20% | 0.05 | +0.0036 | +0.0174 | +0.0000 | 95% | 100% |
| missing 20% | 0.10 | +0.0010 | +0.0158 | -0.0002 | 95% | 100% |
| missing 20% | 0.15 | -0.0017 | +0.0161 | -0.0000 | 100% | 100% |
| missing 20% | 0.20 | -0.0108 | +0.0271 | +0.0073 | 55% | 30% |
| missing 20% | 0.25 | -0.0420 | +0.0734 | +0.0096 | 30% | 75% |
| missing 20% | 0.30 | -0.0896 | +0.1438 | +0.0314 | 75% | 15% |
| missing 50% | 0.02 | +0.0054 | +0.0556 | +0.0010 | 35% | 100% |
| missing 50% | 0.05 | +0.0040 | +0.0534 | +0.0006 | 70% | 100% |
| missing 50% | 0.10 | +0.0016 | +0.0501 | +0.0005 | 80% | 100% |
| missing 50% | 0.15 | -0.0012 | +0.0486 | +0.0004 | 90% | 100% |
| missing 50% | 0.20 | -0.0112 | +0.0573 | +0.0087 | 90% | 15% |
| missing 50% | 0.25 | -0.0425 | +0.0988 | +0.0202 | 50% | 30% |
| missing 50% | 0.30 | -0.0892 | +0.1717 | +0.0357 | 50% | 0% |
| varying, missing 50% | 0.02 | +0.0047 | +0.0553 | +0.0015 | 85% | 100% |
| varying, missing 50% | 0.05 | +0.0004 | +0.0504 | +0.0011 | 100% | 100% |
| varying, missing 50% | 0.10 | -0.0127 | +0.0392 | +0.0004 | 95% | 95% |
| varying, missing 50% | 0.15 | -0.0394 | +0.0232 | +0.0069 | 95% | 20% |
| varying, missing 50% | 0.20 | -0.0731 | +0.0067 | +0.0333 | 90% | 0% |
| varying, missing 50% | 0.25 | -0.1153 | -0.0154 | +0.0505 | 65% | 0% |
| varying, missing 50% | 0.30 | -0.1543 | -0.0362 | +0.0157 | 75% | 0% |
| varying, missing 20%, indels | 0.02 | +0.0053 | +0.0188 | +0.0014 | 85% | 100% |
| varying, missing 20%, indels | 0.05 | +0.0020 | +0.0161 | +0.0025 | 100% | 100% |
| varying, missing 20%, indels | 0.10 | -0.0110 | +0.0075 | +0.0058 | 95% | 100% |
| varying, missing 20%, indels | 0.15 | -0.0365 | -0.0048 | +0.0106 | 85% | 20% |
| varying, missing 20%, indels | 0.20 | -0.0730 | -0.0221 | +0.0275 | 40% | 25% |
| varying, missing 20%, indels | 0.25 | -0.1156 | -0.0418 | +0.0101 | 60% | 0% |
| varying, missing 20%, indels | 0.30 | -0.1537 | -0.0642 | +0.0104 | 50% | 0% |
| codon | 0.02 | +0.0155 | -0.0002 | -0.0001 | 90% | 100% |
| codon | 0.05 | +0.0134 | -0.0006 | -0.0003 | 85% | 100% |
| codon | 0.10 | +0.0105 | -0.0012 | -0.0007 | 70% | 100% |
| codon | 0.15 | +0.0077 | -0.0019 | -0.0010 | 65% | 100% |
| codon | 0.20 | +0.0052 | -0.0026 | -0.0013 | 60% | 100% |
| codon | 0.25 | +0.0028 | -0.0030 | -0.0013 | 60% | 100% |
| codon | 0.30 | +0.0007 | -0.0034 | -0.0015 | 50% | 100% |
| codon, varying, missing 20% | 0.02 | +0.0165 | +0.0542 | +0.0013 | 85% | 100% |
| codon, varying, missing 20% | 0.05 | +0.0140 | +0.0515 | +0.0011 | 100% | 100% |
| codon, varying, missing 20% | 0.10 | +0.0079 | +0.0460 | +0.0009 | 100% | 100% |
| codon, varying, missing 20% | 0.15 | +0.0004 | +0.0383 | -0.0005 | 100% | 100% |
| codon, varying, missing 20% | 0.20 | -0.0123 | +0.0271 | -0.0015 | 100% | 100% |
| codon, varying, missing 20% | 0.25 | -0.0310 | +0.0144 | -0.0079 | 100% | 100% |
| codon, varying, missing 20% | 0.30 | -0.0518 | +0.0022 | -0.0147 | 75% | 95% |

## What the results show

- For kappa of 0.02 to 0.2 the averages are off by up to 0.078 (over hits) and 0.061 (over storms). The
  corrected estimate is off by at most 0.011 up to a kappa of 0.15.
- At a kappa of 0.2 the correction fails when divergence varies and regions are missing: errors reach
  0.033. In the conditions with errors above 0.01, at most 25% of the runs are marked reliable.
- `reliable` lowers the risk but does not remove it. For kappa up to 0.2, single estimates marked reliable
  were off by up to 0.051; above that, by up to 0.10.
- Coverage is low mainly where the intervals are very narrow. In 25 of the 26 conditions with a kappa up
  to 0.15 and coverage below 90%, at least 90% of the runs are reliable; there a small systematic error is
  larger than the sampling error.
- With indels, kappa is overestimated by 0.0014 to 0.0058 up to 0.10: k-mers broken by an indel count as
  divergence.

## Not tested

Real genome pairs with a known kappa (there are none), genomes other than *Prochlorococcus* as a source of
decoys, values of k other than 12, and rearranged genomes.
