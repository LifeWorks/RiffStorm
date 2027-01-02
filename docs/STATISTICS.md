# Statistical model

Default mode only. Results of the checks are in [VALIDATION.md](VALIDATION.md).

## E-values

Each row of a hit table has two columns from a model in which the target has no homology:

- `expected_clouds`: how many clouds of the storm occur by chance within `boundary` of the hit.
- `evalue`: how many hits at least this surprising the whole comparison should have by chance. Hits
  below about 1e-50 are not told apart.

`expected_random_hits` in `summary.json` is the expected number of random hits of any score.

**Chance of a k-mer.** With `--background markov` (the default) the target is a random sequence whose
frequencies of neighbouring bases change along it, because regions with an unusual composition have many
more random matches than the average says (issue #8). The frequencies come from the sequence up to about 1000 bases
on both sides, pooled over all places with a similar GC content (steps of 3%). The chance near a position
is the mean over everything within `boundary`. Positions with a similar GC content within `boundary` are
treated as one class.

A k-mer that occurs n > 1 times in the target gets on average at least the chance (n - 1) / length, because
low-complexity k-mers are much more common than the model says; one occurrence is left out since it may be homologous.
`composition` uses only the base frequencies of the whole target, and `uniform` makes all bases equal, as in
the paper.

**Chance of a hit.** A random hit starts at a match of a cloud near the seed. Every other k-mer of the
storm then occurs within the boundary with a probability that depends on its chance and on the size of
the window. The number of clouds is a sum of independent events with different probabilities, and its
distribution is computed exactly. Equal k-mers in a storm count as one event (issue #7).

Different k-mers of a tandem repeat can be the same sequence, shifted by a few bases, and then match overlapping places in the target.
Such matches are one coincidence, not several (issue #18), so the E-value counts only clouds with matches that do not overlap. The column `clouds` counts all.
If fewer than `good_min` are left, the E-value is the expected number of random matches of any size that are at least as surprising.

**From hits to E-values.** How surprising a hit is depends on where it lies: it is the expected number of
random hits per position with at least as many clouds in its storm and strand, for positions of its class. The E-value is the
expected number of random hits, over all storms, strands and positions, that are at least as surprising.

Blocks use the average frequencies of the whole target.

No hits are removed. To keep only significant hits, filter on `evalue`.

## Divergence

`over_hits` and `over_storms` are simple averages. The first leaves out diverged regions, the second
counts missing regions as divergence. `corrected` is a maximum-likelihood fit of this model to the best
hit of each storm:

- a fraction `absent` of the storms has no homolog in the target;
- in the others, each cloud matches with a probability that differs between storms, following a beta
  distribution, so the number of matches is beta-binomial;
- a storm shows up only with `good_min` matches, at least one near the seed;
- every storm can have random hits, as given by the model above, and the best hit counts.

`match_rate` is the mean match rate of the storms that are present, without random matches. `kappa_ud`
and `kappa_cud` are means over these storms of 1 - P^(1/k) and 1 - P^(3/k). `kappa_cud` is the rate at
the variable sites, a third of all sites, as in Table 2 of the paper; the mean over all sites is a third
of it.

The 95% intervals come from 200 bootstrap samples of blocks of up to 20 neighbouring storms. The random
numbers are fixed, so results are reproducible.

**When not to trust it.** Beyond a certain divergence, storms that are absent and storms that are too
diverged look the same. `reliable` is false if fewer than 20 storms have hits, if the interval of
`kappa_ud` is wider than 0.05, or if that of `absent` is wider than 0.2 or
reaches from none to more than 0.1. If the best fit has no absent storms, each bootstrap sample is also fitted from a start with many.

## Choosing k

A warning appears if a genome has more than 4^k / 4 bases, with the smallest k that avoids it.
`--max-occurrences N` skips k-mers that occur more than N times in the target, counting both strands.
`masked_clouds` in `summary.json` tells how many clouds were skipped; they do not count in match rates.
