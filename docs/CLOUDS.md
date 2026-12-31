# Expanded clouds

By default a cloud holds one k-mer of the reference, its seed. `riffstorm expand` adds variants of the seeds
that occur at the same place in related genomes, and `riffstorm run --clouds` searches with them:

    riffstorm expand --ref genome1 -o clouds genome1.fna related*.fna
    riffstorm run --ref genome1 --clouds clouds/genome1.clouds.tsv -o output genome1.fna other.fna

The paper announces this step but does not describe a procedure. The rules below are those of RiffStorm.
How much it helps is measured in [VALIDATION.md](VALIDATION.md#expanded-clouds).

## Which variants are added

All genomes but the reference are searched, and [blocks](BLOCKS.md) with an E-value up to 1e-6 are used. The
k-mer of the target opposite a cloud that does not match is added if

- the nearest matching seeds on both sides are at most 500 bases away and on the same diagonal, so there
  is no indel between them (only seeds count here, not variants);
- it differs from the seed at one or two bases;
- it is not more common in the reference than 99% of the seeds are.

A cloud takes at most 20 variants (`--max-variants`), those seen in most genomes first. `--min-genomes`
asks for more than one genome.

By default there are two rounds (`--rounds`). A round searches all genomes with the same clouds and adds the
variants afterwards, so the order of the genomes does not matter. Each round also searches the reversed
genomes, in which every variant is false. If these give more than 1% as many variants as the real genomes,
the round adds nothing and expansion stops.

Output: `REFERENCE.clouds.tsv` with one variant per row (position, seed, variant, number of genomes, round),
and `REFERENCE.expand.json` with the numbers of each round.

## How variants are used

- A cloud matches if any of its k-mers does. E-values use the chance of all k-mers of a cloud, so more
  variants make a match worth less.
- A k-mer in more than one cloud of a storm is left out there, except as a seed. Otherwise one match would
  count several times.
- Divergence is still computed from seeds only, because P = (1 - kappa)^k does not hold for variants. In
  `summary.json`, all numbers in `cloud_stats` come from seeds, except `expanded` and the extent of the
  blocks. In `blocks.tsv`, `matches` counts seeds, and `variants` counts clouds matched by a variant only.
- `hits`, `mean_matches`, `variance_matches` and `max_matches` in `summary.json`, and `hits.tsv`, include
  variants.
- A cloud file fits only the reference and the k it was made with; anything else is an error.
