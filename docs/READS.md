# Reads of a sample

`riffstorm reads` estimates which fraction of the reads of a sample comes from genomes like the references:

    riffstorm reads -o output --reads sample_1.fastq.gz --mates sample_2.fastq.gz genome1.fna genome2.fna

Reads may be FASTA or FASTQ, gzipped or not. Without `--mates`, reads are single. The original has no such
step; the paper only announces it. How well it works is measured in
[VALIDATION.md](VALIDATION.md#reads-of-a-sample), also with
[real samples](VALIDATION.md#reads-of-a-real-sample) and
[one of known composition](VALIDATION.md#a-sample-of-known-composition).

## Hits

- The references are indexed and the reads are streamed. Memory depends on the references, not on the reads.
  All references together can have 4.29 billion bases.
- There are no storms. All k-mers of a read, on both strands, are looked up in the clouds of the references.
  Matches on the same diagonal, within 10 bases, are counted together.
- Two mates count together if they are on opposite strands of a contig and start at most 1000 bases apart
  (`--max-insert`).
- A hit needs 3 matching clouds for a pair and 2 for a single read (`--min-matches`). In each reference
  only the best place counts.
- Each read is also searched reversed, but not complemented. These hits show how many occur by chance.

## Fraction

Some reads from a diverged genome have too few matches to be a hit, so counting hits gives too little. The
number of matches of a read is modelled as a mixture:

- reads from elsewhere have a hit only by chance, as often as the reversed reads;
- reads from a genome like the reference match each cloud with a chance that differs between reads,
  because some regions are more diverged than others.

A sample can hold both close and distant relatives of a reference. Two groups with different divergence are
fitted if this raises the log-likelihood by at least 10 and by more than two standard deviations of the sum over pieces
of 20 kb of the references. With one to two standard deviations the result is that of one group, but the interval
covers that with two as well. The typical kappa of each of two groups is at most 0.2, because more diverged reads leave too few
hits to count them.

The fit gives the fraction, the divergence, and the chance of a hit (`sensitivity`). It is made with two
models of how divergence varies: a beta distribution of the match rate, and a gamma distribution of the
substitution rate. The result is that of the model that fits better.

The 95% interval covers the intervals of both models of divergence. Each comes from 200 replicates, in which pieces of
20 kb of the references, hits by chance, and reads without a hit are resampled.

A read with hits in several references is split between them. The shares depend on the fraction of each
reference, on how well the number of matches fits its divergence, and on how many more clouds match. Shares and
fits are repeated until they are stable.

## Output

`reads.json` has, for each reference in `sources`: `hits`, `hits_reversed`, `detected` (the fraction of reads
with a hit, less those by chance, not extrapolated), `fraction` (extrapolated, also by model),
`sensitivity`, `kappa_ud`, `kappa_cud`, `groups` (fraction and `kappa_ud` of one or two groups of relatives), `reliable`, `similar` (other references that cannot be told apart from this one), and the hits by number of matches. Kappa includes
sequencing errors. With `--hits`, `read_hits.tsv` lists every hit; `start` is that of the leftmost
mate, counted from 0, and can be negative at the end of a contig.

`reliable` is true with at least 50 hits more than by chance, a sensitivity of at least 0.7, an upper end
of the fraction at most twice the lower, and an interval of kappa no wider than 0.05.

`fraction`, `sensitivity` and kappa are `null` if there is less than one hit more than by chance.

**If `reliable` is false, use `detected` as a lower bound and ignore `fraction`,** which can then be anything up
to 100%.

## Limits

- **With several references, a rare one can be missed although it has clear hits:** `detected` is 0 and `fraction` is `null`, because chance hits of reads
  from the others are subtracted ([issue #15](https://github.com/LifeWorks/RiffStorm/issues/15)). Compare `by_matches` with
  `by_matches_reversed`: hits with many matches are not by chance.
- **`reliable` does not mean that the reads come from the species of the reference.** Every relative within
  reach counts, and abundant species also add reads from conserved genes, such as those of ribosomal RNA. In a mock community, a genome of *Salmonella* alone
  was estimated 28% too high because of *E. coli*. Give the genomes of all known abundant members of the sample as references. Relatives without
  a genome cannot be told apart.
- Reads that are too diverged to be found leave no trace, so the fraction is that within reach. For pairs of 150
  bases, that is a kappa of about 0.15.
- Near that limit the intervals are somewhat too narrow, and the fraction is too low if divergence varies along the genome
  ([issue #9](https://github.com/LifeWorks/RiffStorm/issues/9)).
- References that share at least 80% of their sequence in exact matches of 24 bases (about 99% identity) cannot be told apart. They are never
  `reliable`, and only the sum of their fractions means something. Give one genome of each such group.
- Two groups of relatives of similar divergence cannot be told apart. In simulations at a kappa of 0.05 and 0.13 the
  estimate was about 4% too low, and some `reliable` intervals missed the truth. More than two groups are not modelled.
  Give genomes close to each group.
- Fractions are of reads, not of cells: larger genomes give more reads.
- Parts of the genome that the reference lacks are not counted.
- Unknown bases (`N`) are ignored. Reads are not trimmed or filtered, and duplicates are counted.
