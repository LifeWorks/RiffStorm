# Collinear blocks

Default mode writes `REFERENCE__TARGET.blocks.tsv` for each comparison. A block is a region in which both
genomes have the same order. Inversions show up as blocks on the minus strand, and moved segments as
blocks that are not next to each other. Checks are in [VALIDATION.md](VALIDATION.md#blocks).

| Column | Meaning |
|---|---|
| `ref_contig`, `ref_start`, `ref_end` | Region of the reference; counts from 0, end not included |
| `target_contig`, `target_start`, `target_end` | Region of the target, always with the lower position first |
| `strand` | `-` if the target is reverse-complemented |
| `matches` | Clouds (k-mers of the reference) in the block that match |
| `variants` | Clouds that match only with a variant; 0 unless [clouds are expanded](CLOUDS.md) |
| `clouds` | Clouds in the block that could match |
| `match_rate`, `kappa_ud`, `kappa_cud` | `matches / clouds` and the divergence it implies |
| `evalue` | At most this many blocks at least as good are expected by chance; 0 below about 1e-300 |

`chained` in `summary.json` sums up the blocks, counting each cloud once: the fraction of clouds in blocks
(`covered`), and the match rate and kappa over the clouds in blocks (`over_blocks`) and over all clouds
(`over_genome`).

`hits.tsv` and the statistics based on hits are the same as without blocks.

## Method

1. **Matches.** All exact k-mer matches near the expected position are collected for storms with a hit and
   for storms within 300 clouds of them. Each match has its exact position in both genomes.
2. **Links.** Matches with ascending positions are linked by dynamic programming. A match scores the
   negative logarithm of the chance of its k-mer, as in [STATISTICS.md](STATISTICS.md). A link costs more the more clouds it
   skips and the more it changes the diagonal. A link that costs more than its match is worth is not made,
   so blocks end at long gaps. Each match is in one chain at most.
3. **Selection.** Chains need `good_min` matches. Weak ends on another diagonal are cut off. Chains made
   mostly of clouds and target sites that both have a place in a better chain are left out; tandem repeats
   cause many of these.
4. **Extension.** From each end, windows of 1200 bases are searched for 8-mers within 100 bases of the
   diagonal. The block grows while a window has more matches than chance explains (p < 0.001), and is
   joined with the next block if they meet. It stops where it would repeat matches of another block.
   Skipped if k is 8 or less.

The score is a log-likelihood ratio, which gives the E-value: the number of places where a chain can start
times exp(-score). Extension does not change it, and joined blocks keep the better one.

## Limits

- Blocks start from hits, so regions without any hit nearby are missed. This matters above a kappa of
  about 0.2.
- Copies of a repeat are separate blocks, which can overlap in the reference or in the target.
- Block ends are matches, so `match_rate` is slightly too high in blocks of few matches.
- Costs assume that one cloud in 20 matches and that one link in 10 has an indel. These values are not
  fitted to data.
