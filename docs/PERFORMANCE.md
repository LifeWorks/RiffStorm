# Performance

Measured on 2026-12-30 on a compute node with AMD EPYC 7662 processors, 48 cores requested through
PBS. Other jobs were running on the node. `bench/run.sh` repeats the measurements and
`bench/make_genomes.py` makes the simulated genomes.

## Compared with the original

Both programs made the same four comparisons (two *Prochlorococcus* genomes, all against all) with the
shipped parameters on one thread (`GOMAXPROCS=1` for the original). Medians of three runs; the hits of
compat mode are identical to the original's.

| | Original | `--compat` | Default mode |
|---|---|---|---|
| Total, without plots | 18.0 s | 0.29 s | 0.36 s |
| Total, with plots | 25.6 s | 0.30 s | 0.38 s |
| Matching only | 0.25 s | 0.14 s | 0.22 s |
| Peak memory, without plots | 1.4 GB | 0.12 GB | 0.10 GB |

- Without plots, compat mode is about 60 times faster. Nearly all of that comes from reading and
  indexing: the original reads each genome again for every comparison and stores k-mers as strings.
  Matching alone is less than twice as fast.
- The totals with plots are not like for like: the original draws PNG files at its shipped size,
  including overlay and timing plots, and RiffStorm draws simpler SVG files.
- The original always draws summary plots. Without plots, they were reduced to a negligible size.
- The default mode searches both strands, so its matching does twice the work of compat mode.

## Profile and changes

Before stage 3, a profile (callgrind, instruction counts) of the default mode on the same genomes showed
about 46% in sorting the k-mer index and 21% in looking up k-mers and joining matches. Hence:

- radix sort for the index, and a table of k-mer prefixes for lookups;
- one index per genome instead of one per contig (issue #2).

Matching one 1.8 Mb genome with a target of the same size in many contigs, one thread (login node; the
last column is from the compute node with 2 Mb genomes):

| Target contigs | Before | After | After, 2 Mb |
|---|---|---|---|
| 1 | 0.30 s | 0.09 s | 0.10 s |
| 100 | 4.6 s | 0.09 s | 0.10 s |
| 1000 | 18.9 s | 0.09 s | 0.10 s |
| 10000 | 57.7 s | 0.09 s | 0.10 s |

Compat mode still searches contig by contig.

## Threads

24 genomes of 1.9 Mb, 576 comparisons, one run each. All output files are identical for every number of
threads.

| Threads | Indexing | Matching | Total | Speed-up | Peak memory |
|---|---|---|---|---|---|
| 1 | 1.60 s | 24.20 s | 25.81 s | 1.0 | 0.92 GB |
| 2 | 0.84 s | 12.27 s | 13.12 s | 2.0 | 1.00 GB |
| 4 | 0.44 s | 6.22 s | 6.68 s | 3.9 | 1.06 GB |
| 8 | 0.26 s | 3.37 s | 3.65 s | 7.1 | 1.19 GB |
| 16 | 0.22 s | 1.77 s | 2.02 s | 12.8 | 1.21 GB |
| 32 | 0.19 s | 1.04 s | 1.25 s | 20.6 | 1.51 GB |
| 48 | 0.21 s | 0.83 s | 1.07 s | 24.1 | 1.51 GB |

Genomes and pairs of genomes are the units of work, so a single pair uses one thread for matching. Compat
mode indexes on one thread.

## Genome length

A random genome and a copy at 10% divergence, k = 12, one thread, two comparisons, one run each.

| Length | Indexing | Matching | Peak memory |
|---|---|---|---|
| 1 Mb | 0.08 s | 0.03 s | 0.06 GB |
| 2 Mb | 0.16 s | 0.10 s | 0.12 GB |
| 4 Mb | 0.31 s | 0.27 s | 0.22 GB |
| 8 Mb | 0.64 s | 0.72 s | 0.42 GB |
| 16 Mb | 1.31 s | 1.85 s | 0.81 GB |
| 32 Mb | 2.56 s | 4.97 s | 1.45 GB |
| 64 Mb | 4.85 s | 12.21 s | 2.71 GB |

Indexing time is proportional to length. Matching is not: with twice the length it takes about 2.5 times
as long, because with a fixed k each k-mer also occurs more often. The O(L) claim of the original
therefore holds for indexing but not for matching in this range (issue #6).

Not measured: genomes above 64 Mb, real eukaryotic genomes with many repeats, and read sets.
