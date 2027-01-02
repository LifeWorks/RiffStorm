# Performance

Measured on a compute node with AMD EPYC 7662 processors, 48 cores requested through
PBS. Other jobs were running on the node.
The original was measured on 2026-12-30, RiffStorm on 2026-12-31 with E-values, corrected divergence and
collinear blocks. `bench/run.sh` repeats the measurements and
`bench/make_genomes.py` makes the simulated genomes.

E-values follow the local composition of the target since 2027-01-01 (issue #8), which takes longer; the tables below are from before.
Old and new version measured together on one node, medians of three runs (one for a single thread):

| | Before | After |
|---|---|---|
| Two genomes, four comparisons, 1 thread | 0.98 s | 1.49 s |
| 24 genomes, 576 comparisons, 1 thread | 118 s | 191 s |
| 24 genomes, 576 comparisons, 32 threads | 5.6 s, 1.7 GB | 7.8 s, 2.3 GB |
| One reference with expanded clouds, 25 genomes, 16 threads | 6.3 s, 2.5 GB | 5.9 s, 3.2 GB |

The fit of kappa takes longer since issue #17 was fixed: 576 comparisons went from 8.2 to 9.3 s with 32 threads, and from 192 to 224 s with one.
Four comparisons took the same time as before.

Counting overlapping matches once (issue #18) adds about 10%: 576 comparisons went from 9.4 to 10.3 s with 32 threads, four comparisons from 1.48 to
1.63 s, and a comparison of *Streptomyces* genomes from 5.9 to 6.7 s (medians of three runs, both versions in one job). Memory is about the same.

## Compared with the original

Both programs made the same four comparisons (two *Prochlorococcus* genomes, all against all) with the
shipped parameters on one thread (`GOMAXPROCS=1` for the original). Medians of three runs; the hits of
compat mode are identical to the original's.

| | Original | `--compat` | Default mode |
|---|---|---|---|
| Total, without plots | 18.0 s | 0.28 s | 1.28 s |
| Total, with plots | 25.6 s | 0.30 s | 1.30 s |
| Matching only | 0.25 s | 0.14 s | 1.13 s |
| Peak memory, without plots | 1.4 GB | 0.12 GB | 0.11 GB |

- Without plots, compat mode is about 60 times faster. Nearly all of that comes from reading and
  indexing: the original reads each genome again for every comparison and stores k-mers as strings.
  Matching alone is less than twice as fast.
- The totals with plots are not like for like: the original draws PNG files at its shipped size,
  including overlay and timing plots, and RiffStorm draws simpler SVG files.
- The original always draws summary plots. Without plots, they were reduced to a negligible size.
- The default mode searches both strands, so finding hits does twice the work of compat mode. Of the
  1.13 s, finding hits takes about 0.22 s, the [statistics](STATISTICS.md) 0.61 s and the
  [blocks](BLOCKS.md) 0.30 s. These are differences between versions, not separate timings.

## Profile and changes

Before stage 3, a profile (callgrind, instruction counts) of the default mode on the same genomes showed
about 46% in sorting the k-mer index and 21% in looking up k-mers and joining matches. Hence:

- radix sort for the index, and a table of k-mer prefixes for lookups;
- one index per genome instead of one per contig (issue #2).

Matching one 1.8 Mb genome with a target of the same size in many contigs, one thread (login node; the
last column is from the compute node with 2 Mb genomes). Statistics and blocks are not included; with
them the last column is 0.51 s for up to 100 contigs and 0.58 s for more:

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
| 1 | 1.69 s | 129.93 s | 131.63 s | 1.0 | 0.95 GB |
| 2 | 0.87 s | 66.53 s | 67.41 s | 2.0 | 1.01 GB |
| 4 | 0.46 s | 33.00 s | 33.47 s | 3.9 | 1.06 GB |
| 8 | 0.27 s | 17.43 s | 17.72 s | 7.4 | 1.21 GB |
| 16 | 0.22 s | 9.58 s | 9.84 s | 13.4 | 1.47 GB |
| 32 | 0.19 s | 5.65 s | 5.90 s | 22.3 | 1.74 GB |
| 48 | 0.21 s | 5.48 s | 5.77 s | 22.8 | 2.05 GB |

On one thread, the total was 25.8 s before statistics were added and 112.2 s before blocks were.

Genomes and pairs of genomes are the units of work, so a single pair uses one thread for matching. Compat
mode indexes on one thread.

## Genome length

A random genome and a copy at 10% divergence, k = 12, one thread, two comparisons, one run each.

| Length | Indexing | Finding hits | And statistics | And blocks | Peak memory |
|---|---|---|---|---|---|
| 1 Mb | 0.08 s | 0.03 s | 0.15 s | 0.19 s | 0.07 GB |
| 2 Mb | 0.17 s | 0.10 s | 0.42 s | 0.51 s | 0.13 GB |
| 4 Mb | 0.34 s | 0.27 s | 1.11 s | 1.33 s | 0.23 GB |
| 8 Mb | 0.67 s | 0.72 s | 2.66 s | 3.17 s | 0.43 GB |
| 16 Mb | 1.39 s | 1.85 s | 5.91 s | 7.07 s | 0.84 GB |
| 32 Mb | 2.69 s | 4.97 s | 14.01 s | 16.69 s | 1.58 GB |
| 64 Mb | 5.11 s | 12.21 s | 31.17 s | 36.70 s | 2.84 GB |

Indexing time is proportional to length. Finding hits is not: with twice the length it takes about 2.5
times as long, because with a fixed k each k-mer also occurs more often. The O(L) claim of the original
therefore holds for indexing but not for matching in this range (issue #6).

## Reads

`riffstorm reads` with pairs of 150 bases, 40% of them from the reference (one genome), one run each on a login
node.

| Pairs | Threads | Time | Peak memory |
|---|---|---|---|
| 250,000 | 1 | 7.2 s | 78 MB |
| 250,000 | 8 | 1.9 s | 107 MB |
| 1,000,000 | 1 | 27.0 s | 78 MB |
| 1,000,000 | 8 | 7.0 s | 107 MB |

A real sample, SRR5720288: 12,150,878 pairs in two gzipped FASTQ files of 2.2 GB together, one run each on a compute
node. The results are identical for every number of threads that was compared (1 and 16).

| References | Threads | Time | Peak memory |
|---|---|---|---|
| 1 | 1 | 314 s | 75 MB |
| 1 | 8 | 44 s | 105 MB |
| 1 | 16 | 34 s | 134 MB |
| 6 | 1 | 690 s | 251 MB |
| 6 | 8 | 91 s | 415 MB |
| 6 | 16 | 53 s | 456 MB |

Time and memory grow strongly with the number of references: 109 genomes of *Prochlorococcus* and relatives with the first 200,000 pairs of this sample
took 203 s and 5.3 GB with 48 threads.

Not measured: genomes above 64 Mb, and real eukaryotic genomes with many repeats.
