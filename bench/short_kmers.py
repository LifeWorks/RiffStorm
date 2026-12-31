#!/usr/bin/env python3
"""Could shorter k-mers near the diagonal of a block find homology that k = 12 misses? Needs numpy.

Usage: short_kmers.py GENOME_DIR OUTPUT.json
Takes windows of 1200 bases next to a known diagonal and counts matching non-overlapping k-mers on the
best diagonal of a band, allowing for shifts of 5 bases. The threshold is the score that 1% of the
windows of a reversed genome reach. Prints the fraction of homologous windows above it.
"""
import json, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from simulate import diverge, read

genomes, output = sys.argv[1:3]
WINDOW, SHIFT, WINDOWS = 1200, 5, 1000
KS, BANDS = (6, 7, 8, 9, 10, 12), (50, 100, 250, 500)
CASES = [(0, 0)] + [(kappa, indels) for kappa in (0.2, 0.25, 0.3, 0.35, 0.4) for indels in (0, 0.05)]


def scores(job):
    """Best count for each window, k and band."""
    (value, indels), chunk = job
    rng = np.random.default_rng((CASES.index((value, indels)), chunk))
    seq = read(f"{genomes}/GCA_027359595.1.fna")
    decoy = read(f"{genomes}/GCA_000012465.1.fna")[::-1]
    widest = BANDS[-1]
    out = []
    for start in rng.integers(5_000, min(len(seq), len(decoy)) - 5_000, WINDOWS // 10):
        ref = seq[start:start + WINDOW]
        if value:
            # The diagonal is known at the start of the window.
            copy, _ = diverge(rng, seq[start:start + WINDOW + widest + 200], value, indels=indels)
            target = np.concatenate([seq[start - widest - 10:start], copy])[:WINDOW + 2 * widest + 20]
        else:
            target = decoy[start - widest - 10:start + WINDOW + widest + 10]
        same = np.lib.stride_tricks.sliding_window_view(target, WINDOW)[:2 * widest + 21] == ref
        row = []
        for k in KS:
            n = WINDOW // k
            counts = same[:, :n * k].reshape(len(same), n, k).all(2)
            # Clouds that match on any of the neighbouring diagonals.
            near = np.lib.stride_tricks.sliding_window_view(counts, 2 * SHIFT + 1, axis=0).any(2).sum(1)
            middle = len(near) // 2
            row.append([int(near[middle - b:middle + b + 1].max()) for b in BANDS])
        out.append(row)
    return (value, indels), out


if __name__ == "__main__":
    found = {c: [] for c in CASES}
    with ProcessPoolExecutor(len(os.sched_getaffinity(0))) as pool:
        for case, rows in pool.map(scores, [(c, i) for c in CASES for i in range(10)]):
            found[case] += rows
    found = {c: np.array(rows) for c, rows in found.items()}
    result = []
    print("Kappa, indels per substitution; k: fraction found with a band of", BANDS)
    for case in CASES[1:]:
        print(*case)
        for i, k in enumerate(KS):
            limit = np.quantile(found[0, 0][:, i], 0.99, axis=0, method="higher")
            rates = (found[case][:, i] > limit).mean(0)
            result.append(dict(kappa=case[0], indels=case[1], k=k, bands=BANDS, found=rates.tolist()))
            print(f"  {k:3}", " ".join(f"{x:.3f}" for x in rates), "  threshold", *limit)
    with open(output, "w") as f:
        json.dump(result, f, indent=1)
