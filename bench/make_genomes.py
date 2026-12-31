#!/usr/bin/env python3
"""Write the benchmark genomes. Usage: make_genomes.py OUTPUT_DIR REAL_GENOME.fna (needs numpy)"""
import os, sys
import numpy as np

out, real_file = sys.argv[1:]
os.makedirs(out, exist_ok=True)
rng = np.random.default_rng(3)
BASES = np.frombuffer(b"ACGT", np.uint8)


def write(name, seq, contigs=1):
    size = len(seq) // contigs
    with open(f"{out}/{name}.fna", "wb") as f:
        for i in range(contigs):
            f.write(b">c%d\n" % i + BASES[seq[i * size:(i + 1) * size]].tobytes() + b"\n")


def mutate(seq, rate):
    seq = seq.copy()
    sites = rng.random(seq.size) < rate
    seq[sites] = (seq[sites] + rng.integers(1, 4, sites.sum())) % 4
    return seq.astype(np.uint8)


with open(real_file, "rb") as f:
    text = b"".join(line.strip() for line in f if not line.startswith(b">"))
real = np.searchsorted(BASES, np.frombuffer(text, np.uint8))
real = np.where(real > 3, 0, real).astype(np.uint8)
for i in range(24):  # thread scaling
    write(f"g{i:02}", mutate(real, 0.002 + 0.006 * i))
a = rng.integers(0, 4, 64_000_000, dtype=np.uint8)
b = mutate(a, 0.1)
for mb in 1, 2, 4, 8, 16, 32, 64:  # genome length
    write(f"len{mb}a", a[:mb * 10**6])
    write(f"len{mb}b", b[:mb * 10**6])
for n in 1, 100, 1000, 10000:  # number of contigs
    write(f"split{n}", b[:2 * 10**6], n)
