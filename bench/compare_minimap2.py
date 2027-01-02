#!/usr/bin/env python3
"""Compare blocks with minimap2 on real genomes. Needs numpy.

Usage: compare_minimap2.py RIFFSTORM MINIMAP2 GENOME_DIR WORK_DIR OUTPUT.json
Compares 10 pairs of genomes. Prints the fraction of the reference that minimap2 aligns, that blocks
cover, and of the bases aligned by minimap2 the fraction that a block places within 200 bases.
"""
import json, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import glob
import numpy as np

binary, minimap2, genomes, work, output = map(os.path.abspath, sys.argv[1:6])


def lengths(path):
    out, name = {}, None
    with open(path) as f:
        for line in f:
            if line[0] == ">":
                name = line[1:].split()[0]
                out[name] = 0
            else:
                out[name] += len(line.strip())
    return out


def compare(pair):
    a, b = pair
    names = [os.path.basename(x)[:-4] for x in pair]
    folder = f"{work}/{names[0]}_{names[1]}"
    subprocess.run([binary, "run", "-t", "1", "--ref", names[0], "-o", folder, a, b], check=True, capture_output=True)
    with open(f"{folder}/{names[0]}__{names[1]}.blocks.tsv") as f:
        head, *rows = [line.split("\t") for line in f.read().splitlines()]
    evalue = head.index("evalue")
    blocks = [(r[0], int(r[1]), int(r[2]), r[3], int(r[4]), int(r[5]), r[6]) for r in rows if float(r[evalue]) <= 0.01]
    paf = subprocess.run([minimap2, "-c", "-x", "asm20", "--secondary=no", "-t", "2", b, a], check=True,
                         capture_output=True, text=True).stdout
    size = lengths(a)
    aligned = {n: np.zeros(s, bool) for n, s in size.items()}
    covered = {n: np.zeros(s, bool) for n, s in size.items()}
    agreed = {n: np.zeros(s, bool) for n, s in size.items()}
    for c, x0, x1, *_ in blocks:
        covered[c][x0:x1] = True
    for line in paf.splitlines():
        f = line.split("\t")
        c, x0, x1, strand, t, y0, y1 = f[0], int(f[2]), int(f[3]), f[4], f[5], int(f[7]), int(f[8])
        aligned[c][x0:x1] = True
        # Compared at points in the middle of matching stretches of the alignment.
        cigar = next(x[5:] for x in f[12:] if x.startswith("cg:Z:"))
        x, y = (x0, y0) if strand == "+" else (x1, y0)
        number = ""
        for ch in cigar:
            if ch.isdigit():
                number += ch
                continue
            n, number = int(number), ""
            if ch == "M":
                for i in range(0, n, 100):
                    m = min(100, n - i)
                    px, py = (x + i, y + i) if strand == "+" else (x - i - m, y + i)
                    if any(bc == c and bt == t and bs == strand and bx0 <= px + m / 2 <= bx1 and
                           near(px + m / 2, py + m / 2, bx0, bx1, by0, by1, bs) for bc, bx0, bx1, bt, by0, by1, bs in blocks):
                        agreed[c][px:px + m] = True
            if ch in "MI":
                x += n if strand == "+" else -n
            if ch in "MD":
                y += n
    total = sum(size.values())
    part = lambda d: sum(int(v.sum()) for v in d.values()) / total
    both = sum(int((agreed[n] & aligned[n]).sum()) for n in size) / max(1, sum(int(v.sum()) for v in aligned.values()))
    return dict(reference=names[0], target=names[1], minimap2=part(aligned), blocks=part(covered), placed=both,
                number_of_blocks=len(blocks), alignments=len(paf.splitlines()))


def near(x, y, x0, x1, y0, y1, strand):
    """Whether a point is within 200 bases of the straight line through a block, allowing for its indels."""
    along = (x - x0) / (x1 - x0)
    expected = y0 + along * (y1 - y0) if strand == "+" else y1 - along * (y1 - y0)
    return abs(expected - y) <= 200 + abs((y1 - y0) - (x1 - x0))


if __name__ == "__main__":
    files = sorted(glob.glob(f"{genomes}/GCA_*.fna"))
    rng = np.random.default_rng(4)
    pairs = [tuple(files[i] for i in rng.choice(len(files), 2, replace=False)) for _ in range(10)]
    with ThreadPoolExecutor(10) as pool:
        result = list(pool.map(compare, pairs))
    print("reference target; minimap2 aligned, covered by blocks, aligned bases placed alike; blocks, alignments")
    for r in result:
        print(r["reference"], r["target"], " ".join(f"{r[k]:.3f}" for k in ("minimap2", "blocks", "placed")),
              r["number_of_blocks"], r["alignments"])
    with open(output, "w") as f:
        json.dump(result, f, indent=1)
