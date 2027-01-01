"""Checks the fractions of reads that `riffstorm reads` estimates, on simulated communities.

Usage: validate_reads.py RIFFSTORM GENOME_DIR WORK_DIR OUTPUT.json [REPEATS [PAIRS [BACKGROUND [OPTIONS...]]]]
REPEATS is FIRST:END; other numbers give other samples.
BACKGROUND limits the test to one kind; OPTIONS are passed to `riffstorm reads`.

A sample holds 150-base pairs from a diverged copy of a real genome at a known fraction. The rest comes
from other sequence: a random genome of the same composition ("random"), or real genomes of other
clades, which have some true homology to the reference ("real"). With "listed", these are the same, but
also given as references, so that reads are assigned to the best one. "single" is "random" without the
second mates. "mixed" is "random" with another 10% of pairs from a second, independent copy of the
reference at a kappa of 0.13; the estimate should be the sum of both. In "beyond" that kappa is 0.25, and
most of these pairs cannot be found; the estimate should be between the first alone and the sum. Reads have 0.5% errors.
"""
import json
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
import simulate

TOOL, GENOMES, WORK, OUTPUT = sys.argv[1:5]
REPEATS = range(*map(int, sys.argv[5].split(":"))) if len(sys.argv) > 5 else range(20)
PAIRS = int(sys.argv[6]) if len(sys.argv) > 6 else 200_000
ONLY = sys.argv[7] if len(sys.argv) > 7 else None
OPTIONS = sys.argv[8:]
READ, ERROR = 150, 0.005
FRACTIONS = (0.001, 0.01, 0.1, 0.5)
KAPPAS = (0.02, 0.05, 0.1, 0.15, 0.2, 0.3)
FAR, FAR_FRACTION = {"mixed": 0.13, "beyond": 0.25}, 0.1
COMPLEMENT = np.array([3, 2, 1, 0], np.uint8)


def pairs(rng, genome, count):
    """Codes of both mates of random fragments, of either strand."""
    inserts = np.clip(rng.normal(350, 40, count).astype(int), READ, None)
    starts = (rng.random(count) * (len(genome) - inserts)).astype(int)
    at = np.arange(READ)
    left = genome[starts[:, None] + at]
    right = COMPLEMENT[genome[(starts + inserts - 1)[:, None] - at]]
    swap = rng.random(count) < 0.5
    first, second = np.where(swap[:, None], right, left), np.where(swap[:, None], left, right)
    out = []
    for reads in (first, second):
        wrong = rng.random(reads.shape) < ERROR
        out.append(np.where(wrong, (reads + rng.integers(1, 4, reads.shape)) % 4, reads).astype(np.uint8))
    return out


def fasta(path, reads):
    bases = simulate.BASES[reads]
    with open(path, "wb") as f:
        f.writelines(b">r%d\n%s\n" % (i, r.tobytes()) for i, r in enumerate(bases))


def one(case):
    number, kappa, variation, fraction, background, repeat = case
    rng = np.random.default_rng([number, repeat])
    files = sorted(Path(GENOMES).glob("*.fna"))
    reference = files[int(rng.integers(len(files)))]
    seq = simulate.read(reference)
    source, truth = simulate.diverge(rng, seq, kappa, variation=variation, indels=0.05)
    own = int(rng.binomial(PAIRS, fraction))
    listed = []
    far = int(rng.binomial(PAIRS - own, FAR_FRACTION / (1 - fraction))) if background in FAR else 0
    if background in ("random", "single", *FAR):
        other = rng.choice(4, 2_000_000, p=np.bincount(seq, minlength=4) / len(seq)).astype(np.uint8)
        others = [other]
    else:
        chosen = [files[i] for i in rng.choice(len(files), 5, replace=False) if files[i] != reference]
        others = [simulate.read(f) for f in chosen]
        listed = chosen if background == "listed" else []
    counts = rng.multinomial(PAIRS - own - far, [1 / len(others)] * len(others))
    parts = [pairs(rng, source, own)] + [pairs(rng, g, n) for g, n in zip(others, counts)]
    kappas = [truth[0]]
    if far:
        second, more = simulate.diverge(rng, seq, FAR[background], variation=variation, indels=0.05)
        parts.append(pairs(rng, second, far))
        kappas.append(more[0])
    changed = np.average([1 - (1 - t) * (1 - 0.05 * t) * (1 - ERROR) for t in kappas], weights=[own, far][:len(kappas)])
    order = rng.permutation(PAIRS)
    out = f"{WORK}/{number}_{repeat}"
    os.makedirs(out)
    for mate in (0, 1):
        fasta(f"{out}/{mate}.fa", np.concatenate([p[mate] for p in parts])[order])
    mates = [] if background == "single" else ["--mates", f"{out}/1.fa"]
    subprocess.run([TOOL, "reads", "-t", "1", "-o", out, "--reads", f"{out}/0.fa", *mates, *OPTIONS, reference, *listed], check=True, capture_output=True)
    with open(f"{out}/reads.json") as f:
        sources = json.load(f)["sources"]
    result = sources[0]
    subprocess.run(["rm", "-r", out], check=True)
    keep = ("hits", "hits_reversed", "detected", "at_most", "fraction", "fraction_beta", "fraction_gamma", "sensitivity", "kappa_ud", "reliable")
    return dict(kappa=kappa, variation=variation, fraction=fraction, background=background,
                repeat=repeat, reference=reference.stem, sources=sources if listed else None,
                others=[f.stem for f in chosen] if background in ("real", "listed") else [], counts=counts.tolist(), true_fraction=(own + far) / PAIRS,
                true_kappa=changed, **{"estimate_" + k: result[k] for k in keep})


def main():
    conditions = [(k, v, f, "random") for k in KAPPAS for v in (0.0, 0.5) for f in FRACTIONS]
    conditions += [(k, 0.5, f, b) for b in ("real", "listed", "single") for k in (0.05, 0.15) for f in FRACTIONS]
    conditions += [(k, 0.5, f, b) for b in FAR for k in (0.0, 0.02, 0.05, 0.1) for f in (0.001, 0.01, 0.1, 0.5)]
    conditions = [c for c in conditions if ONLY in (None, c[3])]
    cases = [(n, *c, r) for n, c in enumerate(conditions) for r in REPEATS]
    with ProcessPoolExecutor(len(os.sched_getaffinity(0))) as pool:
        results = list(pool.map(one, cases))
    with open(OUTPUT, "w") as f:
        json.dump(results, f, indent=1)
    print("background kappa variation fraction | median estimate/truth: result, beta, gamma | "
          "95% interval covers truth: result, beta, gamma | reliable, and of these covered | "
          "sensitivity, kappa error")
    for k, v, f, b in conditions:
        rows = [r for r in results
                if (r["kappa"], r["variation"], r["fraction"], r["background"]) == (k, v, f, b)]
        found = [r for r in rows if r["estimate_fraction"]]
        ratios, inside = [], []
        for name in ("estimate_fraction", "estimate_fraction_beta", "estimate_fraction_gamma"):
            ratios.append(np.median([r[name]["value"] / max(r["true_fraction"], 1e-9) for r in found]))
            # The fraction itself, not the number drawn, is what an interval should cover.
            total = f + (FAR_FRACTION if b in FAR else 0)
            inside.append([bool(r[name]) and r[name]["low"] <= total and (f if b == "beyond" else total) <= r[name]["high"] for r in rows])
        reliable = np.array([r["estimate_reliable"] for r in rows])
        covered = f"{np.mean(np.array(inside[0])[reliable]):5.0%}" if reliable.any() else "    -"
        kappa = np.median([r["estimate_kappa_ud"]["value"] - r["true_kappa"] for r in found])
        sensitivity = np.median([r["estimate_sensitivity"] or 0 for r in found])
        print(f"{b:6} {k:4} {v:3} {f:5} | " + " ".join(f"{x:6.3f}" for x in ratios) + " | "
              + " ".join(f"{np.mean(x):4.0%}" for x in inside)
              + f" | {reliable.mean():4.0%} {covered} | {sensitivity:.3f} {kappa:+.3f}")


if __name__ == "__main__":
    main()
