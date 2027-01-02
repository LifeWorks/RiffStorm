"""Genomes with known divergence (needs numpy)."""
import numpy as np

BASES = np.frombuffer(b"ACGT", np.uint8)


def read(path):
    with open(path, "rb") as f:
        text = b"".join(l.strip() for l in f if not l.startswith(b">")).upper()
    codes = np.searchsorted(BASES, np.frombuffer(text, np.uint8))
    return np.where(codes > 3, 0, codes).astype(np.uint8)


def write(path, seq):
    with open(path, "wb") as f:
        f.write(b">s\n" + BASES[seq].tobytes() + b"\n")


def segments(rng, length, low, high):
    """Random cuts into pieces of `low` to `high` bases, as (start, end) pairs."""
    cuts = [0]
    while cuts[-1] < length:
        cuts.append(cuts[-1] + int(rng.integers(low, high)))
    cuts[-1] = length
    return list(zip(cuts[:-1], cuts[1:]))


def diverge(rng, seq, kappa, codon=False, variation=0.0, missing=0.0, indels=0.0, filler="random"):
    """Returns a diverged copy and the true mean kappa of the part that is not missing.

    codon: only every third site changes, and kappa is the rate at those sites.
    variation: coefficient of variation of kappa between segments of 5 to 20 kb.
    missing: fraction of the genome replaced by other sequence, in segments of 10 to 30 kb.
    filler: what replaces it: "random", with equal base frequencies, or "reversed", the segment itself reversed
        without complementing, which keeps the composition.
    indels: insertions and deletions of 1 to 10 bases per site, relative to kappa.
    """
    rates = np.full(len(seq), kappa)
    if variation:
        for a, b in segments(rng, len(seq), 5_000, 20_000):
            shape = 1 / variation**2
            rates[a:b] = min(0.7, rng.gamma(shape, kappa / shape))
    changed = rng.random(len(seq)) < rates
    if codon:
        changed[np.arange(len(seq)) % 3 != 2] = False
    out = np.where(changed, (seq + rng.integers(1, 4, len(seq))) % 4, seq).astype(np.uint8)
    present = np.ones(len(seq), bool)
    if missing:
        pieces = segments(rng, len(seq), 10_000, 30_000)
        for i in rng.permutation(len(pieces)):
            if 1 - present.mean() >= missing:
                break
            a, b = pieces[i]
            present[a:b] = False
            out[a:b] = rng.integers(0, 4, b - a) if filler == "random" else seq[a:b][::-1]
    truth = rates[present].mean(), 1 - present.mean()
    if indels:
        parts, last = [], 0
        for site in np.flatnonzero(rng.random(len(seq)) < rates * indels):
            if site < last:
                continue
            size = int(rng.integers(1, 11))
            parts.append(out[last:site])
            if rng.random() < 0.5:
                parts.append(rng.integers(0, 4, size, dtype=np.uint8))
                last = site
            else:
                last = site + size
        out = np.concatenate(parts + [out[last:]])
    return out, truth
