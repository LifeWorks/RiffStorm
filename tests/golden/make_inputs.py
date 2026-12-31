#!/usr/bin/env python3
"""Write the small synthetic genomes used as golden inputs (deterministic)."""
import os, random, sys

out = sys.argv[1]
rng = random.Random(20251014)
rand = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def mutate(s, rate):
    return "".join(rng.choice([b for b in "ACGT" if b != c]) if rng.random() < rate else c for c in s)


def fasta(*records, width=80):
    text = ""
    for i, s in enumerate(records):
        text += f">c{i} synthetic\n" + "".join(s[j:j + width] + "\n" for j in range(0, len(s), width))
    return text


g = rand(24500)  # not a multiple of 1200, so the last storm is short
a, b, c = g[:9000], g[9000:16100], g[16100:]
long = rand(70000)
flank1, flank2 = rand(6000), rand(6000)
cases = {
    # substitutions, a deletion, an inversion and a duplicated segment
    "mutated": (fasta(g), fasta(mutate(g[:7000], .05) + mutate(g[7300:14000], .1)
                                + rc(g[14000:18000]) + mutate(g[18000:], .02) + g[2000:5000])),
    "revcomp": (fasta(g), fasta(rc(g))),
    "multicontig": (fasta(a, b, c), fasta(b, a, c)),
    "longline": (fasta(long), fasta(long, width=10**9)),  # line exceeds Go's 64 KiB scanner limit
    "lowercase": (fasta(g), fasta(g[:12000] + g[12000:].lower())),
    "nrun": (fasta(flank1 + "N" * 3000 + flank2), fasta(rand(5000) + "N" * 3000 + rand(5000))),
    "shortline": (fasta(g), fasta(g, width=5)),  # lines shorter than k
    "singlehit": (fasta(g[:700]), fasta(g[:700])),  # variance is NaN in the original
}
for name, pair in cases.items():
    for role, text in zip(("ref", "tgt"), pair):
        d = f"{out}/{name}"
        os.makedirs(d, exist_ok=True)
        with open(f"{d}/GCA_{role}.fna", "w") as f:
            f.write(text)
