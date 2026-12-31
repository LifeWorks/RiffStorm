#!/usr/bin/env python3
"""Check the default mode against a naive implementation on random genomes.

Usage: python3 tests/naive_check.py target/release/riffstorm [CASES] [SEED]
"""
import json, math, os, random, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

COMPLEMENT = str.maketrans("ACGT", "TGCA")
rc = lambda s: s[::-1].translate(COMPLEMENT)


def expected(ref, target, k, size, boundary, extend, good_min):
    """Hit rows by the definitions, searching the target's reverse complement for the minus strand."""
    rows, rates, best, storms, unsearchable = [], [], [], 0, 0
    for ref_name, seq in ref:
        seq = seq.upper()
        kmers = [seq[i:i + k] for i in range(0, len(seq) - k + 1, k)]
        for first in range(0, len(kmers), size):
            clouds = [c if set(c) <= set("ACGT") else None for c in kmers[first:first + size]]
            middle = len(clouds) // 2
            usable = sum(c is not None for c in clouds)
            if usable < good_min or all(c is None or abs(i - middle) > extend for i, c in enumerate(clouds)):
                unsearchable += 1
                continue
            storms += 1
            top = 0
            order = sorted(range(len(clouds)), key=lambda i: (abs(i - middle), -i))
            for target_name, whole in target:
                found = []
                for strand, text in ("+", whole.upper()), ("-", rc(whole.upper())):
                    hits = []  # [location, clouds seen, matches]
                    for i in order:
                        for p in range(len(text) - k + 1) if clouds[i] else ():
                            if not text.startswith(clouds[i], p):
                                continue
                            near = [h for h in hits if abs(h[0] - p) < boundary]
                            for h in near:
                                h[1].add(i)
                                h[2] += 1
                            if not near and abs(i - middle) <= extend:
                                hits.append([p, {i}, 1])
                    for p, seen, matches in hits:
                        if len(seen) >= good_min:
                            at = p if strand == "+" else len(text) - k - p
                            found.append((at, strand, len(seen), min(matches, size)))
                            rates.append(len(seen) / usable)
                            top = max(top, rates[-1])
                for at, strand, n, matches in sorted(found, key=lambda f: f[:2]):
                    rows.append((ref_name, (first + middle) * k, target_name, at, strand, n, usable, matches))
            best.append(top)
    return ["\t".join(map(str, r)) for r in rows], rates, best, storms, unsearchable


def genome(rng, source):
    contigs = []
    for i in range(rng.randint(1, 3)):
        seq = "".join(rng.choice("ACGT") for _ in range(rng.randint(0, 250)))
        for _ in range(rng.randint(0, 3)):
            a = rng.randrange(len(source))
            piece = source[a:a + rng.randint(20, 400)]
            piece = "".join(rng.choice("ACGT") if rng.random() < rng.choice([0, .1]) else c for c in piece)
            seq += rc(piece) if rng.random() < .5 else piece
            if rng.random() < .3:
                seq += "N" * rng.randint(1, 40)
            if rng.random() < .3:
                seq += seq[-rng.randint(1, 15):] * rng.randint(1, 6)
        contigs.append((f"c{i}", "".join(c.lower() if rng.random() < .2 else c for c in seq)))
    return contigs


def fasta(rng, contigs):
    text = ""
    for name, seq in contigs:
        width = rng.choice([3, 7, 60, 10**6])
        text += f">{name} x\n" + "".join(seq[i:i + width] + rng.choice(["\n", "\r\n", "\n\n"])
                                       for i in range(0, len(seq), width))
    return text


def case(binary, seed):
    rng = random.Random(seed)
    source = "".join(rng.choice("ACGT") for _ in range(600))
    genomes = {"a": genome(rng, source), "b": genome(rng, source)}
    k, size = rng.randint(4, 12), rng.randint(1, 25)
    boundary, extend, good_min = rng.randint(1, 400), rng.randint(0, 12), rng.randint(1, min(size, 5))
    with tempfile.TemporaryDirectory() as d:
        for name, contigs in genomes.items():
            with open(f"{d}/{name}.fna", "w", newline="") as f:
                f.write(fasta(rng, contigs))
        subprocess.run([binary, "run", f"{d}/a.fna", f"{d}/b.fna", "-o", d, "-k", str(k),
                        "--storm-size", str(size), "--boundary", str(boundary),
                        "--extend-to-side", str(extend), "--good-min", str(good_min)],
                       check=True, capture_output=True)
        with open(f"{d}/summary.json") as f:
            comparisons = json.load(f)["comparisons"]
        total = 0
        assert len(comparisons) == 4
        for c in comparisons:
            r, t = c["reference"], c["target"]
            rows, rates, best, storms, unsearchable = expected(
                genomes[r], genomes[t], k, size, boundary, extend, good_min)
            with open(f"{d}/{r}__{t}.hits.tsv") as f:
                # The last two columns come from the statistical model; see bench/validate_statistics.py.
                got = [line.rsplit("\t", 2)[0] for line in f.read().splitlines()[1:]]
            assert got == rows, f"seed {seed} {r} vs {t}: rows differ"
            s = c["cloud_stats"]
            assert (c["hits"], c["storms"], s["unsearchable_storms"], s["storms_hit"]) == (
                len(rows), storms, unsearchable, sum(b > 0 for b in best)), f"seed {seed}: counts"
            for name, values in ("over_hits", rates), ("over_storms", best):
                if not values:
                    assert s[name] is None, f"seed {seed}: {name}"
                    continue
                p = sum(values) / len(values)
                assert math.isclose(s[name]["match_rate"], p, abs_tol=1e-12), f"seed {seed}: {name}"
                if p:
                    assert math.isclose(s[name]["kappa_ud"], 1 - p**(1 / k), abs_tol=1e-9)
            total += len(rows)
    return total


if __name__ == "__main__":
    binary = os.path.abspath(sys.argv[1])
    cases = int(sys.argv[2]) if len(sys.argv) > 2 else 200
    base = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    with ThreadPoolExecutor(min(8, os.cpu_count())) as pool:
        counts = list(pool.map(lambda s: case(binary, s), range(base, base + cases)))
    print(f"{cases} cases identical, {sum(c > 0 for c in counts)} with hits, {sum(counts)} hits in total")
