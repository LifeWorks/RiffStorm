#!/usr/bin/env python3
"""Check collinear blocks on decoys and on simulated rearrangements. Needs numpy.

Usage: validate_blocks.py decoys|rearranged RIFFSTORM GENOME_DIR WORK_DIR OUTPUT.json
GENOME_DIR holds the Prochlorococcus genomes as ACCESSION.fna.
"""
import glob, json, os, shutil, subprocess, sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from simulate import diverge, read, write

part = sys.argv[1]
binary, genomes, work, output = map(os.path.abspath, sys.argv[2:6])
REPEATS = 20
REFERENCE = "GCA_027359595.1"
LEVELS = (1e-6, 1e-4, 0.01, 0.1, 1, 10)
KAPPAS = (0.02, 0.05, 0.1, 0.15, 0.2, 0.25)
SCENARIOS = {"uniform": {}, "varying, indels": dict(variation=0.5, indels=0.05)}
EVENTS = 10  # of each kind
SETTINGS = {
    "default": [],
    "good_min 3": ["--good-min", "3"],
    "storm 20, boundary 240, good_min 3": ["--storm-size", "20", "--boundary", "240", "--good-min", "3"],
    "storm 20, boundary 240, good_min 2": ["--storm-size", "20", "--boundary", "240", "--good-min", "2"],
}


def run(folder, reference, targets, *options):
    subprocess.run([binary, "run", "-t", "1", "--ref", os.path.basename(reference)[:-4], "-o", folder,
                    reference, *targets, *options], check=True, capture_output=True)


def blocks(path):
    """ref_start, ref_end, target_start, target_end, strand, matches, clouds, E-value"""
    with open(path) as f:
        head, *rows = [line.split("\t") for line in f.read().splitlines()]
    at = [head.index(c) for c in ("ref_start", "ref_end", "target_start", "target_end", "strand", "matches", "clouds", "evalue")]
    kinds = (int, int, int, int, str, int, int, float)
    return [tuple(kind(r[i]) for kind, i in zip(kinds, at)) for r in rows]


def decoys(job):
    reference, setting = job
    name = os.path.basename(reference)[:-4]
    folder = f"{work}/d_{name}_{list(SETTINGS).index(setting)}"
    run(folder, reference, sorted(glob.glob(f"{work}/decoys/*.fna")), *SETTINGS[setting])
    found = []
    for path in sorted(glob.glob(f"{folder}/{name}__decoy_*.blocks.tsv")):
        found.append((os.path.basename(path), [b for b in blocks(path)]))
    shutil.rmtree(folder)
    return setting, found


def check_decoys(pool):
    os.makedirs(f"{work}/decoys", exist_ok=True)
    files = sorted(glob.glob(f"{genomes}/GCA_*.fna"))
    for f in files:
        write(f"{work}/decoys/decoy_{os.path.basename(f)}", read(f)[::-1])
    chosen = [files[i] for i in np.random.default_rng(3).choice(len(files), 12, replace=False)]
    result = {s: dict(comparisons=0, blocks=0, counts=[0] * len(LEVELS), best=[]) for s in SETTINGS}
    for setting, found in pool.map(decoys, [(r, s) for r in chosen for s in SETTINGS]):
        r = result[setting]
        for name, rows in found:
            r["comparisons"] += 1
            r["blocks"] += len(rows)
            r["counts"] = [n + sum(b[7] <= level for b in rows) for n, level in zip(r["counts"], LEVELS)]
            r["best"] += [(b[7], name, *b[:7]) for b in rows if b[7] <= 0.01]
    print(f"Blocks in all comparisons with E at most {LEVELS}")
    for s, r in result.items():
        r["best"] = sorted(r["best"])[:10]
        print(f"{s:36}", r["counts"], f"of {r['blocks']} blocks in {r['comparisons']} comparisons")
        for b in r["best"][:5]:
            print("   ", *b)
    return result


def rearrange(rng, seq, value, options):
    """Diverges a sequence, then inverts and moves pieces of 5 to 50 kb.

    Returns the target and, for each event, its kind and its place in both sequences."""
    size = len(seq) // (2 * EVENTS)
    kinds = rng.permutation(["inversion", "translocation"] * EVENTS)
    pieces, moved, last = [], [], 0
    for i, kind in enumerate(kinds):
        length = int(np.exp(rng.uniform(np.log(5_000), np.log(50_000))))
        start = i * size + int(rng.integers(5_000, size - length - 5_000))
        pieces.append((last, start, None))
        (pieces if kind == "inversion" else moved).append((start, start + length, str(kind)))
        last = start + length
    pieces.append((last, len(seq), None))
    # Moved pieces go to the middle of unchanged ones, at least one event away.
    for piece in moved:
        while True:
            i = int(rng.integers(len(pieces)))
            a, b, kind = pieces[i]
            if kind is None and b - a > 10_000 and min(abs(a - piece[1]), abs(b - piece[0])) > 60_000:
                break
        middle = (a + b) // 2
        pieces[i:i + 1] = [(a, middle, None), piece, (middle, b, None)]
    parts, events, at = [], [], 0
    for a, b, kind in pieces:
        copy, _ = diverge(rng, seq[a:b], value, **options)
        if kind == "inversion":
            copy = 3 - copy[::-1]
        if kind:
            events.append((kind, a, b, at, at + len(copy)))
        parts.append(copy)
        at += len(copy)
    return np.concatenate(parts).astype(np.uint8), events


def rearranged(job):
    base, scenario, value, repeat = job
    index = (["random", "real"].index(base), list(SCENARIOS).index(scenario), KAPPAS.index(value), repeat)
    rng = np.random.default_rng((7, *index))
    folder = f"{work}/r_" + "_".join(map(str, index))
    os.makedirs(folder)
    seq = read(f"{genomes}/{REFERENCE}.fna") if base == "real" else rng.integers(0, 4, 1_900_000, dtype=np.uint8)
    target, events = rearrange(rng, seq, value, SCENARIOS[scenario])
    write(f"{folder}/r.fna", seq)
    write(f"{folder}/t.fna", target)
    run(folder, f"{folder}/r.fna", [f"{folder}/t.fna"])
    rows = [b for b in blocks(f"{folder}/r__t.blocks.tsv") if b[7] <= 0.01]
    with open(f"{folder}/summary.json") as f:
        covered = json.load(f)["comparisons"][1]["cloud_stats"]["chained"]["covered"]
    shutil.rmtree(folder)
    out = []
    for kind, a, b, c, d in events:
        def belongs(row):
            # The middle of the block lies in the event, in both sequences and on the same diagonal.
            x, y = (row[0] + row[1]) / 2, (row[2] + row[3]) / 2
            expected = d - (x - a) if kind == "inversion" else c + (x - a)
            return (row[4] == "-") == (kind == "inversion") and a <= x <= b and abs(y - expected) <= 500
        own = [row for row in rows if belongs(row)]
        sites = np.zeros(b - a, bool)
        for row in own:
            sites[max(0, row[0] - a):max(0, row[1] - a)] = True
        found = sites.mean() >= 0.5
        errors = (min(r[0] for r in own) - a, max(r[1] for r in own) - b) if found else ()
        out.append((kind, bool(found), len(own), errors))
    return base, scenario, value, out, covered


def check_rearranged(pool):
    jobs = [(b, s, k, r) for b in ("random", "real") for s in SCENARIOS for k in KAPPAS for r in range(REPEATS)]
    groups, coverage, result = defaultdict(list), defaultdict(list), []
    for base, scenario, value, events, covered in pool.map(rearranged, jobs):
        coverage[base, scenario, value].append(covered)
        for kind, *rest in events:
            groups[base, scenario, value, kind].append(rest)
    print("Fraction found, blocks per found event, breakpoint error (median, 95%, max), covered part of the genome")
    for key, events in groups.items():
        errors = np.abs([e for _, _, pair in events for e in pair] or [np.nan])
        row = dict(zip(("base", "scenario", "kappa", "kind"), key), events=len(events),
                   found=float(np.mean([e[0] for e in events])),
                   pieces=float(np.mean([e[1] for e in events if e[0]] or [np.nan])),
                   median=float(np.median(errors)), p95=float(np.quantile(errors, 0.95)), max=float(errors.max()),
                   covered=float(np.mean(coverage[key[:3]])))
        result.append(row)
        print(f"{key[0]:7}{key[1]:17}{key[2]:5.2f} {key[3]:14}", f"{row['found']:.3f} {row['pieces']:6.2f} "
              f"{row['median']:7.0f} {row['p95']:7.0f} {row['max']:7.0f}  {row['covered']:.3f}")
    return result


if __name__ == "__main__":
    with ProcessPoolExecutor(len(os.sched_getaffinity(0))) as pool:
        result = dict(decoys=check_decoys, rearranged=check_rearranged)[part](pool)
    with open(output, "w") as f:
        json.dump(result, f, indent=1)
