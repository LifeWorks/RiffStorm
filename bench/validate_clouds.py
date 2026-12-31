#!/usr/bin/env python3
"""Compare seeds, observed variants and all neighbours at the same rate of false hits. Needs numpy.

Usage: validate_clouds.py real|simulated RIFFSTORM GENOME_DIR WORK_DIR OUTPUT.json [SETTING]
SETTING, 0 or 1, runs only one set of parameters.

Clouds are expanded with one set of genomes and evaluated on others. For each way of making clouds, the
E-value threshold is the one that gives RATE hits per comparison with reversed genomes. Real genomes are
split at random into halves. The simulated ones descend from a random or real sequence along a random
tree, so that every hit can be checked against its true position.
"""
import glob, json, os, shutil, subprocess, sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from simulate import BASES, read, write

part = sys.argv[1]
binary, genomes, work, output = map(os.path.abspath, sys.argv[2:6])
K = 12
RATES = (0.1, 1)
MODES = ("seeds", "1 round", "2 rounds", "4 rounds", "all neighbours")
SETTINGS = {"default": [], "storm 20, boundary 240, good_min 2": ["--storm-size", "20", "--boundary", "240", "--good-min", "2"]}

if len(sys.argv) > 6:
    chosen = list(SETTINGS)[int(sys.argv[6])]
    SETTINGS = {chosen: SETTINGS[chosen]}


def call(*args):
    return subprocess.run([binary, *map(str, args)], check=True, capture_output=True, text=True)


def all_neighbours(path, name):
    """Every k-mer at one difference from each seed."""
    contig, seqs = None, {}
    with open(path) as f:
        for line in f:
            if line[0] == ">":
                contig = line[1:].split()[0]
                seqs[contig] = []
            else:
                seqs[contig].append(line.strip().upper())
    with open(name, "w") as out:
        out.write("ref_contig\tref_pos\tseed\tvariant\tgenomes\tround\n")
        for contig, parts in seqs.items():
            seq = "".join(parts)
            for at in range(0, len(seq) - K + 1, K):
                seed = seq[at:at + K]
                if set(seed) <= set("ACGT"):
                    for i in range(K):
                        for b in "ACGT":
                            if b != seed[i]:
                                out.write(f"{contig}\t{at}\t{seed}\t{seed[:i]}{b}{seed[i + 1:]}\t0\t0\n")


def table(path, columns):
    with open(path) as f:
        lines = f.read().splitlines()
    head = lines[0].split("\t")
    index = [head.index(c) for c in columns]
    return [[line.split("\t")[i] for i in index] for line in lines[1:]]


def prepare(job):
    """Makes the clouds of one mode."""
    folder, reference, training, mode = job
    name = os.path.basename(reference)[:-4]
    out = f"{folder}/{mode.replace(' ', '_')}"
    os.makedirs(out, exist_ok=True)
    if mode == "all neighbours":
        all_neighbours(reference, f"{out}/{name}.clouds.tsv")
    elif mode != "seeds":
        call("expand", "-t", "4", "--rounds", mode.split()[0], "--ref", name, "-o", out, reference, *training)
        with open(f"{out}/{name}.expand.json") as f:
            return folder, mode, json.load(f)
    return folder, mode, None


def search(job):
    """Hits (storm position, contig, position, strand, E-value), and blocks, in one genome."""
    folder, reference, target, mode, setting = job
    name, other = (os.path.basename(p)[:-4] for p in (reference, target))
    clouds = f"{folder}/{mode.replace(' ', '_')}/{name}.clouds.tsv"
    out = f"{folder}/run_{mode.replace(' ', '_')}_{list(SETTINGS).index(setting)}_{other}"
    extra = [] if mode == "seeds" else ["--clouds", clouds]
    call("run", "-t", "1", "--ref", name, "-o", out, reference, target, *SETTINGS[setting], *extra)
    hits = [(c, int(p), t, int(q), s, float(e)) for c, p, t, q, s, e in table(
        f"{out}/{name}__{other}.hits.tsv", ("ref_contig", "ref_pos", "target_contig", "target_pos", "strand", "evalue"))]
    blocks = [(c, int(a), int(b), float(e)) for c, a, b, e in table(
        f"{out}/{name}__{other}.blocks.tsv", ("ref_contig", "ref_start", "ref_end", "evalue"))]
    with open(f"{out}/summary.json") as f:
        found = json.load(f)["comparisons"]
    found = next(c for c in found if c["target"] == other)
    with open(f"{out}/performance.json") as f:
        seconds = next(s["seconds"] for s in json.load(f)["stages"] if s["name"] == "matching")
    shutil.rmtree(out)
    covered = covered_bases([b[:3] for b in blocks if b[3] <= 0.01])
    false_blocks = sum(b[3] <= 0.01 for b in blocks)
    return folder, mode, setting, other, hits, covered, false_blocks, found["storms"], seconds


def covered_bases(ranges):
    """Length of the union of (contig, start, end)."""
    total, last = 0, (None, 0)
    for contig, a, b in sorted(ranges):
        if contig != last[0]:
            last = (contig, 0)
        total += max(0, b - max(a, last[1]))
        last = (contig, max(b, last[1]))
    return total


def threshold(evalues, comparisons, rate):
    """The largest E-value threshold with at most `rate` hits per comparison."""
    evalues = np.sort(evalues)
    allowed = int(rate * comparisons)
    return np.inf if len(evalues) <= allowed else float(np.nextafter(evalues[allowed], 0))


def evaluate(pool, cases, is_true=None):
    """Each case is (folder, reference, training, evaluation, reversed evaluation, group of each target)."""
    rounds = {(f, m): r for f, m, r in pool.map(prepare, [(f, r, t, m) for f, r, t, *_ in cases for m in MODES])}
    size = {}
    for folder, reference, *_ in cases:
        size[folder] = len(read(reference))
    jobs = [(f, r, t, m, s) for f, r, _, targets, decoys, _ in cases for m in MODES for s in SETTINGS for t in targets + decoys]
    groups = {(f, os.path.basename(t)[:-4]): g for f, _, _, _, _, g_of in cases for t, g in g_of.items()}
    found = defaultdict(list)
    for folder, mode, setting, other, *rest in pool.map(search, jobs, chunksize=2):
        found[mode, setting].append((folder, other, *rest))
    result = []
    print("Mode; threshold; storms hit in genomes of each group; wrong hits; genome in blocks; reversed: blocks E <= 0.01; time")
    for setting in SETTINGS:
        for rate in RATES:
            print(f"{setting}, {rate} hits per comparison with reversed genomes")
            for mode in MODES:
                rows = found[mode, setting]
                false = [r for r in rows if r[1].startswith("decoy")]
                limit = threshold([h[5] for r in false for h in r[2]], len(false), rate)
                hit, wrong, covered = defaultdict(list), defaultdict(list), defaultdict(list)
                for folder, other, hits, cover, _, storms, _ in rows:
                    if other.startswith("decoy"):
                        continue
                    group = groups[folder, other]
                    good = [h for h in hits if h[5] <= limit]
                    if is_true:
                        right = [h for h in good if is_true(folder, other, h)]
                        wrong[group].append((len(good) - len(right)) / max(1, len(good)))
                        good = right
                    hit[group].append(len({h[:2] for h in good}) / storms)
                    covered[group].append(cover / size[folder])
                row = dict(setting=setting, rate=rate, mode=mode, threshold=limit,
                           groups=sorted(hit), genomes=[len(hit[g]) for g in sorted(hit)],
                           storms_hit=[float(np.mean(hit[g])) for g in sorted(hit)],
                           wrong=[float(np.mean(wrong[g])) for g in sorted(hit)] if is_true else None,
                           covered=[float(np.mean(covered[g])) for g in sorted(hit)],
                           reversed_blocks=sum(r[4] for r in false), comparisons=len(false),
                           seconds=float(np.mean([r[6] for r in rows])))
                result.append(row)
                show = lambda v: " ".join(f"{x:.4f}" for x in v) if v else "-"
                print(f"  {mode:15} {limit:9.3g} | {show(row['storms_hit'])} | {show(row['wrong'])} | "
                      f"{show(row['covered'])} | {row['reversed_blocks']}/{len(false)} | {row['seconds']:.2f} s")
    print("Groups:", result[0]["groups"], "genomes:", result[0]["genomes"])
    for (folder, mode), r in rounds.items():
        if r and mode == "4 rounds":
            print(os.path.basename(folder), [(x["seen"], x["seen_reversed"], x["added"], round(x["covered"], 3)) for x in r])
    return dict(results=result, rounds={f"{os.path.basename(f)} {m}": r for (f, m), r in rounds.items() if r})


def real(pool):
    files = sorted(glob.glob(f"{genomes}/GCA_*.fna"))
    rng = np.random.default_rng(5)
    cases = []
    os.makedirs(f"{work}/decoys")
    for i, r in enumerate(rng.choice(len(files), 4, replace=False)):
        others = rng.permutation([f for f in files if f != files[r]])
        training, test = list(others[:54]), sorted(others[54:][:30])
        decoys = []
        for t in test:
            d = f"{work}/decoys/decoy_{os.path.basename(t)}"
            write(d, read(t)[::-1])
            decoys.append(d)
        folder = f"{work}/case{i}"
        os.makedirs(folder)
        cases.append((folder, files[r], training, test, decoys, {}))
    # Groups: how much of the reference blocks of seeds cover.
    first = pool.map(search, [(c[0], c[1], t, "seeds", list(SETTINGS)[0]) for c in cases for t in c[3]])
    size = {c[0]: len(read(c[1])) for c in cases}
    groups = {c[0]: c[5] for c in cases}
    path = {os.path.basename(f)[:-4]: f for f in files}
    for folder, _, _, other, _, covered, *_ in first:
        share = covered / size[folder]
        groups[folder][path[other]] = "far: below 30%" if share < 0.3 else "middle: 30% to 80%" if share < 0.8 else "near: above 80%"
    return evaluate(pool, cases)


def simulated(pool):
    """A star of 5 clades; in each, 8 genomes for expansion and 4 for evaluation.

    Rates vary between sites: a third of the sites, in runs of codons, take most changes."""
    cases, truth = [], {}
    for i, clade_kappa in enumerate((0.15, 0.2, 0.25, 0.3)):
        rng = np.random.default_rng((11, i))
        root = read(f"{genomes}/GCA_027359595.1.fna")[:1_000_000]
        n = len(root)
        speed = np.where(np.arange(n) % 3 == 2, 2.0, 0.5) * np.repeat(rng.gamma(4, 1 / 4, n // 5000 + 1), 5000)[:n]
        speed /= speed.mean()

        def child(seq, amount):
            out = seq.copy()
            changed = rng.random(n) < 1 - np.exp(-amount * speed)
            out[changed] = (out[changed] + rng.integers(1, 4, changed.sum())) % 4
            return out

        folder = f"{work}/sim{i}"
        os.makedirs(folder)
        write(f"{folder}/ref.fna", root)
        training, test, decoys, groups = [], [], [], {}
        for clade in range(5):
            base = child(root, clade_kappa)
            for j in range(12):
                path = f"{folder}/c{clade}g{j}.fna"
                leaf = child(base, 0.03)
                write(path, leaf)
                (training if j < 8 else test).append(path)
                if j >= 8:
                    groups[path] = f"{clade_kappa}"
                    decoy = f"{folder}/decoy_c{clade}g{j}.fna"
                    write(decoy, leaf[::-1])
                    decoys.append(decoy)
        cases.append((folder, f"{folder}/ref.fna", training, test, decoys, groups))
    # Without indels and rearrangements, the true position is the same.
    return evaluate(pool, cases, lambda folder, other, h: h[4] == "+" and abs(h[1] - h[3]) <= 6000)


if __name__ == "__main__":
    with ProcessPoolExecutor(len(os.sched_getaffinity(0))) as pool:
        result = dict(real=real, simulated=simulated)[part](pool)
    with open(output, "w") as f:
        json.dump(result, f, indent=1)
