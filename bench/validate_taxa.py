#!/usr/bin/env python3
"""Check E-values on decoys and kappa on simulated genomes for a group of genomes. Needs numpy.

Usage: validate_taxa.py decoys|kappa RIFFSTORM GENOME_DIR MAIN_GENOME K WORK_DIR OUTPUT.json
GENOME_DIR holds the genomes as NAME.fna; MAIN_GENOME is the one that kappa is simulated from.
"""
import csv, glob, json, os, shutil, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from simulate import diverge, read, write

part = sys.argv[1]
binary, genomes = map(os.path.abspath, sys.argv[2:4])
main, k = sys.argv[4:6]
work, output = map(os.path.abspath, sys.argv[6:8])
LEVELS = (0.01, 0.1, 1, 10)
REFERENCES = 6
REPEATS = 20
KAPPAS = (0.02, 0.05, 0.1, 0.15, 0.2)
SCENARIOS = {
    "uniform": {},
    "varying": dict(variation=0.5),
    "codon": dict(codon=True),
    "varying, missing 50%": dict(variation=0.5, missing=0.5),
    "varying, missing 20%, indels": dict(variation=0.5, missing=0.2, indels=0.05),
    "codon, varying, missing 20%": dict(codon=True, variation=0.5, missing=0.2),
}
SETTINGS = {
    "default": [],
    "good_min 3": ["--good-min", "3"],
    "storm 20, boundary 240, good_min 3": ["--storm-size", "20", "--boundary", "240", "--good-min", "3"],
}


def run(folder, reference, target, *options):
    subprocess.run([binary, "run", "-t", "1", "-k", k, "--ref", os.path.basename(reference)[:-4], "-o", folder,
                    reference, target, *options], check=True, capture_output=True)
    with open(f"{folder}/summary.json") as f:
        return [c for c in json.load(f)["comparisons"] if c["target"] == os.path.basename(target)[:-4]][0]


def decoys(job):
    reference, target, setting = job
    names = [os.path.basename(x)[:-4] for x in (reference, target)]
    folder = f"{work}/{names[0]}_{names[1]}_{list(SETTINGS).index(setting)}"
    c = run(folder, reference, target, *SETTINGS[setting])
    with open(f"{folder}/{names[0]}__{names[1]}.hits.tsv") as f:
        e = [float(row["evalue"]) for row in csv.DictReader(f, delimiter="\t")]
    shutil.rmtree(folder)
    return dict(reference=names[0], target=names[1], setting=setting, counts=[sum(x <= l for x in e) for l in LEVELS],
                hits=len(e), expected=c["cloud_stats"]["expected_random_hits"])


def kappa(job):
    scenario, value, repeat = job
    index = (list(SCENARIOS).index(scenario), KAPPAS.index(value), repeat)
    rng = np.random.default_rng(index)
    folder = f"{work}/k_" + "_".join(map(str, index))
    os.makedirs(folder)
    seq = read(f"{genomes}/{main}.fna")
    copy, truth = diverge(rng, seq, value, **SCENARIOS[scenario], filler="reversed")
    write(f"{folder}/r.fna", seq)
    write(f"{folder}/t.fna", copy)
    s = run(folder, f"{folder}/r.fna", f"{folder}/t.fna")["cloud_stats"]
    shutil.rmtree(folder)
    return dict(scenario=scenario, kappa=value, truth=truth, over_hits=s["over_hits"], corrected=s["corrected"])


def check_decoys(pool):
    os.makedirs(f"{work}/decoys", exist_ok=True)
    files = sorted(glob.glob(f"{genomes}/*.fna"))
    for f in files:
        write(f"{work}/decoys/decoy_{os.path.basename(f)}", read(f)[::-1])
    first = f"{genomes}/{main}.fna"
    others = [f for f in files if f != first]
    chosen = [first] + [others[i] for i in np.random.default_rng(1).choice(len(others), REFERENCES - 1, replace=False)]
    rows = list(pool.map(decoys, [(r, t, s) for s in SETTINGS for r in chosen for t in sorted(glob.glob(f"{work}/decoys/*.fna"))]))
    print(f"Hits per comparison with E at most {LEVELS}; all hits; expected number of all hits")
    for s in SETTINGS:
        x = np.array([r["counts"] + [r["hits"], r["expected"]] for r in rows if r["setting"] == s], float)
        print(f"{s:36}", " ".join(f"{v:9.4g}" for v in x.mean(0)), f" ({len(x)} comparisons)")
    return rows


def check_kappa(pool):
    rows = list(pool.map(kappa, [(s, v, r) for s in SCENARIOS for v in KAPPAS for r in range(REPEATS)]))
    print("Mean error of kappa: over hits, corrected; coverage, reliable, runs with an estimate")
    for s in SCENARIOS:
        kind = "kappa_cud" if "codon" in s else "kappa_ud"
        for v in KAPPAS:
            some = [r for r in rows if r["scenario"] == s and r["kappa"] == v and r["corrected"]]
            if not some:
                print(f"{s:30}{v:5.2f}  no estimates")
                continue
            c = [(r["corrected"][kind], r["truth"][0]) for r in some]
            print(f"{s:30}{v:5.2f} {np.mean([r['over_hits'][kind] - r['truth'][0] for r in some]):8.4f}"
                  f" {np.mean([e['value'] - t for e, t in c]):8.4f} {np.mean([e['low'] <= t <= e['high'] for e, t in c]):6.2f}"
                  f" {np.mean([r['corrected']['reliable'] for r in some]):6.2f} {len(some):4}")
    return rows


if __name__ == "__main__":
    with ProcessPoolExecutor(len(os.sched_getaffinity(0))) as pool:
        result = dict(decoys=check_decoys, kappa=check_kappa)[part](pool)
    with open(output, "w") as f:
        json.dump(result, f)
