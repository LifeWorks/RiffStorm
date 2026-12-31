#!/usr/bin/env python3
"""Check E-values on decoys and kappa on simulated genomes. Needs numpy.

Usage: validate_statistics.py decoys|kappa RIFFSTORM GENOME_DIR WORK_DIR OUTPUT.json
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
LEVELS = (0.01, 0.1, 1, 10)
KAPPAS = (0.02, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3)
SCENARIOS = {
    "uniform": {},
    "varying": dict(variation=0.5),
    "missing 20%": dict(missing=0.2),
    "missing 50%": dict(missing=0.5),
    "varying, missing 50%": dict(variation=0.5, missing=0.5),
    "varying, missing 20%, indels": dict(variation=0.5, missing=0.2, indels=0.05),
    "codon": dict(codon=True),
    "codon, varying, missing 20%": dict(codon=True, variation=0.5, missing=0.2),
}
SETTINGS = {
    "default": [],
    "good_min 3": ["--good-min", "3"],
    "storm 20, boundary 240, good_min 3": ["--storm-size", "20", "--boundary", "240", "--good-min", "3"],
    "storm 20, boundary 240, good_min 2": ["--storm-size", "20", "--boundary", "240", "--good-min", "2"],
}


def run(folder, reference, targets, *options):
    subprocess.run([binary, "run", "-t", "1", "--ref", os.path.basename(reference)[:-4], "-o", folder,
                    reference, *targets, *options], check=True, capture_output=True)
    with open(f"{folder}/summary.json") as f:
        return json.load(f)["comparisons"]


def decoys(job):
    reference, setting, background = job
    name = os.path.basename(reference)[:-4]
    folder = f"{work}/d_{name}_{list(SETTINGS).index(setting)}_{background}"
    found = {}
    for c in run(folder, reference, sorted(glob.glob(f"{work}/decoys/*.fna")),
                 "--background", background, *SETTINGS[setting]):
        if c["target"].startswith("decoy"):
            with open(f"{folder}/{name}__{c['target']}.hits.tsv") as f:
                e = [float(line.split("\t")[9]) for line in f.read().splitlines()[1:]]
            found[c["target"]] = [sum(x <= level for x in e) for level in LEVELS] + [
                len(e), c["cloud_stats"]["expected_random_hits"]]
    shutil.rmtree(folder)
    return setting, background, found


def kappa(job):
    base, scenario, value, repeat = job
    index = (["random", "real"].index(base), list(SCENARIOS).index(scenario), KAPPAS.index(value), repeat)
    rng = np.random.default_rng(index)
    folder = f"{work}/k_" + "_".join(map(str, index))
    os.makedirs(folder)
    seq = read(f"{genomes}/{REFERENCE}.fna") if base == "real" else rng.integers(0, 4, 1_900_000, dtype=np.uint8)
    copy, truth = diverge(rng, seq, value, **SCENARIOS[scenario])
    write(f"{folder}/r.fna", seq)
    write(f"{folder}/t.fna", copy)
    c = run(folder, f"{folder}/r.fna", [f"{folder}/t.fna"])[1]
    shutil.rmtree(folder)
    s = c["cloud_stats"]
    return base, scenario, value, truth, s["over_hits"], s["over_storms"], s["corrected"]


def check_decoys(pool):
    os.makedirs(f"{work}/decoys", exist_ok=True)
    files = sorted(glob.glob(f"{genomes}/GCA_*.fna"))
    for f in files:
        write(f"{work}/decoys/decoy_{os.path.basename(f)}", read(f)[::-1])
    # Seed 1 was used while the model was being developed.
    chosen = [files[i] for i in np.random.default_rng(2).choice(len(files), 12, replace=False)]
    jobs = [(r, s, b) for r in chosen for s in SETTINGS for b in ("markov", "composition", "uniform")]
    totals, comparisons, result = defaultdict(lambda: np.zeros(len(LEVELS) + 2)), defaultdict(int), {}
    for setting, background, found in pool.map(decoys, jobs):
        for counts in found.values():
            totals[setting, background] += counts
            comparisons[setting, background] += 1
    print(f"Hits per comparison with E at most {LEVELS}; all hits; expected number of all hits")
    for key, t in totals.items():
        mean = t / comparisons[key]
        result[" | ".join(key)] = mean.tolist()
        print(f"{key[1]:12} {key[0]:36}", " ".join(f"{x:9.4g}" for x in mean), f" ({comparisons[key]} comparisons)")
    return result


def check_kappa(pool):
    jobs = [(b, s, k, r) for b in ("random", "real") for s in SCENARIOS for k in KAPPAS for r in range(REPEATS)]
    groups, result = defaultdict(list), []
    for base, scenario, value, *rest in pool.map(kappa, jobs, chunksize=4):
        groups[base, scenario, value].append(rest)
    print("Mean error of kappa: over hits, over storms, corrected; RMSE, coverage, reliable, largest error if reliable; error of absent, coverage")
    for (base, scenario, value), rows in groups.items():
        kind = "kappa_cud" if "codon" in scenario else "kappa_ud"
        errors = lambda f: np.array([f(r) for r in rows if r[3]])
        inside = lambda e, truth: e["low"] <= truth <= e["high"]
        fixed = errors(lambda r: r[3][kind]["value"] - r[0][0])
        row = dict(
            base=base, scenario=scenario, kappa=value, runs=len(rows), with_hits=len(fixed),
            over_hits=errors(lambda r: r[1][kind] - r[0][0]).mean(),
            over_storms=errors(lambda r: r[2][kind] - r[0][0]).mean(),
            corrected=fixed.mean(), rmse=np.sqrt((fixed**2).mean()),
            coverage=errors(lambda r: inside(r[3][kind], r[0][0])).mean(),
            reliable=errors(lambda r: r[3]["reliable"]).mean(),
            reliable_error=errors(lambda r: abs(r[3][kind]["value"] - r[0][0]) if r[3]["reliable"] else 0).max(),
            absent=errors(lambda r: r[3]["absent"]["value"] - r[0][1]).mean(),
            absent_coverage=errors(lambda r: inside(r[3]["absent"], r[0][1])).mean(),
        )
        result.append({k: v if isinstance(v, (str, int)) else float(v) for k, v in row.items()})
        print(f"{base:7}{scenario:30}{value:5.2f}", " ".join(
            f"{row[k]:8.4f}" for k in ("over_hits", "over_storms", "corrected", "rmse", "coverage", "reliable", "reliable_error", "absent", "absent_coverage")))
    return result


if __name__ == "__main__":
    with ProcessPoolExecutor(len(os.sched_getaffinity(0))) as pool:
        result = dict(decoys=check_decoys, kappa=check_kappa)[part](pool)
    with open(output, "w") as f:
        json.dump(result, f, indent=1)
