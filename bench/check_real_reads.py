"""Checks `riffstorm reads` on a real metagenome, whose true composition is unknown.

Usage: check_real_reads.py TEST RIFFSTORM MINIMAP2 GENOME_DIR READS_1 READS_2 WORK_DIR OUTPUT.json

TEST is one of
  spike     adds a known fraction of simulated pairs from a diverged genome to disjoint parts of the sample
            and compares the increase of the estimate with it;
  minimap2  compares hits and divergence with minimap2, pair by pair;
  parts     compares estimates of disjoint parts of the sample with their intervals;
  panels    shows how the estimates depend on the references;
  ecotypes  compares how many pairs go to each of six ecotypes with minimap2, given all of them at once.
"""
import gzip
import itertools
import json
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
import simulate

TEST, TOOL, MINIMAP2, GENOMES, READS_1, READS_2, WORK, OUTPUT = sys.argv[1:9]
READ, ERROR = 150, 0.005
STRAINS = {"MED4 (HLI)": "GCA_000011465.1", "MIT9312 (HLII)": "GCA_000012645.1",
           "NATL2A (LLI)": "GCA_000012465.1", "SS120 (LLII)": "GCA_000007925.1",
           "MIT9211 (LLIII)": "GCA_000018585.1", "MIT9313 (LLIV)": "GCA_000011485.1"}
MORE = {"AS9601 (HLII)": "GCA_000015645.1", "MIT9301 (HLII)": "GCA_000015965.1",
        "MIT9215 (HLII)": "GCA_000018065.1", "MIT9202 (HLII)": "GCA_000158595.1"}
PART = 200_000
COMPLEMENT = np.array([3, 2, 1, 0], np.uint8)


def files(strains):
    return [f"{GENOMES}/{a}.fna" for a in strains.values()]


def split(parts, size):
    """Writes disjoint parts of the sample, spread over the file, as FASTA."""
    for mate, path in enumerate((READS_1, READS_2)):
        out = [open(f"{WORK}/part{i}_{mate}.fa", "wb") for i in range(parts)]
        with gzip.open(path, "rb") as f:
            for n in range(parts * size):
                record = list(itertools.islice(f, 4))
                if len(record) < 4:
                    sys.exit(f"the sample has only {n} pairs")
                out[n % parts].write(b">p%d\n%s" % (n, record[1]))
        for o in out:
            o.close()


def estimate(references, reads, out, *options):
    os.makedirs(out, exist_ok=True)
    subprocess.run([TOOL, "reads", "-t", "1", "-o", out, "--reads", reads[0], "--mates", reads[1],
                    *options, *references], check=True, capture_output=True)
    with open(f"{out}/reads.json") as f:
        return json.load(f)


def source(result, accession):
    return next(s for s in result["sources"] if s["reference"] == accession)


def pairs(rng, genome, count):
    inserts = np.clip(rng.normal(350, 40, count).astype(int), READ, None)
    starts = (rng.random(count) * (len(genome) - inserts)).astype(int)
    at = np.arange(READ)
    left = genome[starts[:, None] + at]
    right = COMPLEMENT[genome[(starts + inserts - 1)[:, None] - at]]
    swap = (rng.random(count) < 0.5)[:, None]
    for reads in (np.where(swap, right, left), np.where(swap, left, right)):
        wrong = rng.random(reads.shape) < ERROR
        yield np.where(wrong, (reads + rng.integers(1, 4, reads.shape)) % 4, reads).astype(np.uint8)


def spike(case):
    part, name, kappa, fraction = case
    accession = STRAINS[name]
    rng = np.random.default_rng([part, int(kappa * 100), int(fraction * 1000), len(name)])
    out = f"{WORK}/spike_{part}_{accession}_{kappa}_{fraction}"
    os.makedirs(out)
    genome, truth = simulate.diverge(rng, simulate.read(f"{GENOMES}/{accession}.fna"), kappa,
                                     variation=0.5, indels=0.05)
    count = round(PART * fraction / (1 - fraction))
    for mate, reads in enumerate(pairs(rng, genome, count)):
        with open(f"{out}/{mate}.fa", "wb") as f:
            with open(f"{WORK}/part{part}_{mate}.fa", "rb") as sample:
                f.write(sample.read())
            f.writelines(b">s%d\n%s\n" % (i, r.tobytes()) for i, r in enumerate(simulate.BASES[reads]))
    result = source(estimate(files(STRAINS), [f"{out}/0.fa", f"{out}/1.fa"], out), accession)
    subprocess.run(["rm", "-r", out], check=True)
    return dict(part=part, strain=name, kappa=kappa, fraction=fraction, true_kappa=truth[0],
                estimate=result["fraction"], sensitivity=result["sensitivity"],
                estimate_kappa=result["kappa_ud"], reliable=result["reliable"])


def base(part):
    return estimate(files(STRAINS), [f"{WORK}/part{part}_{m}.fa" for m in (0, 1)], f"{WORK}/base{part}")


def test_spike(pool):
    split(20, PART)
    bases = list(pool.map(base, range(20)))
    cases = [(p, s, k, f) for s in ("SS120 (LLII)", "MED4 (HLI)", "MIT9312 (HLII)")
             for k in (0.02, 0.05, 0.1, 0.15) for f in (0.01, 0.1) for p in range(20)]
    rows = list(pool.map(spike, cases))
    report_spike(bases, rows)
    return dict(bases=bases, rows=rows)


def report_spike(bases, rows):
    """What the sample had before is its estimate if most reads have a hit, and otherwise the fraction found."""
    print("strain kappa added | before, expected, estimate (medians) | estimate / expected, median and range | "
          "expected value in 95% interval, reliable")
    for key, group in itertools.groupby(rows, lambda r: (r["strain"], r["kappa"], r["fraction"])):
        group, f = list(group), key[2]
        befores, wanted, inside = [], [], []
        for r in group:
            s = source(bases[r["part"]], STRAINS[key[0]])
            before = s["fraction"]["value"] if s["fraction"] and s["sensitivity"] > 0.5 else s["detected"]
            expected = before * (1 - f) + f
            befores.append(before)
            wanted.append(expected)
            inside.append(r["estimate"]["low"] <= expected <= r["estimate"]["high"])
        got = [r["estimate"]["value"] for r in group]
        ratio = np.array(got) / wanted
        print(f"{key[0]:16} {key[1]:4} {f:4.0%} | {np.median(befores):.3%} {np.median(wanted):.3%} {np.median(got):.3%} | "
              f"{np.median(ratio):.3f} ({ratio.min():.3f} to {ratio.max():.3f}) | {np.mean(inside):4.0%} "
              f"{np.mean([r['reliable'] for r in group]):4.0%}")


def summary(result):
    for s in result["sources"]:
        f, k = s["fraction"], s["kappa_ud"]
        if f:
            print(f"  {s['reference']} {f['value']:8.3%} ({f['low']:.3%} to {f['high']:.3%}) hits "
                  f"{s['hits'] / result['fragments']:.3%} reversed {s['hits_reversed'] / result['fragments']:.4%} "
                  f"sensitivity {s['sensitivity']:.2f} kappa {k['value']:.3f} reliable {s['reliable']}")


def test_parts(pool):
    split(20, PART)
    results = list(pool.map(base, range(20)))
    print("strain | parts with an estimate, of 20 | their mean, spread (2.5% to 97.5% of a normal) | mean width of the interval")
    for name, accession in STRAINS.items():
        fractions = [f for r in results if (f := source(r, accession)["fraction"])]
        if len(fractions) < 2:
            print(f"{name:16} | {len(fractions)}")
            continue
        values = np.array([f["value"] for f in fractions])
        width = np.mean([f["high"] - f["low"] for f in fractions])
        print(f"{name:16} | {len(fractions)} | {values.mean():.3%} {3.92 * values.std(ddof=1):.3%} | {width:.3%}")
    return results


def test_panels(pool):
    split(1, 1_000_000)
    panels = {"MIT9312 alone": {"x": STRAINS["MIT9312 (HLII)"]}, "six ecotypes": STRAINS,
              "ten genomes": {**STRAINS, **MORE}}
    reads = [f"{WORK}/part0_{m}.fa" for m in (0, 1)]
    jobs = {n: pool.submit(estimate, files(p), reads, f"{WORK}/{i}") for i, (n, p) in enumerate(panels.items())}
    results = {}
    for name, job in jobs.items():
        results[name] = job.result()
        sources = results[name]["sources"]
        print(f"{name}: pairs with a hit {results[name]['fragments_hit'] / results[name]['fragments']:.2%}, "
              f"sum of fractions {sum(s['fraction']['value'] for s in sources if s['fraction']):.2%}")
        summary(results[name])
    return results


def test_minimap2(pool):
    split(1, 1_000_000)
    reads = [f"{WORK}/part0_{m}.fa" for m in (0, 1)]
    out = {}
    for name in ("MIT9312 (HLII)", "MED4 (HLI)", "SS120 (LLII)"):
        reference = f"{GENOMES}/{STRAINS[name]}.fna"
        result = estimate([reference], reads, f"{WORK}/hits", "--hits")
        found = {}
        with open(f"{WORK}/hits/read_hits.tsv") as f:
            next(f)
            for line in f:
                read, _, _, start, _, matches, _ = line.rstrip("\n").split("\t")
                found[read] = int(start), int(matches)
        sam = subprocess.run([MINIMAP2, "-ax", "sr", "--secondary=no", "-t", "8", reference, *reads],
                             check=True, capture_output=True, text=True).stdout
        mapped = {}
        for line in sam.splitlines():
            if line.startswith("@"):
                continue
            f = line.split("\t")
            flag = int(f[1])
            if flag & 0x904:
                continue
            aligned = sum(int(n) for n, op in _cigar(f[5]) if op in "MID=X")
            edits = next(int(t[5:]) for t in f[11:] if t.startswith("NM:i:"))
            old = mapped.get(f[0], (10**9, 0, 0))
            mapped[f[0]] = min(old[0], int(f[3]) - 1), old[1] + edits, old[2] + aligned
        both = found.keys() & mapped.keys()
        near = np.mean([abs(found[r][0] - mapped[r][0]) <= 200 for r in both]) if both else 0
        edits = sum(m[1] for m in mapped.values()) / max(1, sum(m[2] for m in mapped.values()))
        longer = {r for r, m in mapped.items() if m[2] >= 200}
        s = result["sources"][0]
        print(f"{name}: pairs with a hit: RiffStorm {len(found):,}, minimap2 {len(mapped):,}, both {len(both):,}; "
              f"same place (200 bp) {near:.2%}")
        print(f"  with at least 200 aligned bases: {len(longer):,}, of these found {len(longer & found.keys()) / max(1, len(longer)):.1%}; "
              f"only RiffStorm {len(found.keys() - mapped.keys()):,}, by chance {s['hits_reversed']:,}")
        print(f"  differences per aligned base (minimap2) {edits:.4f}; kappa (RiffStorm) {s['kappa_ud']['value']:.4f}; "
              f"fraction {s['fraction']['value']:.2%} ({s['fraction']['low']:.2%} to {s['fraction']['high']:.2%}), "
              f"sensitivity {s['sensitivity']:.2f}, reliable {s['reliable']}")
        out[name] = dict(source=s, minimap2=len(mapped), both=len(both), same_place=near, edits=edits,
                         longer=len(longer), longer_found=len(longer & found.keys()))
    return out


def test_ecotypes(pool):
    split(1, 1_000_000)
    reads = [f"{WORK}/part0_{m}.fa" for m in (0, 1)]
    both = pool.submit(estimate, files(STRAINS), reads, f"{WORK}/hits")
    owner, joined = {}, f"{WORK}/all.fna"
    with open(joined, "w") as out:
        for accession in STRAINS.values():
            with open(f"{GENOMES}/{accession}.fna") as f:
                for line in f:
                    if line.startswith(">"):
                        owner[line[1:].split()[0]] = accession
                    out.write(line)
    sam = subprocess.run([MINIMAP2, "-ax", "sr", "--secondary=no", "-t", "8", joined, *reads],
                         check=True, capture_output=True, text=True).stdout
    best = {}
    for line in sam.splitlines():
        f = line.split("\t")
        if line.startswith("@") or int(f[1]) & 0x904:
            continue
        aligned = sum(int(n) for n, op in _cigar(f[5]) if op in "MID=X")
        # Of two mates, the one with the longer alignment counts.
        best[f[0]] = max(best.get(f[0], (0, "")), (aligned, owner[f[2]]))
    result = both.result()
    n = result["fragments"]
    print("strain | pairs found: RiffStorm, minimap2 | by chance | estimate, 95% interval, chance of a hit, kappa, reliable")
    for name, accession in STRAINS.items():
        s = source(result, accession)
        mapped = sum(a == accession for _, a in best.values())
        f = s["fraction"] or dict(value=0, low=s["detected"] if s["at_most"] else 0, high=s["at_most"] or 0)
        print(f"{name:16} | {s['detected']:.4%} {mapped / n:.4%} | {s['hits_reversed'] / n:.4%} | {f['value']:.3%} "
              f"({f['low']:.3%} to {f['high']:.3%}) {s['sensitivity'] or 0:.2f} {(s['kappa_ud'] or f)['value']:.3f} {s['reliable']}")
        s["minimap2"] = mapped
    return result


def _cigar(text):
    number = ""
    for c in text:
        if c.isdigit():
            number += c
        else:
            yield number, c
            number = ""


def main():
    os.makedirs(WORK, exist_ok=True)
    with ProcessPoolExecutor(len(os.sched_getaffinity(0))) as pool:
        result = globals()[f"test_{TEST}"](pool)
    with open(OUTPUT, "w") as f:
        json.dump(result, f, indent=1)


if __name__ == "__main__":
    main()
