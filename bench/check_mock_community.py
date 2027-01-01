"""Checks `riffstorm reads` on a real sample of known composition: the ZymoBIOMICS community standards.

Usage: check_mock_community.py TEST RIFFSTORM MINIMAP2 STRAIN_DIR RELATIVE_DIR READS_1 READS_2 PAIRS WORK_DIR OUTPUT.json

STRAIN_DIR has the genomes of the ten strains (folder Genomes of ZymoBIOMICS.STD.refseq.v3), RELATIVE_DIR genomes of
relatives from RefSeq as ACCESSION.fna. The first PAIRS pairs are used, or all with 0.

The fraction of the pairs that comes from each strain is measured with minimap2, which gets the genomes of all ten strains
together. A reference that is only related lacks parts of the genome of the strain. The expected value is then between
the fraction of pairs from parts that minimap2 can align between the two genomes, and that of all pairs of the strain.

TEST is one of
  strains    the references are the genomes of the strains;
  relatives  each reference is a relative of one strain, one at a time and one for each species together;
  absent     the strains and, in addition, relatives that are not in the sample.
"""
import collections
import gzip
import itertools
import json
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

TEST, TOOL, MINIMAP2, STRAINS, RELATIVES, READS_1, READS_2, PAIRS, WORK, OUTPUT = sys.argv[1:11]
THREADS = len(os.sched_getaffinity(0))
# Percent of the DNA according to the manufacturer: even and logarithmic standard.
NOMINAL = {"Pseudomonas_aeruginosa": (12, 8.9), "Escherichia_coli": (12, 0.089), "Salmonella_enterica": (12, 0.089),
           "Lactobacillus_fermentum": (12, 0.0089), "Enterococcus_faecalis": (12, 0.00089),
           "Staphylococcus_aureus": (12, 0.000089), "Listeria_monocytogenes": (12, 89.1), "Bacillus_subtilis": (12, 0.89),
           "Saccharomyces_cerevisiae": (2, 0.89), "Cryptococcus_neoformans": (2, 0.00089)}
SAME = {"Pseudomonas_aeruginosa": ("PAO1", "GCF_000006765.1"), "Escherichia_coli": ("K-12 MG1655", "GCF_000005845.2"),
        "Salmonella_enterica": ("LT2", "GCF_000006945.2"), "Lactobacillus_fermentum": ("IFO 3956", "GCF_000010145.1"),
        "Enterococcus_faecalis": ("V583", "GCF_000007785.1"), "Staphylococcus_aureus": ("NCTC 8325", "GCF_000013425.1"),
        "Listeria_monocytogenes": ("EGD-e", "GCF_000196035.1"), "Bacillus_subtilis": ("168", "GCF_000009045.1")}
SISTER = {"Pseudomonas_aeruginosa": ("P. paraeruginosa PA7", "GCF_000017205.1"),
          "Escherichia_coli": ("E. fergusonii", "GCF_000026225.1"), "Salmonella_enterica": ("S. bongori", "GCF_000252995.1"),
          "Staphylococcus_aureus": ("S. epidermidis", "GCF_000007645.1"),
          "Listeria_monocytogenes": ("L. innocua", "GCF_000195795.1"), "Bacillus_subtilis": ("B. velezensis", "GCF_000015785.2")}
FAR = {"Listeria_monocytogenes": ("L. welshimeri", "GCF_000060285.1")}


def relative(accession):
    return f"{RELATIVES}/{accession}.fna"


def prepare():
    """Writes the pairs to use and the genomes of the strains with the name of the strain in that of each contig."""
    reads = [READS_1, READS_2]
    if int(PAIRS):
        reads = [f"{WORK}/{m}.fq" for m in (1, 2)]
        for path, out in zip((READS_1, READS_2), reads):
            with gzip.open(path, "rb") as f, open(out, "wb") as o:
                n = sum(1 for line in itertools.islice(f, 4 * int(PAIRS)) if o.write(line))
            if n != 4 * int(PAIRS):
                sys.exit(f"{path} has only {n // 4} reads")
    genomes, lengths = {}, {}
    for strain in NOMINAL:
        path, = (f"{STRAINS}/{f}" for f in os.listdir(STRAINS) if f.startswith(strain))
        genomes[strain] = f"{WORK}/{strain}.fna"
        n = -1
        with open(path) as f, open(genomes[strain], "w") as out:
            for line in f:
                if line.startswith(">"):
                    n += 1
                    out.write(f">{strain}|{n}\n")
                    lengths[f"{strain}|{n}"] = 0
                elif line.strip():
                    out.write(line.strip() + "\n")
                    lengths[f"{strain}|{n}"] += len(line.strip())
    return reads, genomes, lengths


def assign(reads, genomes):
    """Pairs of each strain, and the places (start, end, weight) on each contig.

    A pair belongs to the strain with the highest sum of the alignment scores of its mates. Pairs with the same sum for
    several strains, mostly from ribosomal RNA, are divided in proportion to the other pairs of these strains.
    """
    joined = f"{WORK}/strains.fna"
    with open(joined, "wb") as out:
        for path in genomes.values():
            with open(path, "rb") as f:
                out.write(f.read())
    sam = subprocess.Popen([MINIMAP2, "-ax", "sr", "--secondary=yes", "-N", "50", "-p", "0.9", "-t", str(THREADS), joined,
                            *reads], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    places, edits, counts = collections.defaultdict(list), collections.defaultdict(lambda: [0, 0]), collections.Counter()
    tied, state = collections.defaultdict(list), dict(name=None, pairs=0, best={})

    def close():
        best = state["best"]
        if not best:
            return
        total = collections.Counter()
        for (strain, _), v in best.items():
            total[strain] += v[0]
        top = max(total.values())
        place = {s: max(v for (x, _), v in best.items() if x == s)[1:] for s, n in total.items() if n == top}
        if len(place) == 1:
            (s, (contig, start, end)), = place.items()
            counts[s] += 1
            places[contig].append((start, end, 1))
        else:
            tied[tuple(sorted(place))].append(place)

    for line in sam.stdout:
        if line[0] == "@":
            continue
        f = line.rstrip().split("\t")
        flag = int(f[1])
        if f[0] != state["name"]:
            close()
            state.update(name=f[0], pairs=state["pairs"] + 1, best={})
        if flag & 0x804:
            continue
        aligned = reference = 0
        for n, op in re.findall(r"(\d+)([MIDNSHP=X])", f[5]):
            aligned += int(n) * (op in "M=XI")
            reference += int(n) * (op in "M=XDN")
        tags = {t[:2]: t[5:] for t in f[11:]}
        if aligned < 50 or int(tags["NM"]) > 0.1 * aligned:
            continue
        strain = f[2].split("|")[0]
        if not flag & 0x100:
            edits[strain][0] += int(tags["NM"])
            edits[strain][1] += aligned
        start, key = int(f[3]) - 1, (strain, flag & 0x80)
        state["best"][key] = max(state["best"].get(key, (0,)), (int(tags["AS"]), f[2], start, start + reference))
    close()
    if sam.wait():
        sys.exit("minimap2 failed")
    clear = counts.copy()
    for strains, pairs in tied.items():
        weights = np.array([clear[s] for s in strains], float)
        weights = weights / weights.sum() if weights.sum() else np.full(len(strains), 1 / len(strains))
        for s, w in zip(strains, weights):
            counts[s] += w * len(pairs)
            for place in pairs:
                contig, start, end = place[s]
                places[contig].append((start, end, w))
    print(f"pairs that fit several strains equally well: {sum(map(len, tied.values())):,}")
    return state["pairs"], counts, places, {s: a / max(b, 1) for s, (a, b) in edits.items()}


def shared(strain_genome, lengths, accession):
    """Which bases of the strain minimap2 aligns to the relative, and the differences per aligned base."""
    paf = subprocess.run([MINIMAP2, "-x", "asm20", "-k", "13", "-w", "5", "-m", "25", "-s", "40",
                          "-c", "--secondary=no", "-t", "4", relative(accession), strain_genome],
                         check=True, capture_output=True, text=True).stdout
    mask = {c: np.zeros(n + 1, bool) for c, n in lengths.items()}
    different = total = 0
    for line in paf.splitlines():
        f = line.split("\t")
        tags = dict((t[:2], t[5:]) for t in f[12:])
        n = int(f[10])
        different += float(tags["de"]) * n
        total += n
        at = int(f[2]) if f[4] == "+" else int(f[3])
        step = 1 if f[4] == "+" else -1
        for size, op in re.findall(r"(\d+)([MID])", tags["cg"]):
            size = int(size)
            if op == "M":
                mask[f[0]][min(at, at + step * size):max(at, at + step * size)] = True
            if op != "D":
                at += step * size
    return mask, different / max(total, 1)


def estimate(references, reads, out, threads):
    os.makedirs(out, exist_ok=True)
    subprocess.run([TOOL, "reads", "-t", str(threads), "-o", out, "--reads", reads[0], "--mates", reads[1], *references],
                   check=True, capture_output=True)
    with open(f"{out}/reads.json") as f:
        return json.load(f)


def report(name, s, pairs, expected, extra=""):
    f = s["fraction"] or dict(value=0, low=s["detected"] if s["at_most"] else 0, high=s["at_most"] or 0)
    k = (s["kappa_ud"] or dict(value=0))["value"]
    ratio = f"{f['value'] / expected:.3f}" if expected else "-"
    inside = f["low"] <= expected <= f["high"]
    print(f"{name:52} | {expected:.5%} | {s['detected']:.5%} {s['hits_by_chance'] / pairs:.5%} | {f['value']:.5%} "
          f"({f['low']:.5%} to {f['high']:.5%}) | {ratio} {inside} | {s['sensitivity'] or 0:.2f} {k:.3f} | "
          f"{s['reliable']}{extra}", flush=True)
    return dict(name=name, expected=expected, estimate=s)


HEADER = ("reference | expected | detected, by chance | estimate, 95% interval | estimate / expected, in the interval | "
          "chance of a hit, kappa | reliable")


def main():
    os.makedirs(WORK, exist_ok=True)
    reads, genomes, lengths = prepare()
    pairs, counts, places, edits = assign(reads, genomes)
    truth = {s: counts[s] / pairs for s in NOMINAL}
    print(f"{pairs:,} pairs, {sum(counts.values()) / pairs:.2%} from the strains\nstrain | nominal DNA, even and log | pairs "
          "(minimap2) | differences per base")
    for s, (even, log) in NOMINAL.items():
        print(f"{s:25} | {even}% {log}% | {counts[s]:,.1f} {truth[s]:.5%} | {edits.get(s, 0):.4f}")
    rows = []
    if TEST in ("strains", "absent"):
        extra = list(itertools.chain(SISTER.items(), FAR.items())) if TEST == "absent" else []
        result = estimate([*genomes.values(), *(relative(a) for _, (_, a) in extra)], reads, f"{WORK}/out", THREADS)
        print(HEADER)
        names = [(s, truth[s]) for s in genomes] + [(f"{n} (not in the sample)", 0) for _, (n, _) in extra]
        rows = [report(n, s, pairs, e) for (n, e), s in zip(names, result["sources"])]
    else:
        cases = [(s, *v) for group in (SAME, SISTER, FAR) for s, v in group.items()]
        threads = max(THREADS // 8, 1)

        def case(c):
            strain, _, accession = c
            own = {k: n for k, n in lengths.items() if k.startswith(strain + "|")}
            mask, divergence = shared(genomes[strain], own, accession)
            covered = sum(w for contig in own for a, b, w in places[contig] if b > a and mask[contig][a:b].mean() >= 0.5)
            return covered / pairs, divergence, estimate([relative(accession)], reads, f"{WORK}/{accession}", threads)

        with ThreadPoolExecutor(8) as pool:
            done = list(pool.map(case, cases))
        print("one reference at a time\n" + HEADER + " | differences between the genomes, pairs of the strain in shared parts")
        expected = {}
        for (strain, name, accession), (e, d, result) in zip(cases, done):
            expected[accession] = e, d
            rows.append(report(f"{strain} {name}", result["sources"][0], pairs, e,
                               f" | {d:.4f} {e / max(truth[strain], 1e-12):.3f} | all pairs of the strain {truth[strain]:.5%}"))
            rows[-1]["divergence"] = d
        for title, group in (("other strains", SAME), ("other species", SISTER)):
            result = estimate([relative(a) for _, a in group.values()], reads, f"{WORK}/{title[:8]}", THREADS)
            print(f"{title} together\n{HEADER} | differences between the genomes")
            for (strain, (name, accession)), s in zip(group.items(), result["sources"]):
                e, d = expected[accession]
                rows.append(report(f"{strain} {name}", s, pairs, e, f" | {d:.4f} | all pairs of the strain {truth[strain]:.5%}"))
                rows[-1].update(divergence=d, together=title)
    with open(OUTPUT, "w") as f:
        json.dump(dict(pairs=pairs, truth=truth, differences=edits, rows=rows), f, indent=1)


if __name__ == "__main__":
    main()
