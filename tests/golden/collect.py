#!/usr/bin/env python3
"""Copy Stormhits tables and untimed statistics from original-program runs."""
import glob, json, os, sys

runs, out = sys.argv[1:]
FIELDS = ["StormCount", "NumberOfMatchPoints", "MeanMatchScore", "VarianceMatchScore",
          "MaxMatchScore", "SequenceLength", "Stormsize"]
for run in sorted(glob.glob(runs + "/*")):
    name = os.path.basename(run)
    dest = f"{out}/{name}"
    os.makedirs(dest, exist_ok=True)
    stats = {}
    for refdir in sorted(glob.glob(run + "/output/*/")):
        ref = os.path.basename(refdir[:-1])
        for f in sorted(glob.glob(refdir + "*_Stormhits.xls")):
            tgt = os.path.basename(f).rsplit("_", 5)[0]
            with open(f) as src, open(f"{dest}/{ref}__{tgt}.tsv", "w") as dst:
                header, *rows = [l for l in src.read().split("\n") if l]
                # Go iterates contigs in random map order; sort so multi-contig goldens are stable.
                if name == "multicontig":
                    rows.sort(key=lambda r: [int(x) for x in r.split("\t")])
                dst.write("\n".join([header, *rows]) + "\n")
        text = open(refdir + "weather_forecast.json").read()
        # The original writes an empty file when any variance is NaN.
        stats[ref] = {s["TargetName"]: {k: s[k] for k in FIELDS}
                      for s in json.loads(text)["Systems"]} if text else None
    with open(f"{dest}/stats.json", "w") as f:
        json.dump(stats, f, indent=2, sort_keys=True)
        f.write("\n")
