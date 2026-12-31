#!/usr/bin/env bash
# Usage: bench/run.sh RIFFSTORM GENOME_DIR WORK_DIR [ORIGINAL]
# GENOME_DIR is made by make_genomes.py; ORIGINAL is the original Go binary.
# Run on an otherwise idle machine with at least 48 cores.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
rs=$(realpath "$1") genomes=$(realpath "$2") work=$3 original=${4:+$(realpath "$4")}
mkdir -p "$work"; cd "$work"
ds=109PromarinusGenomes18Nov2023
mapfile -t real < <(find "$repo/references/$ds" -name '*.fna' | sort)
timed() { /usr/bin/time -f 'wall %e s, max RSS %M KB' "$@" 2>&1 >/dev/null | sed 's/; results in.*//' | paste -sd'|'; }

lscpu | grep 'Model name'; uptime
echo "== Four comparisons, one thread"
for plots in "" --plots; do
  for i in 1 2 3; do
    echo "compat $plots: $(timed "$rs" run --compat $plots -t 1 -o real "${real[@]}")"
    echo "default $plots: $(timed "$rs" run $plots -t 1 -o real "${real[@]}")"
  done
done
if [ -n "$original" ]; then
  for plots in false true; do
    for i in 1 2 3; do
      d=go_$plots$i; mkdir -p "$d/hydroplane"; ln -sfn "$repo/references" "$d/references"
      cp "$repo"/hydroplane/{mode,control} "$d/hydroplane/"
      # Summary plots cannot be turned off, so they are made tiny when plots are off.
      size=20; [ $plots = true ] || size=2
      sed -i -E "s|^firstseq *=.*|firstseq = no|; s|^plot_storms_mode *=.*|plot_storms_mode = $plots|; \
s|^plot([xy])dim *=.*|plot\1dim = $size|; s|^([kp])countdir *=.*|\1countdir = ../counts/|" "$d/hydroplane/control"
      # Keep the timing even if the program fails.
      (cd "$d/hydroplane" && GOMAXPROCS=1 /usr/bin/time -o time.txt -f 'wall %e s, max RSS %M KB' "$original" >run.log 2>&1)
      echo "original plots=$plots: $(cat "$d/hydroplane/time.txt")"
      python3 - "$d" <<'PY'
import glob, json, sys
s = [x for f in glob.glob(sys.argv[1] + "/output/*/weather_forecast.json") for x in json.load(open(f))["Systems"]]
print(f"  {len(s)} comparisons;", {k: round(sum(x[k] for x in s), 2) for k in s[0] if k.startswith("Time")})
PY
    done
  done
fi
echo "== Threads, 24 genomes, 576 comparisons"
for t in 1 2 4 8 16 32 48; do
  timed "$rs" run -t $t -o threads$t "$genomes"/g*.fna
  diff -rq -x performance.json threads1 threads$t
done
echo "== Genome length, one thread, two comparisons"
for mb in 1 2 4 8 16 32 64; do
  echo "$mb Mb: $(timed timeout 300 "$rs" run -t 1 --ref len${mb}a -o len "$genomes"/len${mb}{a,b}.fna)"
done
echo "== Contigs, one thread, two comparisons"
for n in 1 100 1000 10000; do
  echo "$n contigs: $(timed "$rs" run -t 1 --ref len2a -o split "$genomes/len2a.fna" "$genomes/split$n.fna")"
done
uptime
