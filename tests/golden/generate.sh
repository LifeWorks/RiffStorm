#!/usr/bin/env bash
# Regenerate golden data from the original Go program, built from a copy outside the repo.
# Usage: GO=/path/to/go1.23 tests/golden/generate.sh OUTPUT_DIR
# Plots are shrunk and firstseq is disabled: neither affects hits or statistics.
set -euo pipefail
out=$(realpath -m "${1:?usage: generate.sh OUTPUT_DIR}")
here=$(cd "$(dirname "$0")" && pwd); repo=$(cd "$here/../.." && pwd)
work=$(mktemp -d); trap 'rm -rf "$work"' EXIT
mkdir -p "$out"
cp -r "$repo"/{globals_hydro,seqmer_hydro,hydroplane} "$work/"
(cd "$work/hydroplane" && "${GO:-go}" build -buildvcs=false -o "$work/hp" .)
python3 "$here/make_inputs.py" "$out/inputs"
ds=109PromarinusGenomes18Nov2023

run() { # case, input files dir, then control overrides (key=value)
  local name=$1 src=$2 d="$work/run/$1"; shift 2
  mkdir -p "$d/hydroplane" "$d/references/$ds"
  cp "$work/hydroplane/mode" "$d/hydroplane/"
  cp "$work/hydroplane/control" "$d/hydroplane/"
  local kv
  for kv in firstseq=no plotxdim=2 plotydim=2 "$@"; do
    sed -i -E "s|^${kv%%=*} *=.*|${kv%%=*} = ${kv#*=}|" "$d/hydroplane/control"
  done
  find "$src" -name '*.fna' | while read -r f; do
    mkdir -p "$d/references/$ds/$(basename "$f" .fna)"; cp "$f" "$d/references/$ds/$(basename "$f" .fna)/"
  done
  (cd "$d/hydroplane" && GOMAXPROCS=4 "$work/hp" >run.log 2>&1)
}
pids=()
run prochlorococcus "$repo/references/$ds" & pids+=($!)
for d in "$out"/inputs/*/; do run "$(basename "$d")" "$d" & pids+=($!); done
run mutated_s20 "$out/inputs/mutated" stormsize=20 goodmin=3 boundary=240 & pids+=($!)
run mutated_k8 "$out/inputs/mutated" klen=8 stormsize=30 goodmin=2 boundary=400 extendtoside=3 & pids+=($!)
for p in "${pids[@]}"; do wait "$p"; done
python3 "$here/collect.py" "$work/run" "$out"
