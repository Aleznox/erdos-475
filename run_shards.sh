#!/bin/bash
# Full k=14 coefficient computation, patterns z=13 and z=12.
# Shard = first two assigned values (a,b), a!=b in 1..13: 156 shards/pattern.
# Checkpoint: one output file per shard; existing files are skipped.
cd "$(dirname "$0")"
run_one() {
  z=$1; a=$2; b=$3
  f="shards/z${z}-${a}-${b}.txt"
  [ -s "$f" ] && return 0
  ./coef 14 "$z" "$a" "$b" > "$f.tmp" && mv "$f.tmp" "$f"
}
export -f run_one
for z in 13 12; do
  for a in $(seq 1 13); do
    for b in $(seq 1 13); do
      [ "$a" != "$b" ] && echo "$z $a $b"
    done
  done
done | xargs -P 2 -L 1 bash -c 'run_one "$@"' _
echo "done shards: $(ls shards/*.txt | wc -l) / 312"
