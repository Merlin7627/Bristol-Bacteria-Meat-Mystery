#!/usr/bin/env bash
set -e

mkdir -p prepared_fasta

for file in sequences_by_outlet/outlet_*/*.fasta; do
    outlet=$(basename "$(dirname "$file")")
    name=$(basename "$file")
    sed "s/^>/>${outlet}_/" "$file" > "prepared_fasta/${outlet}_${name}"
done