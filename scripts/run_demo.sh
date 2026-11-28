#!/usr/bin/env bash
set -euo pipefail
gtdb_root=${1:?Usage: bash scripts/run_demo.sh GTDB_ROOT OUTPUT_ROOT [RANK] [TAXON] [MAX_GENOMES]}
output_root=${2:?Specify output directory}
rank=${3:-family}
taxon=${4:-Enterobacteriaceae}
maximum=${5:-12}
innerstart fetch-demo --out "$output_root/data/demo"
innerstart prepare --gtdb-root "$gtdb_root" --release 232 --rank "$rank" --taxon "$taxon" --max-genomes "$maximum" --download --out "$output_root/data/gtdb"
innerstart analyze --reference "$output_root/data/demo/reference/GCF_000005845.2.gbff" --candidates "$output_root/data/demo/candidates.tsv" --genomes "$output_root/data/gtdb/genomes.tsv" --release 232 --background-genes 30 --threads 4 --out "$output_root/results"
python scripts/validate_results.py "$output_root/results"
