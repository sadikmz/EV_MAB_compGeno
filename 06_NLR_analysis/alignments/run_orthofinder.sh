#!/usr/bin/env bash
# Cluster predicted NLR protein sequences into orthogroups with OrthoFinder.
# Usage: ./run_orthofinder.sh [proteins_dir] [threads]

set -euo pipefail

PROTEINS_DIR="${1:-../data/nlr_proteins_fasta}"
THREADS="${2:-8}"

orthofinder -f "${PROTEINS_DIR}" -a "${THREADS}"
