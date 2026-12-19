#!/usr/bin/env bash
# Query unsupported NLR loci against local NCBI NR (BLASTX) and NT (BLASTN) databases.
# Usage: ./run_orphan_ncbi_blastx.sh <query_fasta> <nr_db_prefix> [nt_db_prefix] [output_dir] [threads]

set -euo pipefail

QUERY_FASTA="${1:?Usage: $0 <query_fasta> <nr_db_prefix> [nt_db_prefix] [output_dir] [threads]}"
NR_DB="${2:?Missing local NCBI NR BLAST database prefix}"
NT_DB="${3:-}"
OUT_DIR="${4:-../data/blastx_out}"
THREADS="${5:-8}"

mkdir -p "${OUT_DIR}"

blastx \
    -query "${QUERY_FASTA}" \
    -db "${NR_DB}" \
    -outfmt 7 \
    -max_target_seqs 10 \
    -num_threads "${THREADS}" \
    -out "${OUT_DIR}/combined_blastx.txt"

if [ -n "${NT_DB}" ]; then
    blastn \
        -query "${QUERY_FASTA}" \
        -db "${NT_DB}" \
        -outfmt 7 \
        -max_target_seqs 10 \
        -num_threads "${THREADS}" \
        -out "${OUT_DIR}/combined_blastn.txt"
fi
