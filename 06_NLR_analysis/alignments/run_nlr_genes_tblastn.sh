#!/usr/bin/env bash
# Map predicted NLR protein sequences against genome assemblies using TBLASTN.
# Usage: ./run_nlr_genes_tblastn.sh <genomes_dir> [nlr_proteins_dir] [output_dir] [threads]

set -euo pipefail

GENOMES_DIR="${1:?Usage: $0 <genomes_dir> [nlr_proteins_dir] [output_dir] [threads]}"
PROTEINS_DIR="${2:-../data/nlr_proteins_fasta}"
OUT_DIR="${3:-../data/tblastn_genes}"
THREADS="${4:-8}"

mkdir -p "${OUT_DIR}"

for genome_fa in "${GENOMES_DIR}"/*.fna; do
    [ -e "${genome_fa}" ] || continue
    genome_name="$(basename "${genome_fa}")"

    if [ ! -f "${genome_fa}.nhr" ] && [ ! -f "${genome_fa}.00.nhr" ]; then
        makeblastdb -in "${genome_fa}" -dbtype nucl
    fi

    for prot_fa in "${PROTEINS_DIR}"/*.faa "${PROTEINS_DIR}"/*.fasta; do
        [ -e "${prot_fa}" ] || continue
        query_base="$(basename "${prot_fa}")"
        query_base="${query_base%%.NLR_proteins*}"
        query_base="${query_base%%.ANN*}"
        query_id="${query_base/./_}"

        out_tsv="${OUT_DIR}/${query_id}.${genome_name}.e5.tblastn.out"
        tblastn \
            -db "${genome_fa}" \
            -query "${prot_fa}" \
            -evalue 1e-10 \
            -outfmt 6 \
            -max_hsps 1 \
            -num_threads "${THREADS}" \
            -out "${out_tsv}"

        awk 'BEGIN{OFS="\t"} {if ($9 > $10) print $2, $10, $9, $3; else print $2, $9, $10, $3}' \
            "${out_tsv}" | bedtools sort -i - | bedtools merge -i - \
            > "${OUT_DIR}/${query_id}.${genome_name}.tblastn.sorted.merged.bed"
    done
done
