#!/usr/bin/env bash
# Map NLR-Annotator genomic locus sequences against genome assemblies using BLASTN.
# Usage: ./run_nlr_loci_blastn.sh <genomes_dir> [nlr_loci_fasta_dir] [output_dir] [threads]

set -euo pipefail

GENOMES_DIR="${1:?Usage: $0 <genomes_dir> [nlr_loci_fasta_dir] [output_dir] [threads]}"
LOCI_DIR="${2:-../data/nlr_loci_fasta}"
OUT_DIR="${3:-../data/blastn_loci}"
THREADS="${4:-8}"

mkdir -p "${OUT_DIR}"

for genome_fa in "${GENOMES_DIR}"/*.fna; do
    [ -e "${genome_fa}" ] || continue
    genome_name="$(basename "${genome_fa}")"

    if [ ! -f "${genome_fa}.nhr" ] && [ ! -f "${genome_fa}.00.nhr" ]; then
        makeblastdb -in "${genome_fa}" -dbtype nucl
    fi

    for loci_fa in "${LOCI_DIR}"/*.fasta; do
        [ -e "${loci_fa}" ] || continue
        query_base="$(basename "${loci_fa}")"
        query_base="${query_base%.NLR_annotator.fasta}"
        query_base="${query_base%.NLR-annotator.fasta}"
        query_id="${query_base/./_}"

        out_tsv="${OUT_DIR}/${query_id}.${genome_name}.e5.blastn.out"
        blastn \
            -db "${genome_fa}" \
            -query "${loci_fa}" \
            -evalue 1e-10 \
            -outfmt 6 \
            -max_hsps 1 \
            -num_threads "${THREADS}" \
            -out "${out_tsv}"

        awk 'BEGIN{OFS="\t"} {if ($9 > $10) print $2, $10, $9, $3; else print $2, $9, $10, $3}' \
            "${out_tsv}" | bedtools sort -i - | bedtools merge -i - \
            > "${OUT_DIR}/${query_id}.${genome_name}.blastn.sorted.merged.bed"
    done
done
