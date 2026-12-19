#!/usr/bin/env bash
# Align NLR-Annotator genomic locus sequences to genome assemblies using MashMap.
# Usage: ./run_nlr_loci_mashmap.sh <genomes_dir> [nlr_loci_fasta_dir] [output_dir] [threads]

set -euo pipefail

GENOMES_DIR="${1:?Usage: $0 <genomes_dir> [nlr_loci_fasta_dir] [output_dir] [threads]}"
LOCI_DIR="${2:-../data/nlr_loci_fasta}"
OUT_DIR="${3:-../output/mashmap_out}"
THREADS="${4:-8}"

mkdir -p "${OUT_DIR}"

for genome_fa in "${GENOMES_DIR}"/*.fna; do
    [ -e "${genome_fa}" ] || continue
    genome_name="$(basename "${genome_fa}")"

    for loci_fa in "${LOCI_DIR}"/*.fasta; do
        [ -e "${loci_fa}" ] || continue
        query_base="$(basename "${loci_fa}")"
        query_base="${query_base%.NLR_annotator.fasta}"
        query_base="${query_base%.NLR-annotator.fasta}"

        mashmap \
            -r "${genome_fa}" \
            -q "${loci_fa}" \
            -s 100 \
            --pi 95 \
            --reportPercentage \
            -t "${THREADS}" \
            -o "${OUT_DIR}/${query_base}_NLRannot_${genome_name}_genome.mashmap.s100.pi95.out"

        mashmap \
            -r "${genome_fa}" \
            -q "${loci_fa}" \
            -s 100 \
            --pi 95 \
            --noSplit \
            --reportPercentage \
            -t "${THREADS}" \
            -o "${OUT_DIR}/${query_base}_NLRAnnot_${genome_name}_genome.mashmap.nosplit.s100.pi95.out"
    done
done
