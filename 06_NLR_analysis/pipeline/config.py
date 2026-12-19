#!/usr/bin/env python3
"""Configuration settings for the NLR cross-genome analysis pipeline."""

import os
from pathlib import Path

# Package-relative directories (overridable via environment variables)
PACKAGE_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = Path(os.environ.get("NLR_DATA_DIR", PACKAGE_ROOT / "data"))
OUTPUT_DIR = Path(os.environ.get("NLR_OUTPUT_DIR", PACKAGE_ROOT / "output"))

NLR_ANNOTATOR_DIR = DATA_DIR / "nlr_annotator"
NLR_LOCI_FASTA_DIR = DATA_DIR / "nlr_loci_fasta"
BLASTN_LOCI_DIR = DATA_DIR / "blastn_loci"
BLASTN_GENES_DIR = DATA_DIR / "tblastn_genes"
TBLASTN_DIR = BLASTN_GENES_DIR
BLASTX_DIR = DATA_DIR / "blastx_out"
CACHE_DIR = DATA_DIR / "cache"

GENOMES = {
    "EV_mazia": {
        "species_group": "Enset",
        "species_name": "Ensete ventricosum",
        "landrace": "Mazia",
        "fasta_suffix": "EV.mazia.fna",
        "loci_fasta": "EV.mazia.NLR_annotator.fasta",
        "nlr_annotator_file": "EV_mazia_NLR_loci.txt",
        "assembly_type": "draft",
        "tblastn_target": "EV.mazia",
    },
    "EV_bedadeti": {
        "species_group": "Enset",
        "species_name": "Ensete ventricosum",
        "landrace": "Bedadeti",
        "fasta_suffix": "EV.bedadeti.fna",
        "loci_fasta": "EV.bedadeti.NLR_annotator.fasta",
        "nlr_annotator_file": "EV_bedadeti_NLR_loci.txt",
        "assembly_type": "draft",
        "tblastn_target": "EV.bedadeti",
    },
    "MA": {
        "species_group": "Musa",
        "species_name": "Musa acuminata",
        "landrace": None,
        "fasta_suffix": "MA.fna",
        "loci_fasta": "MA.NLR_annotator.fasta",
        "nlr_annotator_file": "MA_NLR_loci.txt",
        "assembly_type": "chromosome",
        "tblastn_target": "MA",
    },
    "MB": {
        "species_group": "Musa",
        "species_name": "Musa balbisiana",
        "landrace": None,
        "fasta_suffix": "MB.fna",
        "loci_fasta": "MB.NLR_annotator.fasta",
        "nlr_annotator_file": "MB_NLR_loci.txt",
        "assembly_type": "chromosome",
        "tblastn_target": "MB",
    },
}

SPECIES_GROUPS = {
    "Enset": ["EV_mazia", "EV_bedadeti"],
    "Musa": ["MA", "MB"],
}

# Alignment and overlap thresholds
BLASTN_MIN_IDENTITY = 80.0
BLASTN_MIN_COVERAGE = 50.0
BLASTN_EVALUE = 1e-10

GENE_OVERLAP_MIN_IDENTITY = 25.0
GENE_OVERLAP_MIN_COVERAGE = 25.0
MIN_OVERLAP_BP = 100

PARALOG_MIN_IDENTITY = 25.0
PARALOG_MIN_COVERAGE = 25.0

BLASTX_MIN_IDENTITY = 30.0
BLASTX_MIN_COVERAGE = 20.0

DR_KEYWORDS = [
    "disease resistance", "resistance protein", "resistance gene",
    "r protein", "r-protein",
    "nbs-lrr", "nb-lrr", "nb-arc", "nlr", "nbarc",
    "nucleotide-binding", "leucine-rich repeat",
    "tir-nbs", "cc-nbs", "rpw8-nbs",
    "rga", "rga1", "rga2", "rga3", "rga4", "rga5",
    "rpp", "rpp1", "rpp4", "rpp5", "rpp8", "rpp13",
    "rps", "rps2", "rps4", "rps5", "rps6",
    "rpm", "rpm1",
    "pik", "pik-1", "pik-2", "pikp", "pikh", "pikm",
    "pita", "pita2", "pi2", "pi9", "pi21", "pi33", "pi54",
    "xa1", "xa21", "xa26",
    "mla", "mla1", "mla6", "mla10", "mla12", "mla13",
    "sr31", "sr33", "sr35", "sr50",
    "lr1", "lr10", "lr21", "lr34",
    "pm3", "pm8",
    "n gene", "rx1", "rx2", "bs2", "bs4",
    "cf-2", "cf-4", "cf-9",
    "pto", "prf",
    "coiled-coil", "cc domain", "tir domain",
    "toll/interleukin", "apaf-1",
    "avirulence", "avr", "effector",
    "hypersensitive", "hr response",
    "pathogen recognition", "pamp", "prr",
    "immune receptor", "plant immunity", "innate immunity",
    "defense response", "defence response",
]

DR_FAMILY_PATTERNS = {
    "RGA": ["rga", "rga1", "rga2", "rga3", "rga4", "rga5"],
    "RPP": ["rpp", "rpp1", "rpp4", "rpp5", "rpp8", "rpp13"],
    "RPS": ["rps2", "rps4", "rps5", "rps6"],
    "RPM": ["rpm1"],
    "Pik": ["pik-", "pik1", "pik2", "pikp", "pikh", "pikm"],
    "Pita": ["pita", "pita2", "pi2", "pi9"],
    "Xa": ["xa1", "xa21", "xa26"],
    "CNL": ["cc-nbs-lrr", "cc-nb-lrr", "cnl"],
    "TNL": ["tir-nbs-lrr", "tir-nb-lrr", "tnl"],
    "RNL": ["rpw8-nbs-lrr", "rpw8-nb-lrr", "rnl"],
    "Mla": ["mla1", "mla6", "mla10", "mla12", "mla13"],
    "Sr": ["sr31", "sr33", "sr35", "sr50"],
    "Lr": ["lr1", "lr10", "lr21", "lr34"],
}

NCBI_EMAIL = os.environ.get("NCBI_EMAIL", "")
NCBI_API_KEY = os.environ.get("NCBI_API_KEY") or None
NCBI_BATCH_SIZE = 100
NCBI_DELAY = 0.4
NCBI_CACHE_FILE = CACHE_DIR / "ncbi_protein_descriptions_cache.json"

OUTPUT_FILES = {
    "master": "NLR_LOCI_master.tsv",
    "no_gene_support": "NLR_loci_no_gene_support.tsv",
    "species_specific": "NLR_loci_species_specific.tsv",
    "singletons": "NLR_loci_singletons.tsv",
    "true_orphan": "NLR_loci_true_orphan.tsv",
    "no_cross_ortholog": "NLR_loci_no_cross_ortholog.tsv",
    "ev_mazia_specific": "NLR_loci_EV_mazia_specific.tsv",
    "ev_bedadeti_specific": "NLR_loci_EV_bedadeti_specific.tsv",
    "ma_specific": "NLR_loci_MA_specific.tsv",
    "mb_specific": "NLR_loci_MB_specific.tsv",
    "loci_vs_loci_self": "NLR_loci_vs_loci_self.tsv",
    "loci_vs_loci_cross": "NLR_loci_vs_loci_cross.tsv",
    "genes_master": "NLR_GENES_master.tsv",
    "genes_no_loci_mapping": "NLR_genes_no_loci_mapping.tsv",
    "genes_species_specific": "NLR_genes_species_specific.tsv",
    "genes_vs_loci_self": "NLR_genes_vs_loci_self.tsv",
    "genes_vs_loci_cross": "NLR_genes_vs_loci_cross.tsv",
    "domain_class_counts": "NLR_domain_class_counts.tsv",
    "domain_class_pivot": "NLR_domain_class_pivot.tsv",
    "domain_class_proportions": "NLR_domain_class_proportions.tsv",
    "domain_comparison": "NLR_domain_comparison_Enset_vs_Musa.tsv",
    "summary_statistics": "NLR_summary_statistics.tsv",
    "within_enset_summary": "NLR_within_Enset_summary.tsv",
    "within_musa_summary": "NLR_within_Musa_summary.tsv",
    "orphan_supplementary": "Supplementary_Table_NLR_orphan_loci.tsv",
    "orphan_supplementary_txt": "Supplementary_Table_NLR_orphan_loci.txt",
    "dr_summary": "Supplementary_Table_DR_summary.tsv",
    "orphan_fasta": "NLR_orphan_loci_for_NCBI_BLASTX.fasta",
    "report": "NLR_analysis_report.md",
    "readme": "README.md",
}

BLASTX_SKIP_FILES = set()

BLASTX_COMBINED_FILES = (
    "combined_blastx.txt",
    "combined_blastn.txt",
)

BLASTX_FILE_PATTERNS = [
    "*.BLASTX.txt",
    "*-Alignment.BLASTX.txt",
    "*-Alignment.txt",
]


def get_cross_species_pairs():
    """Return all ordered cross-species genome pairs."""
    pairs = []
    for g1 in GENOMES:
        for g2 in GENOMES:
            if GENOMES[g1]["species_group"] != GENOMES[g2]["species_group"]:
                pairs.append((g1, g2))
    return pairs


def get_within_group_pairs():
    """Return all ordered within-group genome pairs (symmetric directions)."""
    pairs = []
    for genomes in SPECIES_GROUPS.values():
        for g1 in genomes:
            for g2 in genomes:
                if g1 != g2:
                    pairs.append((g1, g2))
    return pairs


def ensure_output_dirs(output_dir: Path = OUTPUT_DIR):
    """Create output and cache directories if missing."""
    Path(output_dir).mkdir(parents=True, exist_ok=True)
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
