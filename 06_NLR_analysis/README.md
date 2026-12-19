# NLR Disease Resistance Gene Analysis

Identification and characterisation of nucleotide-binding leucine-rich repeat (NLR) disease resistance genes in *Ensete ventricosum* and *Musa* species genomes.

## Overview

NLR genes are a major class of intracellular immune receptors in plants. This module:

1. Identifies NLR loci directly in genome assemblies using motif-based detection (`NLR-Annotator`).
2. Predicts NLR proteins from gene models using HMM profiles and `DIAMOND` BLASTP.
3. Classifies NLRs into structural subclasses (`CNL`, `TNL`, `RNL`, `NL`, etc.).
4. Compares genomic NLR loci with predicted NLR gene models (`TBLASTN`), evaluates cross-species locus conservation (`BLASTN`), and validates loci without gene-annotation support against NCBI (`BLASTX`/`BLASTN`).
5. Reconstructs an NB-ARC domain phylogeny and generates NLR summary tables and figures.

## Requirements

- `NLR-Annotator` (<https://github.com/steuernb/NLR-Annotator>)
- `MAST` / `FIMO` (MEME Suite)
- `HMMER` >= 3.3.2
- `DIAMOND` >= 2.0.15
- `InterProScan` >= 5.52
- `BLAST+` (`blastn`, `tblastn`, `blastx`, `tblastx`)
- `Clustal Omega` >= 1.2.1
- `trimAl` >= 1.4.1
- `RAxML` >= 8.2.12
- `Python` >= 3.9 (`pip install -r requirements.txt`)

Install conda-managed tools via the root [`environment.yml`](../environment.yml):

```bash
conda env create -f ../environment.yml
conda activate ev_mab_compgeno
```

## Upstream Prediction & Phylogeny Scripts

- [`NLR-annotator.sh`](NLR-annotator.sh) - Predict NLR loci directly from genome assemblies (`ChopSequence`, `NLR-Parser` with `MAST`, and BED/GFF output).
- [`NLR_predicted_prot.sh`](NLR_predicted_prot.sh) - Protein-level NLR prediction (`HMMER` PF00931/NLR domain profiles, `DIAMOND` BLASTP against RefPlantNLR, `InterProScan`, and `MAST`/`FIMO` motif scanning).
- [`annotateClasses.py`](annotateClasses.py) / [`utils/annotateClasses.py`](utils/annotateClasses.py) - Classify predicted NLRs into structural subclasses based on `NLR-Parser` motif composition.
- [`NLR_loci_vs_NLR_genes.sh`](NLR_loci_vs_NLR_genes.sh) and [`alignments/`](alignments/) - `TBLASTN`, `BLASTN`, `MashMap`, `OrthoFinder`, and NCBI `BLASTX`/`BLASTN` alignment scripts.
- [`NLR_predicted_prot_phylogeny.sh`](NLR_predicted_prot_phylogeny.sh) - NB-ARC domain phylogeny (`Clustal Omega`, `trimAl` 90% gap threshold, `RAxML` `PROTGAMMAAUTO` with 1000 bootstraps).

## Comparative NLR Pipeline & Figure Generation

- `pipeline/` - Python modules for self-genome `TBLASTN` gene-overlap filtering (>=25% amino-acid identity, >=100 bp overlap, >=25% locus coverage), cross-species `BLASTN` comparison, and NCBI `BLASTX`/`BLASTN` validation of unsupported loci (`run_pipeline.py`, `config.py`, `gene_overlap_analysis.py`, `cross_species_analysis.py`, `blastx_parser.py`, `ncbi_utils.py`, `plotting.py`).
- `plotting/` - NLR count, method concordance, domain architecture (`NLR_count_plot.py`, `NLR_method_concordance.py`, `NLR_domain_architecture.py`), and chromosome/scaffold ideogram scripts (`ideograms/`).
- `utils/` - Excel workbook generator (`generate_excel_workbook.py`) and standalone FASTA/TSV utilities (`standalone/`).
- `data/` - Bundled `NLR-Annotator` predictions, locus/protein FASTAs, tabular `BLASTN`/`TBLASTN`/`BLASTX` alignments, domain classifications, and cached NCBI protein descriptions.
- `tests/` - Regression test suite (`run_tests.py`).

### Quick Start

```bash
pip install -r requirements.txt

# Run the comparative NLR analysis pipeline offline using bundled alignments and cache
python pipeline/run_pipeline.py --offline

# Run regression tests
python tests/run_tests.py

# Generate NLR figures (Figure 9, Supplementary Figures 5-7)
python plotting/NLR_count_plot.py
python plotting/NLR_method_concordance.py
python plotting/NLR_domain_architecture.py \
    --genomic data/classifications/EV_MAB_NLR_annotator_NLR_class.tsv \
    --protein data/classifications/manually_annotated_NLR_class.txt \
    --output output/figures/Supplementary_Figure_7_NLR_domain_architecture
python plotting/ideograms/musa_chromosome_ideogram.py
python plotting/ideograms/enset_chromosome_ideogram.py
```
