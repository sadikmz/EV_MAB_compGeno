#!/usr/bin/env python3
"""
NLR Cross-Genome Analysis Pipeline

This script orchestrates the complete NLR analysis workflow:
1. Parse NLR-Annotator output files
2. Analyze cross-species and within-group BLASTN hits
3. Parse NCBI BLASTX results for orphan loci
4. Prioritize disease resistance genes
5. Generate output files and reports

Usage:
    python run_pipeline.py [--step STEP] [--output-dir DIR]

"""

import argparse
import sys
from pathlib import Path
from typing import List, Dict, Optional
from datetime import datetime
import pandas as pd

# Add parent directory to path for imports
sys.path.insert(0, str(Path(__file__).parent))
sys.path.insert(0, str(Path(__file__).parent.parent / "utils"))

import re
from collections import defaultdict
import config
from config import (
    GENOMES, OUTPUT_DIR, NLR_ANNOTATOR_DIR, NLR_LOCI_FASTA_DIR,
    TBLASTN_DIR, OUTPUT_FILES, ensure_output_dirs,
)
from ncbi_utils import NCBIProteinCache, fetch_protein_descriptions
from blastx_parser import (
    parse_all_blastx_files, select_best_hits,
    get_all_accessions, summarize_dr_results
)
from cross_species_analysis import (
    NLRLocus, analyze_cross_species_hits,
    analyze_within_group_hits, analyze_same_genome_hits,
    classify_loci, get_species_specific_loci, get_orphan_loci
)
from gene_overlap_analysis import analyze_gene_loci_overlap
from annotateClasses import motifs_d, class_dict


def parse_nlr_annotator_file(filepath: Path, genome: str) -> List[NLRLocus]:
    """
    Parse NLR-Annotator output file.

    Args:
        filepath: Path to NLR-Annotator output
        genome: Genome identifier

    Returns:
        List of NLRLocus objects
    """
    loci = []

    if not filepath.exists():
        print(f"Warning: NLR-Annotator file not found: {filepath}")
        return loci

    with open(filepath, 'r') as f:
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            fields = line.strip().split('\t')
            if len(fields) < 7 or not (fields[3].isdigit() and fields[4].isdigit()):
                continue

            scaffold = fields[0]
            locus_name = fields[1]
            status = fields[2]
            start = int(fields[3])
            end = int(fields[4])
            strand = fields[5]
            motifs = fields[6] if len(fields) > 6 else ""

            # Determine NLR class from motifs
            nlr_class = determine_nlr_class(motifs, status)

            # Create locus ID
            locus_id = f"{scaffold}:{start}-{end}"

            locus = NLRLocus(
                locus_id=locus_id,
                genome=genome,
                scaffold=scaffold,
                start=start,
                end=end,
                length=end - start,
                status=status,
                nlr_class=nlr_class,
                motifs=motifs
            )
            loci.append(locus)

    return loci


def determine_nlr_class(motifs: str, status: str) -> str:
    """
    Determine NLR class from motif string using the correct motif-to-domain mapping.

    Uses the motifs_d and class_dict from annotateClasses.py which implements
    the classification from Steuernagel et al. (BMC Genomics 2012).

    Args:
        motifs: Comma-separated motif numbers
        status: NLR-Annotator status

    Returns:
        NLR class abbreviation (CNL, TNL, NL, TN, CN, N, etc.)
    """
    motif_list = [int(m) for m in motifs.split(',') if m.strip().isdigit()]

    if not motif_list:
        return "Other"

    # Convert motif numbers to domain types using correct mapping
    this_domains = set()
    for m in motif_list:
        if m in motifs_d:
            this_domains.add(motifs_d[m])

    this_domains = frozenset(this_domains)

    # Look up NLR class from the class dictionary
    if this_domains in class_dict:
        return class_dict[this_domains]
    else:
        return "Other"


def load_all_nlr_loci() -> List[NLRLocus]:
    """
    Load NLR loci from all genomes.

    Returns:
        Combined list of all NLR loci (with redundant loci marked)
    """
    print("\n" + "=" * 70)
    print("STEP 1: Loading NLR-Annotator predictions")
    print("=" * 70)

    all_loci = []
    seen_locus_ids = set()

    for genome, gcfg in GENOMES.items():
        nlr_file = config.NLR_ANNOTATOR_DIR / gcfg['nlr_annotator_file']
        print(f"\nLoading {genome}...")

        loci = parse_nlr_annotator_file(nlr_file, genome)

        # Track duplicates - mark second occurrence as redundant
        genome_loci = []
        redundant_count = 0
        for locus in loci:
            if locus.locus_id not in seen_locus_ids:
                seen_locus_ids.add(locus.locus_id)
                genome_loci.append(locus)
            else:
                # Mark as redundant (duplicate locus_id)
                locus.redundant_NLR_loci_prediction = True
                genome_loci.append(locus)
                redundant_count += 1

        if redundant_count > 0:
            print(f"  Found {len(loci)} NLR loci ({redundant_count} marked as redundant)")
        else:
            print(f"  Found {len(loci)} NLR loci")

        # Summary by class (exclude redundant)
        class_counts = {}
        for locus in genome_loci:
            if not locus.redundant_NLR_loci_prediction:
                class_counts[locus.nlr_class] = class_counts.get(locus.nlr_class, 0) + 1
        for cls, count in sorted(class_counts.items()):
            print(f"    {cls}: {count}")

        all_loci.extend(genome_loci)

    unique_count = sum(1 for l in all_loci if not l.redundant_NLR_loci_prediction)
    redundant_total = sum(1 for l in all_loci if l.redundant_NLR_loci_prediction)
    print(f"\nTotal NLR loci: {len(all_loci)} ({unique_count} unique, {redundant_total} redundant)")
    return all_loci


def run_cross_genome_analysis(loci: List[NLRLocus]) -> List[NLRLocus]:
    """
    Run cross-genome BLASTN analysis.

    Args:
        loci: List of NLRLocus objects

    Returns:
        Updated loci with cross-genome results
    """
    print("\n" + "=" * 70)
    print("STEP 2: Cross-genome BLASTN analysis")
    print("=" * 70)

    loci = analyze_cross_species_hits(loci, blastn_dir=config.BLASTN_LOCI_DIR)
    loci = analyze_within_group_hits(loci, blastn_dir=config.BLASTN_LOCI_DIR)
    loci = analyze_same_genome_hits(loci, blastn_dir=config.BLASTN_LOCI_DIR)
    return loci


def run_gene_overlap_analysis(loci: List[NLRLocus]) -> List[NLRLocus]:
    """
    Run gene-to-loci overlap analysis using TBLASTN results.

    Args:
        loci: List of NLRLocus objects

    Returns:
        Updated loci with gene overlap information
    """
    print("\n" + "=" * 70)
    print("STEP 2b: Gene-to-loci overlap analysis (TBLASTN)")
    print("=" * 70)

    # Convert loci to DataFrame for analysis
    loci_data = []
    for locus in loci:
        loci_data.append({
            'genome': locus.genome,
            'locus_id': locus.locus_id,
            'scaffold': locus.scaffold,
            'start': locus.start,
            'end': locus.end,
            'length': locus.length
        })

    loci_df = pd.DataFrame(loci_data)

    # Run gene overlap analysis
    result_df = analyze_gene_loci_overlap(loci_df, config.TBLASTN_DIR, GENOMES)

    # Update loci with gene overlap results
    # Use drop_duplicates to handle any duplicate locus_ids (shouldn't happen, but safe)
    gene_overlap_map = result_df.drop_duplicates('locus_id').set_index('locus_id')[
        ['has_gene_overlap', 'gene_overlap_count', 'gene_overlap_ids',
         'gene_overlap_max_identity', 'gene_overlap_best_gene']
    ].to_dict('index')

    for locus in loci:
        if locus.locus_id in gene_overlap_map:
            overlap_data = gene_overlap_map[locus.locus_id]
            locus.has_gene_overlap = overlap_data['has_gene_overlap']
            locus.gene_overlap_count = int(overlap_data['gene_overlap_count'])
            locus.gene_overlap_ids = overlap_data['gene_overlap_ids'].split(';') if overlap_data['gene_overlap_ids'] else []
            locus.gene_overlap_max_identity = float(overlap_data['gene_overlap_max_identity'])
            locus.gene_overlap_best_gene = overlap_data['gene_overlap_best_gene']

    # Summary
    with_gene = sum(1 for l in loci if l.has_gene_overlap)
    print(f"\nGene overlap summary:")
    print(f"  With gene overlap: {with_gene} ({100*with_gene/len(loci):.1f}%)")
    print(f"  Without gene overlap: {len(loci) - with_gene}")

    return loci


def run_blastx_analysis(loci: List[NLRLocus], offline: bool = False) -> List[NLRLocus]:
    """
    Run NCBI BLASTX analysis for orphan loci.

    Args:
        loci: List of NLRLocus objects

    Returns:
        Updated loci with BLASTX results
    """
    print("\n" + "=" * 70)
    print("STEP 3: NCBI BLASTX analysis for orphan loci")
    print("=" * 70)

    # Get orphan loci (no gene annotation)
    orphan_loci = get_orphan_loci(loci)
    print(f"\nOrphan loci to analyze: {len(orphan_loci)}")

    if not orphan_loci:
        print("No orphan loci found, skipping BLASTX analysis")
        return loci

    # Parse BLAST results (returns separate dicts for BLASTX and BLASTN)
    blastx_results, blastn_results = parse_all_blastx_files(config.BLASTX_DIR)

    if not blastx_results and not blastn_results:
        print("No BLAST results found")
        return loci

    # Load/fetch protein descriptions for BLASTX results
    cache = NCBIProteinCache(config.NCBI_CACHE_FILE)
    all_accessions = get_all_accessions(blastx_results)
    print(f"\nUnique protein accessions: {len(all_accessions)}")

    fetch_protein_descriptions(list(all_accessions), cache, offline=offline)

    # Select best hits for BLASTX (prioritizing DR genes)
    blastx_results = select_best_hits(blastx_results, cache)

    # Select best hits for BLASTN (no DR prioritization since they're nucleotide)
    blastn_results = select_best_hits(blastn_results, cache)

    # Summarize DR results (mainly from BLASTX)
    summary = summarize_dr_results(blastx_results, cache)
    print(f"\nDR classification summary:")
    print(f"  With DR hit: {summary['with_dr_hit']}")
    print(f"  Without DR hit: {summary['without_dr_hit']}")
    print(f"\nDR families:")
    for family, count in sorted(summary['dr_families'].items(), key=lambda x: -x[1]):
        print(f"    {family}: {count}")

    loci_by_id = defaultdict(list)
    for locus in loci:
        loci_by_id[locus.locus_id].append(locus)

    coord_re = re.compile(r'([A-Za-z0-9_.]+:\d+-\d+)')

    def process_blast_results(results: dict, blast_type: str):
        """Helper to process BLASTX or BLASTN results."""
        from ncbi_utils import is_disease_resistance, get_dr_gene_family

        for locus_id, result in results.items():
            matched_loci = loci_by_id.get(locus_id)
            if not matched_loci:
                m = coord_re.search(locus_id)
                if m:
                    matched_loci = loci_by_id.get(m.group(1))

            if not matched_loci or not result.best_hit:
                continue

            for matched_locus in matched_loci:
                hit = result.best_hit
                description = cache.get(hit.accession) or ""

                # Set combined hit flag
                matched_locus.ncbi_blast_hit = True
                matched_locus.ncbi_hit_count += len(result.hits)

                # Populate BLASTX or BLASTN specific fields
                if blast_type == "blastx":
                    matched_locus.ncbi_blastx_hit = True
                    matched_locus.ncbi_blastx_top_hit = hit.accession
                    matched_locus.ncbi_blastx_top_pident = hit.pident
                    matched_locus.ncbi_blastx_top_evalue = hit.evalue
                    matched_locus.ncbi_blastx_top_bitscore = hit.bitscore
                    matched_locus.ncbi_blastx_top_description = description

                    # Check DR for BLASTX protein results
                    if is_disease_resistance(description):
                        matched_locus.is_disease_resistance = True
                        matched_locus.dr_gene_family = get_dr_gene_family(description)

                    if result.is_dr_prioritized:
                        matched_locus.ncbi_selection_reason = "DR-prioritized"
                    else:
                        matched_locus.ncbi_selection_reason = "Best blastx score"
                else:  # blastn
                    matched_locus.ncbi_blastn_hit = True
                    matched_locus.ncbi_blastn_top_hit = hit.accession
                    matched_locus.ncbi_blastn_top_pident = hit.pident
                    matched_locus.ncbi_blastn_top_evalue = hit.evalue
                    matched_locus.ncbi_blastn_top_bitscore = hit.bitscore
                    matched_locus.ncbi_blastn_top_description = description

    # Process BLASTX results first (for DR classification)
    process_blast_results(blastx_results, "blastx")

    # Process BLASTN results
    process_blast_results(blastn_results, "blastn")

    return loci


def generate_output_files(loci: List[NLRLocus], output_dir: Path = OUTPUT_DIR):
    """
    Generate all output TSV files.

    Args:
        loci: List of NLRLocus objects
        output_dir: Output directory
    """
    print("\n" + "=" * 70)
    print("STEP 4: Generating output files")
    print("=" * 70)

    ensure_output_dirs(output_dir)

    # Convert to DataFrame
    records = []
    for locus in loci:
        record = {
            'genome': locus.genome,
            'locus_id': locus.locus_id,
            'scaffold': locus.scaffold,
            'start': locus.start,
            'end': locus.end,
            'length': locus.length,
            'status': locus.status,
            'nlr_class': locus.nlr_class,
            'motifs': locus.motifs,
            # TBLASTN gene overlap columns
            'has_gene_overlap': locus.has_gene_overlap,
            'gene_overlap_count': locus.gene_overlap_count,
            'gene_overlap_ids': ';'.join(locus.gene_overlap_ids) if locus.gene_overlap_ids else '',
            'gene_overlap_max_identity': locus.gene_overlap_max_identity,
            'gene_overlap_best_gene': locus.gene_overlap_best_gene,
            # BLASTN cross-genome columns
            'has_within_group_hit': locus.has_within_group_hit,
            'within_group_genomes': ';'.join(locus.within_group_genomes),
            'within_group_loci': ';'.join(locus.within_group_loci[:10]) if locus.within_group_loci else '',
            'has_cross_species_hit': locus.has_cross_species_hit,
            'cross_species_genomes': ';'.join(locus.cross_species_genomes),
            'cross_species_max_identity': locus.cross_species_max_identity,
            'cross_species_loci': ';'.join(locus.cross_species_loci[:10]) if locus.cross_species_loci else '',
            # Non-NLR hits
            'has_cross_species_non_nlr_hit': locus.has_cross_species_non_nlr_hit,
            'non_nlr_hit_count': locus.non_nlr_hit_count,
            'non_nlr_hit_regions': ';'.join(locus.non_nlr_hit_regions[:5]),
            # Same-genome paralog analysis
            'has_same_genome_multi_nlr_hits': locus.has_same_genome_multi_nlr_hits,
            'same_genome_nlr_hit_count': len(set(locus.same_genome_nlr_hit_loci)),
            'same_genome_nlr_hit_loci': ';'.join(set(locus.same_genome_nlr_hit_loci))[:200] if locus.same_genome_nlr_hit_loci else '',
            'same_genome_nlr_max_identity': locus.same_genome_nlr_max_identity,
            # Classification
            'is_singleton': locus.is_singleton,
            'is_species_specific': locus.is_species_specific,
            'is_orphan': locus.is_orphan,
            'classification': locus.classification,
            # Redundancy tracking
            'redundant_NLR_loci_prediction': locus.redundant_NLR_loci_prediction,
            # NCBI BLAST combined columns
            'ncbi_blast_hit': locus.ncbi_blast_hit,
            'ncbi_hit_count': locus.ncbi_hit_count,
            # NCBI BLASTX columns (protein database)
            'ncbi_blastx_hit': locus.ncbi_blastx_hit,
            'ncbi_blastx_top_hit': locus.ncbi_blastx_top_hit,
            'ncbi_blastx_top_pident': locus.ncbi_blastx_top_pident,
            'ncbi_blastx_top_evalue': locus.ncbi_blastx_top_evalue,
            'ncbi_blastx_top_bitscore': locus.ncbi_blastx_top_bitscore,
            'ncbi_blastx_top_description': locus.ncbi_blastx_top_description,
            # NCBI BLASTN columns (nucleotide database)
            'ncbi_blastn_hit': locus.ncbi_blastn_hit,
            'ncbi_blastn_top_hit': locus.ncbi_blastn_top_hit,
            'ncbi_blastn_top_pident': locus.ncbi_blastn_top_pident,
            'ncbi_blastn_top_evalue': locus.ncbi_blastn_top_evalue,
            'ncbi_blastn_top_bitscore': locus.ncbi_blastn_top_bitscore,
            'ncbi_blastn_top_description': locus.ncbi_blastn_top_description,
            # Disease resistance classification
            'is_disease_resistance': locus.is_disease_resistance,
            'dr_gene_family': locus.dr_gene_family,
            'ncbi_selection_reason': locus.ncbi_selection_reason,
        }
        records.append(record)

    df = pd.DataFrame(records)

    # Save master file
    master_file = output_dir / OUTPUT_FILES['master']
    df.to_csv(master_file, sep='\t', index=False)
    print(f"\nSaved: {master_file.name} ({len(df)} loci)")

    # Save filtered files
    # Species-specific
    species_specific = df[df['is_species_specific']]
    species_specific.to_csv(output_dir / OUTPUT_FILES['species_specific'], sep='\t', index=False)
    print(f"Saved: {OUTPUT_FILES['species_specific']} ({len(species_specific)} loci)")

    # No gene support (orphan)
    no_gene = df[~df['has_gene_overlap']]
    no_gene.to_csv(output_dir / OUTPUT_FILES['no_gene_support'], sep='\t', index=False)
    print(f"Saved: {OUTPUT_FILES['no_gene_support']} ({len(no_gene)} loci)")

    # Singletons
    singletons = df[df['is_singleton']]
    singletons.to_csv(output_dir / OUTPUT_FILES['singletons'], sep='\t', index=False)
    print(f"Saved: {OUTPUT_FILES['singletons']} ({len(singletons)} loci)")

    # Genome-specific files
    for genome in GENOMES:
        genome_specific = df[(df['genome'] == genome) & (df['is_species_specific'])]
        key = f"{genome.lower()}_specific"
        if key in OUTPUT_FILES:
            genome_specific.to_csv(output_dir / OUTPUT_FILES[key], sep='\t', index=False)
            print(f"Saved: {OUTPUT_FILES[key]} ({len(genome_specific)} loci)")

    # No cross ortholog (species-specific without cross-species NLR hits)
    no_cross = df[~df['has_cross_species_hit']]
    no_cross.to_csv(output_dir / OUTPUT_FILES['no_cross_ortholog'], sep='\t', index=False)
    print(f"Saved: {OUTPUT_FILES['no_cross_ortholog']} ({len(no_cross)} loci)")

    # True orphan (no gene overlap AND no cross-species hits)
    true_orphan = df[(~df['has_gene_overlap']) & (~df['has_cross_species_hit'])]
    true_orphan.to_csv(output_dir / OUTPUT_FILES['true_orphan'], sep='\t', index=False)
    print(f"Saved: {OUTPUT_FILES['true_orphan']} ({len(true_orphan)} loci)")

    # Generate additional summary files
    generate_summary_tables(df, output_dir)
    generate_domain_tables(df, output_dir)
    generate_supplementary_tables(df, output_dir)

    # Generate loci mapping files
    generate_loci_mapping_files(loci, output_dir)

    # Generate genes analysis files
    generate_genes_files(output_dir)

    # Generate orphan loci FASTA
    generate_orphan_fasta(loci, output_dir)

    # Generate analysis report
    generate_analysis_report(loci, output_dir)


def generate_summary_tables(df: pd.DataFrame, output_dir: Path):
    """Generate summary statistics tables."""
    # Summary statistics by genome
    summary_data = []
    for genome in GENOMES:
        genome_df = df[df['genome'] == genome]
        summary_data.append({
            'genome': genome,
            'total_loci': len(genome_df),
            'complete': len(genome_df[genome_df['status'] == 'complete']),
            'partial': len(genome_df[genome_df['status'] == 'partial']),
            'pseudogene': len(genome_df[genome_df['status'] == 'pseudogene']),
            'species_specific': len(genome_df[genome_df['is_species_specific']]),
            'with_cross_species_hits': len(genome_df[genome_df['has_cross_species_hit']]),
            'singletons': len(genome_df[genome_df['is_singleton']])
        })
    summary_df = pd.DataFrame(summary_data)
    summary_df.to_csv(output_dir / OUTPUT_FILES['summary_statistics'], sep='\t', index=False)
    print(f"Saved: {OUTPUT_FILES['summary_statistics']}")

    # Within Enset summary
    enset_genomes = ['EV_mazia', 'EV_bedadeti']
    enset_data = []
    for genome in enset_genomes:
        genome_df = df[df['genome'] == genome]
        other_genome = [g for g in enset_genomes if g != genome][0]
        with_other = len(genome_df[genome_df['within_group_genomes'].str.contains(other_genome, na=False)])
        enset_data.append({
            'genome': genome,
            'total': len(genome_df),
            f'with_{other_genome}': with_other,
            'specific': len(genome_df) - with_other
        })
    enset_df = pd.DataFrame(enset_data)
    enset_df.to_csv(output_dir / OUTPUT_FILES['within_enset_summary'], sep='\t', index=False)
    print(f"Saved: {OUTPUT_FILES['within_enset_summary']}")

    # Within Musa summary
    musa_genomes = ['MA', 'MB']
    musa_data = []
    for genome in musa_genomes:
        genome_df = df[df['genome'] == genome]
        other_genome = [g for g in musa_genomes if g != genome][0]
        with_other = len(genome_df[genome_df['within_group_genomes'].str.contains(other_genome, na=False)])
        musa_data.append({
            'genome': genome,
            'total': len(genome_df),
            f'with_{other_genome}': with_other,
            'specific': len(genome_df) - with_other
        })
    musa_df = pd.DataFrame(musa_data)
    musa_df.to_csv(output_dir / OUTPUT_FILES['within_musa_summary'], sep='\t', index=False)
    print(f"Saved: {OUTPUT_FILES['within_musa_summary']}")


def generate_domain_tables(df: pd.DataFrame, output_dir: Path):
    """Generate NLR domain/class analysis tables."""
    # Domain class counts
    counts = df.groupby(['genome', 'nlr_class']).size().reset_index(name='count')
    counts.to_csv(output_dir / OUTPUT_FILES['domain_class_counts'], sep='\t', index=False)
    print(f"Saved: {OUTPUT_FILES['domain_class_counts']}")

    # Domain class pivot
    pivot = df.pivot_table(index='nlr_class', columns='genome', aggfunc='size', fill_value=0)
    pivot['Total'] = pivot.sum(axis=1)
    pivot = pivot.reset_index()
    pivot.to_csv(output_dir / OUTPUT_FILES['domain_class_pivot'], sep='\t', index=False)
    print(f"Saved: {OUTPUT_FILES['domain_class_pivot']}")

    # Domain class proportions
    proportions_data = []
    for genome in GENOMES:
        genome_df = df[df['genome'] == genome]
        total = len(genome_df)
        for nlr_class in df['nlr_class'].unique():
            count = len(genome_df[genome_df['nlr_class'] == nlr_class])
            proportions_data.append({
                'genome': genome,
                'nlr_class': nlr_class,
                'count': count,
                'proportion': count / total * 100 if total > 0 else 0
            })
    proportions_df = pd.DataFrame(proportions_data)
    proportions_df = proportions_df[proportions_df['count'] > 0]
    proportions_df.to_csv(output_dir / OUTPUT_FILES['domain_class_proportions'], sep='\t', index=False)
    print(f"Saved: {OUTPUT_FILES['domain_class_proportions']}")

    # Enset vs Musa comparison
    comparison_data = []
    enset_df = df[df['genome'].isin(['EV_mazia', 'EV_bedadeti'])]
    musa_df = df[df['genome'].isin(['MA', 'MB'])]
    for nlr_class in df['nlr_class'].unique():
        enset_count = len(enset_df[enset_df['nlr_class'] == nlr_class])
        musa_count = len(musa_df[musa_df['nlr_class'] == nlr_class])
        comparison_data.append({
            'nlr_class': nlr_class,
            'Enset_count': enset_count,
            'Enset_proportion': enset_count / len(enset_df) * 100 if len(enset_df) > 0 else 0,
            'Musa_count': musa_count,
            'Musa_proportion': musa_count / len(musa_df) * 100 if len(musa_df) > 0 else 0
        })
    comparison_df = pd.DataFrame(comparison_data)
    comparison_df = comparison_df[(comparison_df['Enset_count'] > 0) | (comparison_df['Musa_count'] > 0)]
    comparison_df.to_csv(output_dir / OUTPUT_FILES['domain_comparison'], sep='\t', index=False)
    print(f"Saved: {OUTPUT_FILES['domain_comparison']}")


def generate_supplementary_tables(df: pd.DataFrame, output_dir: Path):
    """Generate supplementary tables."""
    # Orphan loci supplementary table
    orphan_df = df[~df['has_gene_overlap']]
    orphan_cols = ['genome', 'locus_id', 'scaffold', 'start', 'end', 'length', 'nlr_class',
                   'has_cross_species_hit', 'ncbi_blast_hit',
                   'ncbi_blastx_hit', 'ncbi_blastx_top_hit', 'ncbi_blastx_top_description',
                   'ncbi_blastn_hit', 'ncbi_blastn_top_hit', 'ncbi_blastn_top_description',
                   'is_disease_resistance', 'dr_gene_family']
    orphan_out = orphan_df[[c for c in orphan_cols if c in orphan_df.columns]]
    orphan_out.to_csv(output_dir / OUTPUT_FILES['orphan_supplementary'], sep='\t', index=False)
    print(f"Saved: {OUTPUT_FILES['orphan_supplementary']} ({len(orphan_out)} loci)")

    # Also save as text file
    orphan_out.to_csv(output_dir / OUTPUT_FILES['orphan_supplementary_txt'], sep='\t', index=False)
    print(f"Saved: {OUTPUT_FILES['orphan_supplementary_txt']} ({len(orphan_out)} loci)")

    # DR summary table
    dr_df = df[df['is_disease_resistance'] == True]
    if len(dr_df) > 0:
        dr_summary = dr_df.groupby('dr_gene_family').agg({
            'locus_id': 'count',
            'genome': lambda x: ';'.join(x.unique())
        }).reset_index()
        dr_summary.columns = ['dr_gene_family', 'count', 'genomes']
        dr_summary = dr_summary.sort_values('count', ascending=False)
    else:
        dr_summary = pd.DataFrame(columns=['dr_gene_family', 'count', 'genomes'])
    dr_summary.to_csv(output_dir / OUTPUT_FILES['dr_summary'], sep='\t', index=False)
    print(f"Saved: {OUTPUT_FILES['dr_summary']}")


def generate_loci_mapping_files(loci: List[NLRLocus], output_dir: Path):
    """Generate loci_vs_loci mapping files from raw BLASTN output."""
    from config import SPECIES_GROUPS
    BLASTN_LOCI_DIR = config.BLASTN_LOCI_DIR
    from cross_species_analysis import parse_blastn_file

    # Self loci vs loci (within genome)
    self_records = []
    for genome, gconfig in GENOMES.items():
        fasta_suffix = gconfig.get('fasta_suffix', f"{genome}.fna")
        # File pattern: {genome}.{fasta_suffix}.e5.blastn.out
        blastn_file = BLASTN_LOCI_DIR / f"{genome}.{fasta_suffix}.e5.blastn.out"

        if blastn_file.exists():
            hits = parse_blastn_file(blastn_file, min_identity=0)  # Get all hits
            for hit in hits:
                self_records.append({
                    'qseqid': hit.query,
                    'sseqid': hit.subject,
                    'pident': hit.pident,
                    'length': hit.length,
                    'mismatch': 0,  # Not in our data
                    'gapopen': 0,
                    'qstart': hit.qstart,
                    'qend': hit.qend,
                    'sstart': hit.sstart,
                    'send': hit.send,
                    'evalue': hit.evalue,
                    'bitscore': hit.bitscore,
                    'genome': genome
                })

    if self_records:
        self_df = pd.DataFrame(self_records)
        self_df.to_csv(output_dir / OUTPUT_FILES['loci_vs_loci_self'], sep='\t', index=False)
        print(f"Saved: {OUTPUT_FILES['loci_vs_loci_self']} ({len(self_df)} hits)")

    # Cross loci vs loci (between species groups)
    cross_records = []
    enset = SPECIES_GROUPS.get('Enset', [])
    musa = SPECIES_GROUPS.get('Musa', [])

    for query_genome in enset + musa:
        query_group = 'Enset' if query_genome in enset else 'Musa'
        target_genomes = musa if query_group == 'Enset' else enset

        for target_genome in target_genomes:
            tgt_config = GENOMES.get(target_genome, {})
            tgt_suffix = tgt_config.get('fasta_suffix', f"{target_genome}.fna")
            # File pattern: {query_genome}.{target_fasta_suffix}.e5.blastn.out
            blastn_file = BLASTN_LOCI_DIR / f"{query_genome}.{tgt_suffix}.e5.blastn.out"

            if blastn_file.exists():
                hits = parse_blastn_file(blastn_file, min_identity=0)
                for hit in hits:
                    cross_records.append({
                        'qseqid': hit.query,
                        'sseqid': hit.subject,
                        'pident': hit.pident,
                        'length': hit.length,
                        'mismatch': 0,
                        'gapopen': 0,
                        'qstart': hit.qstart,
                        'qend': hit.qend,
                        'sstart': hit.sstart,
                        'send': hit.send,
                        'evalue': hit.evalue,
                        'bitscore': hit.bitscore,
                        'query_genome': query_genome,
                        'target_genome': target_genome
                    })

    if cross_records:
        cross_df = pd.DataFrame(cross_records)
        cross_df.to_csv(output_dir / OUTPUT_FILES['loci_vs_loci_cross'], sep='\t', index=False)
        print(f"Saved: {OUTPUT_FILES['loci_vs_loci_cross']} ({len(cross_df)} hits)")


def generate_genes_files(output_dir: Path):
    """Generate NLR genes analysis files from TBLASTN results."""
    from config import SPECIES_GROUPS
    TBLASTN_DIR = config.TBLASTN_DIR

    genes_data = {}  # gene_id -> gene info
    genes_vs_loci_self = []
    genes_vs_loci_cross = []

    # Parse TBLASTN files for each genome
    for genome, gconfig in GENOMES.items():
        species_group = gconfig['species_group']

        # Process ALL target genomes to discover genes
        for target_genome, tgt_config in GENOMES.items():
            tgt_suffix = tgt_config.get('fasta_suffix', f"{target_genome}.fna")
            tblastn_file = TBLASTN_DIR / f"{genome}.{tgt_suffix}.e5.tblastn.out"

            if not tblastn_file.exists():
                continue

            is_self = (genome == target_genome)
            is_within_group = (gconfig['species_group'] == tgt_config['species_group'])
            is_cross_species = not is_within_group

            with open(tblastn_file) as f:
                for line in f:
                    if line.startswith('#') or not line.strip():
                        continue
                    fields = line.strip().split('\t')
                    if len(fields) < 12:
                        continue

                    gene_id = fields[0]
                    target = fields[1]
                    pident = float(fields[2])

                    # Initialize gene if not seen
                    if gene_id not in genes_data:
                        plen = 0
                        if ':' in gene_id and '-' in gene_id.split(':')[-1]:
                            try:
                                coords = gene_id.split(':')[-1]
                                start, end = map(int, coords.split('-'))
                                plen = end - start
                            except:
                                pass
                        genes_data[gene_id] = {
                            'gene_id': gene_id,
                            'protein_length': plen,
                            'genome': genome,
                            'species_group': species_group,
                            'self_loci': [],
                            'self_max_identity': 0,
                            'within_group_loci': {},
                            'cross_loci': {},
                            'cross_max_identity': 0
                        }

                    if is_self:
                        genes_data[gene_id]['self_loci'].append(target)
                        genes_data[gene_id]['self_max_identity'] = max(
                            genes_data[gene_id]['self_max_identity'], pident
                        )
                        genes_vs_loci_self.append({
                            'query_genome': genome,
                            'gene_id': gene_id,
                            'target_genome': genome,
                            'comparison_type': 'self',
                            'has_overlap': True,
                            'overlap_count': 1,
                            'overlapping_loci': target,
                            'max_identity': pident,
                            'max_coverage': 100.0
                        })
                    elif is_cross_species:
                        if target_genome not in genes_data[gene_id]['cross_loci']:
                            genes_data[gene_id]['cross_loci'][target_genome] = []
                        genes_data[gene_id]['cross_loci'][target_genome].append(target)
                        genes_data[gene_id]['cross_max_identity'] = max(
                            genes_data[gene_id]['cross_max_identity'], pident
                        )
                        genes_vs_loci_cross.append({
                            'query_genome': genome,
                            'gene_id': gene_id,
                            'target_genome': target_genome,
                            'comparison_type': 'cross',
                            'has_overlap': True,
                            'overlap_count': 1,
                            'overlapping_loci': target,
                            'max_identity': pident,
                            'max_coverage': 100.0
                        })

    # Build master genes dataframe
    genes_records = []
    for gene_id, data in genes_data.items():
        has_self = len(data['self_loci']) > 0
        has_cross = any(len(v) > 0 for v in data['cross_loci'].values())
        cross_genomes = [g for g, loci in data['cross_loci'].items() if len(loci) > 0]
        all_cross_loci = []
        for loci in data['cross_loci'].values():
            all_cross_loci.extend(loci)

        # Determine classification
        if not has_self and not has_cross:
            classification = 'ORPHAN_GENE'
        elif has_self and not has_cross:
            classification = 'SPECIES_SPECIFIC'
        else:
            classification = 'LOCUS_MAPPED_CONSERVED'

        genes_records.append({
            'gene_id': gene_id,
            'protein_length': data['protein_length'],
            'genome': data['genome'],
            'species_group': data['species_group'],
            'has_self_loci_overlap': has_self,
            'self_loci_overlap_count': len(data['self_loci']),
            'self_loci_overlap_ids': ';'.join(data['self_loci'][:50]),
            'self_loci_max_identity': data['self_max_identity'],
            'self_loci_max_coverage': 100.0 if has_self else 0.0,
            'has_cross_loci_overlap': has_cross,
            'cross_loci_genomes': ';'.join(cross_genomes),
            'cross_loci_overlap_count': len(all_cross_loci),
            'cross_loci_overlap_ids': ';'.join(all_cross_loci[:50]),
            'cross_loci_max_identity': data['cross_max_identity'],
            'cross_loci_max_coverage': 100.0 if has_cross else 0.0,
            'has_within_group_loci_overlap': has_self,
            'has_cross_species_loci_overlap': has_cross,
            'is_species_specific': has_self and not has_cross,
            'classification': classification
        })

    if genes_records:
        genes_df = pd.DataFrame(genes_records)
        genes_df.to_csv(output_dir / OUTPUT_FILES['genes_master'], sep='\t', index=False)
        print(f"Saved: {OUTPUT_FILES['genes_master']} ({len(genes_df)} genes)")

        # No loci mapping
        no_loci = genes_df[~genes_df['has_self_loci_overlap']]
        no_loci.to_csv(output_dir / OUTPUT_FILES['genes_no_loci_mapping'], sep='\t', index=False)
        print(f"Saved: {OUTPUT_FILES['genes_no_loci_mapping']} ({len(no_loci)} genes)")

        # Species-specific genes
        species_specific = genes_df[genes_df['is_species_specific']]
        species_specific.to_csv(output_dir / OUTPUT_FILES['genes_species_specific'], sep='\t', index=False)
        print(f"Saved: {OUTPUT_FILES['genes_species_specific']} ({len(species_specific)} genes)")

    # Save genes vs loci files
    if genes_vs_loci_self:
        self_df = pd.DataFrame(genes_vs_loci_self)
        # Aggregate by gene_id
        agg_self = self_df.groupby(['query_genome', 'gene_id', 'target_genome', 'comparison_type']).agg({
            'has_overlap': 'first',
            'overlap_count': 'sum',
            'overlapping_loci': lambda x: ';'.join(x),
            'max_identity': 'max',
            'max_coverage': 'max'
        }).reset_index()
        agg_self.to_csv(output_dir / OUTPUT_FILES['genes_vs_loci_self'], sep='\t', index=False)
        print(f"Saved: {OUTPUT_FILES['genes_vs_loci_self']} ({len(agg_self)} records)")

    if genes_vs_loci_cross:
        cross_df = pd.DataFrame(genes_vs_loci_cross)
        agg_cross = cross_df.groupby(['query_genome', 'gene_id', 'target_genome', 'comparison_type']).agg({
            'has_overlap': 'first',
            'overlap_count': 'sum',
            'overlapping_loci': lambda x: ';'.join(x),
            'max_identity': 'max',
            'max_coverage': 'max'
        }).reset_index()
        agg_cross.to_csv(output_dir / OUTPUT_FILES['genes_vs_loci_cross'], sep='\t', index=False)
        print(f"Saved: {OUTPUT_FILES['genes_vs_loci_cross']} ({len(agg_cross)} records)")


def generate_orphan_fasta(loci: List[NLRLocus], output_dir: Path):
    """Generate FASTA file of real nucleotide sequences for unsupported NLR loci."""
    orphan_loci = [
        l for l in loci
        if not l.has_gene_overlap and not l.redundant_NLR_loci_prediction
    ]

    if not orphan_loci:
        print("No orphan loci found for FASTA generation")
        return

    seq_lookup: Dict[Tuple[str, str], str] = {}
    for genome, gcfg in GENOMES.items():
        fasta_file = config.NLR_LOCI_FASTA_DIR / gcfg.get("loci_fasta", "")
        if not fasta_file.exists():
            continue
        curr_id = None
        curr_seq: List[str] = []
        with open(fasta_file, "r") as fh:
            for raw in fh:
                line = raw.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if curr_id is not None:
                        seq_lookup[(genome, curr_id)] = "".join(curr_seq)
                    curr_id = line[1:].split()[0]
                    curr_seq = []
                else:
                    curr_seq.append(line)
            if curr_id is not None:
                seq_lookup[(genome, curr_id)] = "".join(curr_seq)

    if not seq_lookup:
        print("Skipping orphan FASTA export (source NLR-Annotator FASTA files not present).")
        return

    fasta_records = []
    missing_seqs = 0
    for locus in orphan_loci:
        seq = seq_lookup.get((locus.genome, locus.locus_id))
        if not seq:
            missing_seqs += 1
            continue
        header = f">{locus.locus_id} | {locus.genome} | {locus.nlr_class} | {locus.status} | {locus.classification}"
        fasta_records.append(header)
        fasta_records.append(seq)

    if not fasta_records:
        print("Warning: Could not match orphan locus IDs to source FASTA sequences.")
        return

    fasta_path = output_dir / OUTPUT_FILES['orphan_fasta']
    with open(fasta_path, 'w') as f:
        f.write('\n'.join(fasta_records) + '\n')
    print(f"Saved: {OUTPUT_FILES['orphan_fasta']} ({len(fasta_records)//2} loci; {missing_seqs} missing)")


def generate_analysis_report(loci: List[NLRLocus], output_dir: Path):
    """Generate markdown analysis report."""
    total = len(loci)
    with_gene = len([l for l in loci if l.has_gene_overlap])
    species_specific = len([l for l in loci if l.is_species_specific])
    with_cross_hit = len([l for l in loci if l.has_cross_species_hit])

    report = f"""# NLR Cross-Genome Analysis Report

**Generated:** {datetime.now().strftime('%Y-%m-%d %H:%M')}

## Summary

| Metric | Count | Percentage |
|--------|-------|------------|
| Total NLR loci | {total} | 100% |
| With gene annotation | {with_gene} | {with_gene/total*100:.1f}% |
| Species-specific | {species_specific} | {species_specific/total*100:.1f}% |
| With cross-species hits | {with_cross_hit} | {with_cross_hit/total*100:.1f}% |

## By Genome

| Genome | Total | Species-specific | No gene support |
|--------|-------|------------------|-----------------|
"""

    for genome in GENOMES:
        genome_loci = [l for l in loci if l.genome == genome]
        sp_specific = len([l for l in genome_loci if l.is_species_specific])
        no_gene = len([l for l in genome_loci if not l.has_gene_overlap])
        report += f"| {genome} | {len(genome_loci)} | {sp_specific} | {no_gene} |\n"

    # NLR class distribution
    report += "\n## NLR Class Distribution\n\n| Class | Count | Percentage |\n|-------|-------|------------|\n"
    class_counts = {}
    for l in loci:
        class_counts[l.nlr_class] = class_counts.get(l.nlr_class, 0) + 1

    for cls, cnt in sorted(class_counts.items(), key=lambda x: -x[1]):
        report += f"| {cls} | {cnt} | {cnt/total*100:.1f}% |\n"

    report += "\n## Disease Resistance Analysis\n\n"
    dr_loci = [l for l in loci if l.is_disease_resistance]
    report += f"- Loci with DR hits: {len(dr_loci)}\n"

    dr_families = {}
    for l in dr_loci:
        if l.dr_gene_family:
            dr_families[l.dr_gene_family] = dr_families.get(l.dr_gene_family, 0) + 1

    if dr_families:
        report += "\n| DR Family | Count |\n|-----------|-------|\n"
        for fam, cnt in sorted(dr_families.items(), key=lambda x: -x[1]):
            report += f"| {fam} | {cnt} |\n"

    report_path = output_dir / OUTPUT_FILES['report']
    with open(report_path, 'w') as f:
        f.write(report)
    print(f"Saved: {OUTPUT_FILES['report']}")


def generate_summary_report(loci: List[NLRLocus], output_dir: Path = OUTPUT_DIR):
    """
    Generate summary report.

    Args:
        loci: List of NLRLocus objects
        output_dir: Output directory
    """
    print("\n" + "=" * 70)
    print("SUMMARY REPORT")
    print("=" * 70)

    # By genome
    print("\nNLR loci by genome:")
    for genome in GENOMES:
        genome_loci = [l for l in loci if l.genome == genome]
        species_specific = [l for l in genome_loci if l.is_species_specific]
        orphan = [l for l in genome_loci if not l.has_gene_overlap]
        print(f"  {genome}:")
        print(f"    Total: {len(genome_loci)}")
        print(f"    Species-specific: {len(species_specific)}")
        print(f"    Without gene support: {len(orphan)}")

    # Overall
    total = len(loci)
    with_gene = len([l for l in loci if l.has_gene_overlap])
    species_specific = len([l for l in loci if l.is_species_specific])
    with_cross_hit = len([l for l in loci if l.has_cross_species_hit])
    with_non_nlr = len([l for l in loci if l.has_cross_species_non_nlr_hit])

    print(f"\nOverall summary:")
    print(f"  Total NLR loci: {total}")
    print(f"  With gene annotation: {with_gene} ({with_gene/total*100:.1f}%)")
    print(f"  Species-specific: {species_specific} ({species_specific/total*100:.1f}%)")
    print(f"  With cross-species NLR hits: {with_cross_hit} ({with_cross_hit/total*100:.1f}%)")
    print(f"  With non-NLR region hits: {with_non_nlr} ({with_non_nlr/total*100:.1f}%)")


def generate_figures(loci: List[NLRLocus], output_dir: Path = OUTPUT_DIR):
    """
    Generate publication-quality figures.

    Args:
        loci: List of NLRLocus objects
        output_dir: Output directory for figures
    """
    print("\n" + "=" * 70)
    print("STEP 5: Generating figures")
    print("=" * 70)

    try:
        from plotting import (
            plot_nlr_class_distribution,
            plot_dr_classification_summary,
            print_nlr_summary
        )

        # Create figures directory
        figures_dir = output_dir / "figures"
        figures_dir.mkdir(parents=True, exist_ok=True)

        # Convert loci to DataFrame
        records = [{'genome': l.genome, 'nlr_class': l.nlr_class,
                   'is_species_specific': l.is_species_specific,
                   'has_gene_overlap': l.has_gene_overlap}
                  for l in loci]
        df = pd.DataFrame(records)

        # NLR class distribution
        print("\nGenerating NLR class distribution plot...")
        plot_nlr_class_distribution(
            data=df,
            output_path=figures_dir / "NLR_class_distribution",
            title="NLR Class Distribution by Genome"
        )

        # Print summary
        print_nlr_summary(df)

        print(f"\nFigures saved to: {figures_dir}")

    except ImportError as e:
        print(f"Warning: Could not import plotting module: {e}")
        print("Skipping figure generation. Install matplotlib to enable.")


def configure_data_dir(data_dir: Path):
    """Point all input directories in config at data_dir."""
    data_dir = Path(data_dir).resolve()
    config.DATA_DIR = data_dir
    config.NLR_ANNOTATOR_DIR = data_dir / "nlr_annotator"
    config.NLR_LOCI_FASTA_DIR = data_dir / "nlr_loci_fasta"
    config.BLASTN_LOCI_DIR = data_dir / "blastn_loci"
    config.BLASTN_GENES_DIR = data_dir / "tblastn_genes"
    config.TBLASTN_DIR = config.BLASTN_GENES_DIR
    config.BLASTX_DIR = data_dir / "blastx_out"
    config.CACHE_DIR = data_dir / "cache"
    config.NCBI_CACHE_FILE = config.CACHE_DIR / "ncbi_protein_descriptions_cache.json"


def main():
    """Main pipeline entry point."""
    parser = argparse.ArgumentParser(
        description="NLR Cross-Genome Analysis Pipeline"
    )
    parser.add_argument(
        '--step', type=str,
        choices=['all', 'load', 'cross', 'blastx', 'output', 'figures'],
        default='all', help="Run specific step or all"
    )
    parser.add_argument(
        '--data-dir', type=Path, default=config.DATA_DIR,
        help="Input data directory (default: ../data)"
    )
    parser.add_argument(
        '--output-dir', type=Path, default=OUTPUT_DIR,
        help="Output directory (default: ../output)"
    )
    parser.add_argument(
        '--offline', action='store_true',
        help="Use cached NCBI protein descriptions without network requests"
    )
    parser.add_argument(
        '--no-figures', action='store_true',
        help="Skip figure generation"
    )
    args = parser.parse_args()

    configure_data_dir(args.data_dir)
    config.OUTPUT_DIR = Path(args.output_dir).resolve()

    print("=" * 70)
    print("NLR CROSS-GENOME ANALYSIS PIPELINE")
    print(f"Started: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    print("=" * 70)

    # Always load NLR-Annotator loci first so standalone steps work cleanly
    loci = load_all_nlr_loci()

    if args.step in ['all', 'cross', 'blastx', 'output', 'figures']:
        loci = run_cross_genome_analysis(loci)
        loci = run_gene_overlap_analysis(loci)
        loci = classify_loci(loci)

    if args.step in ['all', 'blastx', 'output']:
        loci = run_blastx_analysis(loci, offline=args.offline)

    if args.step in ['all', 'output']:
        generate_output_files(loci, config.OUTPUT_DIR)
        generate_summary_report(loci, config.OUTPUT_DIR)

    if args.step in ['all', 'figures'] and not args.no_figures:
        generate_figures(loci, config.OUTPUT_DIR)

    print("\n" + "=" * 70)
    print(f"Completed: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    print("=" * 70)


if __name__ == "__main__":
    main()
