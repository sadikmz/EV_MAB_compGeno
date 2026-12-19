#!/usr/bin/env python3
"""
Summary statistics generator for NLR analysis.

Generates comprehensive summary reports from NLR analysis output files.
Can be run directly or imported as a module.

Usage:
    # Generate summary from master file
    python summary_stats.py --input NLR_LOCI_master.tsv --output summary_report.txt

    # Generate by-genome breakdown
    python summary_stats.py --input NLR_LOCI_master.tsv --by-genome

    # Generate classification breakdown
    python summary_stats.py --input NLR_LOCI_master.tsv --by-class

"""

import argparse
import sys
from pathlib import Path
from typing import Dict, List, Optional
from collections import defaultdict
import pandas as pd


def load_data(filepath: Path) -> pd.DataFrame:
    """
    Load TSV/CSV data file.

    Args:
        filepath: Path to data file

    Returns:
        DataFrame
    """
    sep = '\t' if filepath.suffix in ['.tsv', '.tab'] else ','
    return pd.read_csv(filepath, sep=sep)


def generate_overall_summary(df: pd.DataFrame) -> Dict:
    """
    Generate overall summary statistics.

    Args:
        df: DataFrame with NLR data

    Returns:
        Dictionary of summary statistics
    """
    summary = {
        'total_loci': len(df),
        'genomes': list(df['genome'].unique()) if 'genome' in df.columns else [],
        'n_genomes': df['genome'].nunique() if 'genome' in df.columns else 0,
    }

    # NLR class distribution
    if 'nlr_class' in df.columns:
        summary['nlr_classes'] = df['nlr_class'].value_counts().to_dict()

    # Gene overlap
    if 'has_gene_overlap' in df.columns:
        summary['with_gene_overlap'] = df['has_gene_overlap'].sum()
        summary['without_gene_overlap'] = (~df['has_gene_overlap']).sum()

    # Cross-species hits
    if 'has_cross_species_hit' in df.columns:
        summary['with_cross_species_hit'] = df['has_cross_species_hit'].sum()
        summary['without_cross_species_hit'] = (~df['has_cross_species_hit']).sum()

    # Species-specific
    if 'is_species_specific' in df.columns:
        summary['species_specific'] = df['is_species_specific'].sum()

    # Singletons
    if 'is_singleton' in df.columns:
        summary['singletons'] = df['is_singleton'].sum()

    # Classification
    if 'classification' in df.columns:
        summary['classifications'] = df['classification'].value_counts().to_dict()

    return summary


def generate_by_genome_summary(df: pd.DataFrame) -> pd.DataFrame:
    """
    Generate summary statistics by genome.

    Args:
        df: DataFrame with NLR data

    Returns:
        Summary DataFrame indexed by genome
    """
    if 'genome' not in df.columns:
        return pd.DataFrame()

    results = []
    for genome in sorted(df['genome'].unique()):
        genome_df = df[df['genome'] == genome]
        row = {'genome': genome, 'total': len(genome_df)}

        # NLR class counts
        if 'nlr_class' in genome_df.columns:
            class_counts = genome_df['nlr_class'].value_counts().to_dict()
            for cls, count in class_counts.items():
                row[f'nlr_{cls}'] = count

        # Gene overlap
        if 'has_gene_overlap' in genome_df.columns:
            row['with_gene'] = genome_df['has_gene_overlap'].sum()
            row['orphan'] = (~genome_df['has_gene_overlap']).sum()

        # Cross-species
        if 'has_cross_species_hit' in genome_df.columns:
            row['with_cross_sp'] = genome_df['has_cross_species_hit'].sum()

        # Species-specific
        if 'is_species_specific' in genome_df.columns:
            row['species_specific'] = genome_df['is_species_specific'].sum()

        results.append(row)

    return pd.DataFrame(results)


def generate_by_class_summary(df: pd.DataFrame) -> pd.DataFrame:
    """
    Generate summary statistics by NLR class.

    Args:
        df: DataFrame with NLR data

    Returns:
        Summary DataFrame indexed by NLR class
    """
    if 'nlr_class' not in df.columns:
        return pd.DataFrame()

    results = []
    for nlr_class in sorted(df['nlr_class'].unique()):
        class_df = df[df['nlr_class'] == nlr_class]
        row = {'nlr_class': nlr_class, 'total': len(class_df)}

        # By genome
        if 'genome' in class_df.columns:
            for genome in class_df['genome'].unique():
                row[f'n_{genome}'] = len(class_df[class_df['genome'] == genome])

        # Properties
        if 'has_gene_overlap' in class_df.columns:
            row['pct_with_gene'] = class_df['has_gene_overlap'].mean() * 100

        if 'has_cross_species_hit' in class_df.columns:
            row['pct_cross_sp'] = class_df['has_cross_species_hit'].mean() * 100

        results.append(row)

    return pd.DataFrame(results)


def generate_classification_summary(df: pd.DataFrame) -> pd.DataFrame:
    """
    Generate summary by locus classification.

    Args:
        df: DataFrame with NLR data

    Returns:
        Summary DataFrame
    """
    if 'classification' not in df.columns:
        return pd.DataFrame()

    results = []
    for classification in sorted(df['classification'].unique()):
        class_df = df[df['classification'] == classification]
        row = {
            'classification': classification,
            'total': len(class_df),
            'pct': len(class_df) / len(df) * 100
        }

        # By genome
        if 'genome' in class_df.columns:
            for genome in sorted(df['genome'].unique()):
                row[genome] = len(class_df[class_df['genome'] == genome])

        results.append(row)

    return pd.DataFrame(results)


def generate_dr_summary(df: pd.DataFrame) -> Dict:
    """
    Generate disease resistance classification summary.

    Args:
        df: DataFrame with DR classification data

    Returns:
        Dictionary of DR statistics
    """
    summary = {}

    if 'is_disease_resistance' in df.columns:
        dr_col = 'is_disease_resistance'
    elif 'is_dr' in df.columns:
        dr_col = 'is_dr'
    else:
        return summary

    summary['total_analyzed'] = len(df)
    summary['with_dr_hit'] = df[dr_col].sum() if df[dr_col].dtype == bool else (df[dr_col] == True).sum()
    summary['without_dr_hit'] = len(df) - summary['with_dr_hit']
    summary['pct_dr'] = summary['with_dr_hit'] / len(df) * 100 if len(df) > 0 else 0

    # By genome
    if 'genome' in df.columns:
        summary['by_genome'] = {}
        for genome in df['genome'].unique():
            genome_df = df[df['genome'] == genome]
            dr_count = genome_df[dr_col].sum() if genome_df[dr_col].dtype == bool else (genome_df[dr_col] == True).sum()
            summary['by_genome'][genome] = {
                'total': len(genome_df),
                'dr': dr_count,
                'pct': dr_count / len(genome_df) * 100 if len(genome_df) > 0 else 0
            }

    # DR families
    if 'dr_gene_family' in df.columns:
        family_counts = df[df[dr_col] == True]['dr_gene_family'].value_counts().to_dict()
        summary['dr_families'] = family_counts

    return summary


def print_summary_report(
    df: pd.DataFrame,
    output: Optional[Path] = None
) -> None:
    """
    Print comprehensive summary report.

    Args:
        df: DataFrame with NLR data
        output: Optional output file path
    """
    lines = []

    def add_line(text: str = ""):
        lines.append(text)
        print(text)

    add_line("=" * 70)
    add_line("NLR ANALYSIS SUMMARY REPORT")
    add_line("=" * 70)

    # Overall summary
    overall = generate_overall_summary(df)
    add_line(f"\nTotal NLR loci: {overall['total_loci']}")
    add_line(f"Genomes analyzed: {overall['n_genomes']}")
    if overall['genomes']:
        add_line(f"  {', '.join(overall['genomes'])}")

    # NLR class distribution
    if 'nlr_classes' in overall:
        add_line("\nNLR Class Distribution:")
        add_line("-" * 40)
        for cls, count in sorted(overall['nlr_classes'].items(), key=lambda x: -x[1]):
            pct = count / overall['total_loci'] * 100
            add_line(f"  {cls:10} {count:5} ({pct:5.1f}%)")

    # Gene overlap
    if 'with_gene_overlap' in overall:
        add_line("\nGene Annotation Support:")
        add_line("-" * 40)
        add_line(f"  With gene overlap:    {overall['with_gene_overlap']:5} ({overall['with_gene_overlap']/overall['total_loci']*100:.1f}%)")
        add_line(f"  Without (orphan):     {overall['without_gene_overlap']:5} ({overall['without_gene_overlap']/overall['total_loci']*100:.1f}%)")

    # Cross-species
    if 'with_cross_species_hit' in overall:
        add_line("\nCross-Species Homology:")
        add_line("-" * 40)
        add_line(f"  With cross-species:   {overall['with_cross_species_hit']:5} ({overall['with_cross_species_hit']/overall['total_loci']*100:.1f}%)")
        add_line(f"  Species-specific:     {overall.get('species_specific', 0):5}")

    # Classification breakdown
    if 'classifications' in overall:
        add_line("\nLocus Classifications:")
        add_line("-" * 40)
        for cls, count in sorted(overall['classifications'].items(), key=lambda x: -x[1]):
            pct = count / overall['total_loci'] * 100
            add_line(f"  {cls:35} {count:5} ({pct:5.1f}%)")

    # By-genome summary
    genome_summary = generate_by_genome_summary(df)
    if not genome_summary.empty:
        add_line("\nBy Genome:")
        add_line("-" * 40)
        add_line(genome_summary.to_string(index=False))

    # DR summary
    dr_summary = generate_dr_summary(df)
    if dr_summary:
        add_line("\nDisease Resistance Classification:")
        add_line("-" * 40)
        add_line(f"  Total analyzed:     {dr_summary['total_analyzed']:5}")
        add_line(f"  With DR homology:   {dr_summary['with_dr_hit']:5} ({dr_summary['pct_dr']:.1f}%)")
        add_line(f"  Without DR hit:     {dr_summary['without_dr_hit']:5}")

        if 'by_genome' in dr_summary:
            add_line("\n  By Genome:")
            for genome, stats in dr_summary['by_genome'].items():
                add_line(f"    {genome}: {stats['dr']}/{stats['total']} ({stats['pct']:.1f}%)")

        if 'dr_families' in dr_summary:
            add_line("\n  DR Gene Families:")
            for family, count in sorted(dr_summary['dr_families'].items(), key=lambda x: -x[1]):
                add_line(f"    {family}: {count}")

    add_line("\n" + "=" * 70)

    # Write to file if specified
    if output:
        with open(output, 'w') as f:
            f.write('\n'.join(lines))
        print(f"\nReport saved to: {output}")


def main():
    """Main entry point."""
    parser = argparse.ArgumentParser(
        description='Generate summary statistics for NLR analysis'
    )
    parser.add_argument('--input', '-i', type=Path, required=True,
                       help='Input TSV/CSV file')
    parser.add_argument('--output', '-o', type=Path,
                       help='Output report file')
    parser.add_argument('--by-genome', action='store_true',
                       help='Show detailed by-genome breakdown')
    parser.add_argument('--by-class', action='store_true',
                       help='Show detailed by-NLR-class breakdown')
    parser.add_argument('--export-tables', type=Path,
                       help='Export summary tables to directory')

    args = parser.parse_args()

    if not args.input.exists():
        print(f"Error: File not found: {args.input}", file=sys.stderr)
        sys.exit(1)

    df = load_data(args.input)

    print_summary_report(df, args.output)

    if args.by_genome:
        print("\n" + "=" * 70)
        print("DETAILED BY-GENOME BREAKDOWN")
        print("=" * 70)
        genome_df = generate_by_genome_summary(df)
        print(genome_df.to_string(index=False))

    if args.by_class:
        print("\n" + "=" * 70)
        print("DETAILED BY-NLR-CLASS BREAKDOWN")
        print("=" * 70)
        class_df = generate_by_class_summary(df)
        print(class_df.to_string(index=False))

    if args.export_tables:
        args.export_tables.mkdir(parents=True, exist_ok=True)

        # Export genome summary
        genome_df = generate_by_genome_summary(df)
        if not genome_df.empty:
            genome_df.to_csv(args.export_tables / 'summary_by_genome.tsv', sep='\t', index=False)
            print(f"Exported: {args.export_tables / 'summary_by_genome.tsv'}")

        # Export class summary
        class_df = generate_by_class_summary(df)
        if not class_df.empty:
            class_df.to_csv(args.export_tables / 'summary_by_nlr_class.tsv', sep='\t', index=False)
            print(f"Exported: {args.export_tables / 'summary_by_nlr_class.tsv'}")

        # Export classification summary
        classif_df = generate_classification_summary(df)
        if not classif_df.empty:
            classif_df.to_csv(args.export_tables / 'summary_by_classification.tsv', sep='\t', index=False)
            print(f"Exported: {args.export_tables / 'summary_by_classification.tsv'}")


if __name__ == '__main__':
    main()
