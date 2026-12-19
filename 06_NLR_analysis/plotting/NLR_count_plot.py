#!/usr/bin/env python3
"""
NLR Class Proportion Plot - Percentage-based visualization
Shows proportional composition of NLR classes across species.
Useful for comparing species with different total NLR numbers.
"""

import pandas as pd
import argparse
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch

# Set3 palette with colorblind-friendly TNL and TCNL
NLR_COLORS = {
    'CNL': '#FFFFB3',    # Light yellow
    'N': '#BC80BD',      # Purple
    'NL': '#FB8072',     # Salmon/coral
    'CN': '#8DD3C7',     # Teal
    'TNL': '#332288',    # Dark indigo (distinct from teal)
    'TCN': '#BEBADA',    # Light purple
    'TCNL': '#E69F00',   # Golden orange (distinct from all)
    'RNL': '#B3DE69',   # Light green
}

GENOME_MAPPING = {
    'Ensete ventricosum (Bedadeti)': 'EV (Bedadeti)',
    'Ensete ventricosum (Mazia)': 'EV (Mazia)',
    'Musa acuminata': 'MA',
    'Musa balbisiana': 'MB',
}

GENOME_ORDER = ['MA', 'MB', 'EV (Bedadeti)', 'EV (Mazia)']


def load_genomic_nlr_data(filepath):
    """Load and process NLR loci data from genomic sequences.

    If the file contains a 'redundant_NLR_loci_prediction' column,
    redundant loci (marked TRUE) are excluded from the count.
    """
    df = pd.read_csv(filepath, sep='\t')
    df = df[df['genome'].str.contains(r'\w+', regex=True, na=False)]

    # Filter out redundant loci if column exists
    if 'redundant_NLR_loci_prediction' in df.columns:
        before_count = len(df)
        df = df[df['redundant_NLR_loci_prediction'] != True]
        after_count = len(df)
        if before_count != after_count:
            print(f"  Excluded {before_count - after_count} redundant loci")

    df['NLR_class'] = df['NLR_class'].str.strip()
    df['genome'] = df['genome'].replace(GENOME_MAPPING)
    counts = df.groupby(['genome', 'NLR_class']).size().reset_index(name='count')
    return counts


def load_protein_nlr_data(filepath):
    """Load and process NLR gene data from protein-coding sequences."""
    df = pd.read_csv(filepath, sep='\t')
    df = df[df['species'].str.contains(r'\w+', regex=True, na=False)]
    df = df[~df['Tree_Id_node'].str.contains('At', na=False)]
    # rename column RPW8 to RNL
    df['NLR_class'] = df['NLR_class'].str.replace('RPW8', 'RNL')

    df['species'] = df['species'].replace(GENOME_MAPPING)
    counts = df.groupby(['species', 'NLR_class']).size().reset_index(name='count')
    counts = counts.rename(columns={'species': 'genome'})
    return counts


def create_proportion_figure(genomic_data, protein_data, output_prefix, include_tiff=False):
    """Create count-based stacked bar chart with clear panel labels."""

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

    bar_height = 0.85
    y_pos = np.arange(len(GENOME_ORDER))

    # Get all classes
    genomic_classes = sorted(genomic_data['NLR_class'].unique())
    protein_classes = sorted(protein_data['NLR_class'].unique())

    genomic_class_order = ['CNL'] + [c for c in sorted(genomic_classes) if c != 'CNL']
    protein_class_order = ['CNL'] + [c for c in sorted(protein_classes) if c != 'CNL']

    # ==================== Panel A: Genomic (Counts) ====================
    genomic_totals = genomic_data.groupby('genome')['count'].sum().to_dict()

    left_a = np.zeros(len(GENOME_ORDER))
    for nlr_class in genomic_class_order:
        counts = []
        for genome in GENOME_ORDER:
            count = genomic_data[(genomic_data['genome'] == genome) &
                                 (genomic_data['NLR_class'] == nlr_class)]['count'].sum()
            counts.append(count)

        values = np.array(counts)
        color = NLR_COLORS.get(nlr_class, '#999999')
        ax1.barh(y_pos, values, bar_height, left=left_a,
                label=nlr_class, color=color, edgecolor='white', linewidth=0.5)

        # Add count labels for segments >= 5
        for i, (val, left_val) in enumerate(zip(values, left_a)):
            if val >= 5:
                x_pos = left_val + val / 2
                ax1.text(x_pos, i, str(int(val)), ha='center', va='center',
                        fontsize=9, fontweight='bold', color='#333333')

        left_a += values

    # Add total counts annotation at end of bars
    for i, genome in enumerate(GENOME_ORDER):
        total = genomic_totals.get(genome, 0)
        ax1.text(left_a[i] + 3, i, f'n={int(total)}', ha='left', va='center',
                fontsize=10, fontweight='bold', color='#333333')

    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(GENOME_ORDER, fontsize=11, fontweight='bold')
    ax1.set_xlabel('Number of NLR loci', fontsize=11, fontweight='bold')
    ax1.set_title('(A) NLR-Annotator predictions\n     (using genomic sequences)',
                  fontsize=12, fontweight='bold', loc='left', pad=25)
    max_a = max(left_a)
    ax1.set_xlim(0, max_a * 1.18)
    ax1.spines['top'].set_visible(False)
    ax1.spines['right'].set_visible(False)
    ax1.spines['left'].set_visible(False)
    ax1.tick_params(left=False)

    # ==================== Panel B: Protein (Counts) ====================
    protein_totals = protein_data.groupby('genome')['count'].sum().to_dict()

    left_b = np.zeros(len(GENOME_ORDER))
    for nlr_class in protein_class_order:
        counts = []
        for genome in GENOME_ORDER:
            count = protein_data[(protein_data['genome'] == genome) &
                                 (protein_data['NLR_class'] == nlr_class)]['count'].sum()
            counts.append(count)

        values = np.array(counts)
        color = NLR_COLORS.get(nlr_class, '#999999')
        ax2.barh(y_pos, values, bar_height, left=left_b,
                label=nlr_class, color=color, edgecolor='white', linewidth=0.5)

        for i, (val, left_val) in enumerate(zip(values, left_b)):
            if val >= 5:
                x_pos = left_val + val / 2
                ax2.text(x_pos, i, str(int(val)), ha='center', va='center',
                        fontsize=9, fontweight='bold', color='#333333')

        left_b += values

    for i, genome in enumerate(GENOME_ORDER):
        total = protein_totals.get(genome, 0)
        ax2.text(left_b[i] + 3, i, f'n={int(total)}', ha='left', va='center',
                fontsize=10, fontweight='bold', color='#333333')

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(GENOME_ORDER, fontsize=11, fontweight='bold')
    ax2.set_xlabel('Number of NLR genes', fontsize=11, fontweight='bold')
    ax2.set_title('(B) Protein-based predictions\n     (using gene models)',
                  fontsize=12, fontweight='bold', loc='left', pad=25)
    max_b = max(left_b)
    ax2.set_xlim(0, max_b * 1.18)
    ax2.spines['top'].set_visible(False)
    ax2.spines['right'].set_visible(False)
    ax2.spines['left'].set_visible(False)
    ax2.tick_params(left=False)

    # Unified legend
    all_classes = sorted(set(genomic_classes) | set(protein_classes))
    legend_elements = [Patch(facecolor=NLR_COLORS.get(cls, '#999999'),
                            edgecolor='#666666', linewidth=0.5, label=cls)
                      for cls in all_classes]

    fig.legend(handles=legend_elements, loc='upper center',
              ncol=len(all_classes), frameon=False, fontsize=10,
              title='NLR class', title_fontproperties={'weight': 'bold', 'size': 11},
              bbox_to_anchor=(0.45,0.94))

    plt.tight_layout()
    plt.subplots_adjust(top=0.85, wspace=0.3)

    # Save
    formats = [('png', 300), ('pdf', 300)] + ([('tiff', 300)] if include_tiff else [])
    for fmt, dpi in formats:
        output_file = f'{output_prefix}.{fmt}'
        fig.savefig(output_file, dpi=dpi, bbox_inches='tight',
                   facecolor='white', edgecolor='none')
        print(f"Saved: {output_file}")

    plt.close()


def main():
    default_data = Path(__file__).resolve().parent.parent / "data" / "classifications"
    default_out = Path(__file__).resolve().parent.parent / "output" / "figures" / "NLR_count_plot"

    parser = argparse.ArgumentParser(description="Plot genomic and protein NLR class counts (Figure 9)")
    parser.add_argument("--genomic", type=Path, default=default_data / "EV_MAB_NLR_annotator_NLR_class.tsv",
                        help="Genomic NLR-Annotator class TSV")
    parser.add_argument("--protein", type=Path, default=default_data / "manually_annotated_NLR_class.txt",
                        help="Protein NLR class TSV")
    parser.add_argument("--output", type=Path, default=default_out,
                        help="Output path prefix (without extension)")
    parser.add_argument("--tiff", action="store_true", help="Also export TIFF")
    args = parser.parse_args()

    if not args.genomic.exists():
        raise FileNotFoundError(f"Genomic data file not found: {args.genomic}")
    if not args.protein.exists():
        raise FileNotFoundError(f"Protein data file not found: {args.protein}")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    genomic_data = load_genomic_nlr_data(args.genomic)
    protein_data = load_protein_nlr_data(args.protein)
    create_proportion_figure(genomic_data, protein_data, str(args.output), include_tiff=args.tiff)


if __name__ == '__main__':
    main()
