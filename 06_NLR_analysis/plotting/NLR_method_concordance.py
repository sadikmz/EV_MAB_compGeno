#!/usr/bin/env python3
"""
NLR Prediction Method Concordance Plot
Compares NLR-Annotator (genomic) vs protein-based predictions.
Shows correlation and highlights differences between methods.
"""

import pandas as pd
import argparse
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

def pearson_r(x, y):
    """Calculate Pearson correlation coefficient without scipy."""
    x = np.array(x)
    y = np.array(y)
    n = len(x)
    mean_x = np.mean(x)
    mean_y = np.mean(y)
    num = np.sum((x - mean_x) * (y - mean_y))
    den = np.sqrt(np.sum((x - mean_x)**2) * np.sum((y - mean_y)**2))
    return num / den if den != 0 else 0

GENOME_MAPPING = {
    'Ensete ventricosum (Bedadeti)': 'EV (Bedadeti)',
    'Ensete ventricosum (Mazia)': 'EV (Mazia)',
    'Musa acuminata': 'MA',
    'Musa balbisiana': 'MB',
}

GENOME_ORDER = ['MA', 'MB', 'EV (Bedadeti)', 'EV (Mazia)']

# Colors for each genome
GENOME_COLORS = {
    'MA': '#E41A1C',           # Red
    'MB': '#377EB8',           # Blue
    'EV (Bedadeti)': '#4DAF4A', # Green
    'EV (Mazia)': '#984EA3',    # Purple
}

GENOME_MARKERS = {
    'MA': 'o',
    'MB': 's',
    'EV (Bedadeti)': '^',
    'EV (Mazia)': 'D',
}


def load_genomic_nlr_data(filepath):
    """Load and process unique NLR loci data from genomic sequences."""
    df = pd.read_csv(filepath, sep='\t')
    df = df[df['genome'].str.contains(r'\w+', regex=True, na=False)]
    if 'redundant_NLR_loci_prediction' in df.columns:
        df = df[df['redundant_NLR_loci_prediction'] != True]
    df['NLR_class'] = df['NLR_class'].str.strip()
    df['genome'] = df['genome'].replace(GENOME_MAPPING)
    counts = df.groupby(['genome', 'NLR_class']).size().reset_index(name='count')
    return counts


def load_protein_nlr_data(filepath):
    """Load and process NLR gene data from protein-coding sequences."""
    df = pd.read_csv(filepath, sep='\t')
    df = df[df['species'].str.contains(r'\w+', regex=True, na=False)]
    df = df[~df['Tree_Id_node'].str.contains('At', na=False)]
    df['NLR_class'] = df['NLR_class'].str.replace('RPW8', 'RNL')
    df['species'] = df['species'].replace(GENOME_MAPPING)
    counts = df.groupby(['species', 'NLR_class']).size().reset_index(name='count')
    counts = counts.rename(columns={'species': 'genome'})
    return counts


def create_concordance_figure(genomic_data, protein_data, output_prefix, include_tiff=False):
    """Create method comparison figure with multiple panels."""

    fig = plt.figure(figsize=(14, 5))

    # Calculate totals per genome for each method
    genomic_totals = genomic_data.groupby('genome')['count'].sum().to_dict()
    protein_totals = protein_data.groupby('genome')['count'].sum().to_dict()

    # Get common NLR classes
    genomic_classes = set(genomic_data['NLR_class'].unique())
    protein_classes = set(protein_data['NLR_class'].unique())
    common_classes = sorted(genomic_classes & protein_classes)

    # ==================== Panel A: Total NLR Comparison ====================
    ax1 = fig.add_subplot(131)

    x_vals = []
    y_vals = []

    for genome in GENOME_ORDER:
        x = genomic_totals.get(genome, 0)
        y = protein_totals.get(genome, 0)
        x_vals.append(x)
        y_vals.append(y)

        ax1.scatter(x, y, s=200, c=GENOME_COLORS[genome],
                   marker=GENOME_MARKERS[genome], label=genome,
                   edgecolors='black', linewidths=1, zorder=5)

        # Add genome label
        offset_x = 5 if genome != 'MA' else -15
        offset_y = 5
        ax1.annotate(genome, (x, y), xytext=(offset_x, offset_y),
                    textcoords='offset points', fontsize=10, fontweight='bold')

    # Add diagonal line (perfect concordance)
    max_val = max(max(x_vals), max(y_vals)) * 1.1
    ax1.plot([0, max_val], [0, max_val], 'k--', alpha=0.5, label='1:1 line')

    # Calculate correlation
    r = pearson_r(x_vals, y_vals)
    ax1.text(0.05, 0.95, f'r = {r:.3f}', transform=ax1.transAxes,
            fontsize=10, verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))

    ax1.set_xlabel('NLR-Annotator\n(genomic predictions)', fontsize=11, fontweight='bold')
    ax1.set_ylabel('Protein-based\n(gene model predictions)', fontsize=11, fontweight='bold')
    ax1.set_title('(A) Total NLR count comparison', fontsize=12, fontweight='bold')
    ax1.set_xlim(0, max_val)
    ax1.set_ylim(0, max_val)
    ax1.set_aspect('equal')
    ax1.spines['top'].set_visible(False)
    ax1.spines['right'].set_visible(False)

    # ==================== Panel B: Per-Class Comparison ====================
    ax2 = fig.add_subplot(132)

    # Prepare data for grouped bar chart
    n_classes = len(common_classes)
    n_genomes = len(GENOME_ORDER)
    bar_width = 0.35
    x = np.arange(n_classes)

    for i, genome in enumerate(GENOME_ORDER):
        genomic_vals = []
        protein_vals = []

        for nlr_class in common_classes:
            g_count = genomic_data[(genomic_data['genome'] == genome) &
                                   (genomic_data['NLR_class'] == nlr_class)]['count'].sum()
            p_count = protein_data[(protein_data['genome'] == genome) &
                                   (protein_data['NLR_class'] == nlr_class)]['count'].sum()
            genomic_vals.append(g_count)
            protein_vals.append(p_count)

        # Calculate offset for this genome
        offset = (i - n_genomes/2 + 0.5) * (bar_width * 2.2 / n_genomes)

        ax2.scatter(x + offset - 0.08, genomic_vals, s=80,
                   c=GENOME_COLORS[genome], marker='o',
                   edgecolors='black', linewidths=0.5, alpha=0.8)
        ax2.scatter(x + offset + 0.08, protein_vals, s=80,
                   c=GENOME_COLORS[genome], marker='s',
                   edgecolors='black', linewidths=0.5, alpha=0.8)

        # Connect with lines
        for j in range(len(common_classes)):
            ax2.plot([x[j] + offset - 0.08, x[j] + offset + 0.08],
                    [genomic_vals[j], protein_vals[j]],
                    c=GENOME_COLORS[genome], alpha=0.5, linewidth=1)

    ax2.set_xticks(x)
    ax2.set_xticklabels(common_classes, fontsize=10, fontweight='bold')
    ax2.set_xlabel('NLR class', fontsize=11, fontweight='bold')
    ax2.set_ylabel('Count', fontsize=11, fontweight='bold')
    ax2.set_title('(B) Per-class method comparison', fontsize=12, fontweight='bold')
    ax2.spines['top'].set_visible(False)
    ax2.spines['right'].set_visible(False)

    # Add legend for markers
    from matplotlib.lines import Line2D
    legend_elements = [
        Line2D([0], [0], marker='o', color='w', markerfacecolor='gray',
               markersize=8, label='Genomic'),
        Line2D([0], [0], marker='s', color='w', markerfacecolor='gray',
               markersize=8, label='Protein'),
    ]
    ax2.legend(handles=legend_elements, loc='upper right', fontsize=9)

    # ==================== Panel C: Difference Plot ====================
    ax3 = fig.add_subplot(133)

    differences = []
    labels = []
    colors = []

    for genome in GENOME_ORDER:
        g_total = genomic_totals.get(genome, 0)
        p_total = protein_totals.get(genome, 0)
        diff = g_total - p_total
        pct_diff = ((g_total - p_total) / g_total * 100) if g_total > 0 else 0

        differences.append(diff)
        labels.append(f'{genome}\n({g_total} vs {p_total})')
        colors.append(GENOME_COLORS[genome])

    y_pos = np.arange(len(GENOME_ORDER))
    bars = ax3.barh(y_pos, differences, color=colors, edgecolor='black', linewidth=0.5)

    # Add value labels
    for i, (diff, bar) in enumerate(zip(differences, bars)):
        x_pos = diff + (2 if diff >= 0 else -2)
        ha = 'left' if diff >= 0 else 'right'
        ax3.text(x_pos, i, f'{diff:+d}', ha=ha, va='center',
                fontsize=10, fontweight='bold')

    ax3.axvline(x=0, color='black', linewidth=1)
    ax3.set_yticks(y_pos)
    ax3.set_yticklabels(labels, fontsize=10)
    ax3.set_xlabel('Difference (Genomic - Protein)', fontsize=11, fontweight='bold')
    ax3.set_title('(C) Method difference\n(positive = more genomic)',
                  fontsize=12, fontweight='bold')
    ax3.spines['top'].set_visible(False)
    ax3.spines['right'].set_visible(False)
    ax3.spines['left'].set_visible(False)
    ax3.tick_params(left=False)

    plt.tight_layout()

    # Save
    formats = [('png', 300), ('pdf', 300)] + ([('tiff', 300)] if include_tiff else [])
    for fmt, dpi in formats:
        output_file = f'{output_prefix}.{fmt}'
        fig.savefig(output_file, dpi=dpi, bbox_inches='tight',
                   facecolor='white', edgecolor='none')
        print(f"Saved: {output_file}")

    plt.close()

    # Print summary
    print("\n" + "="*60)
    print("METHOD CONCORDANCE SUMMARY")
    print("="*60)
    print(f"\nCorrelation (r): {r:.4f}")
    print("\nDifferences (Genomic - Protein):")
    for genome in GENOME_ORDER:
        g = genomic_totals.get(genome, 0)
        p = protein_totals.get(genome, 0)
        print(f"  {genome:15}: {g:3} - {p:3} = {g-p:+3}")


def main():
    default_data = Path(__file__).resolve().parent.parent / "data" / "classifications"
    default_out = Path(__file__).resolve().parent.parent / "output" / "figures" / "NLR_method_concordance"

    parser = argparse.ArgumentParser(description="Plot concordance between genomic and protein NLR predictions")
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
    create_concordance_figure(genomic_data, protein_data, str(args.output), include_tiff=args.tiff)


if __name__ == '__main__':
    main()
