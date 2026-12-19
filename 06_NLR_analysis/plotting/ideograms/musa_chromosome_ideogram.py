#!/usr/bin/env python3
"""
Publication-quality chromosome ideogram visualization for Musa NLR loci.

Shows NLR loci distribution across chromosomes with homology to NLR proteins status
(TBLASTN hits) clearly distinguished.

Usage:
    python musa_chromosome_ideogram.py [--analysis-dir DIR] [--output-dir DIR]
"""

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, Rectangle
from matplotlib.lines import Line2D
from pathlib import Path
import argparse


# Chromosome sizes (in bp) - based on Musa genome assemblies
# MA: Musa acuminata DH Pahang v4, MB: Musa balbisiana PKW
# Sizes set to accommodate all NLR loci positions with padding
CHROMOSOME_SIZES = {
    'MA': {
        'chr01': 52_000_000, 'chr02': 40_000_000, 'chr03': 50_000_000,
        'chr04': 50_000_000, 'chr05': 45_000_000, 'chr06': 50_000_000,
        'chr07': 42_000_000, 'chr08': 52_000_000, 'chr09': 50_000_000,
        'chr10': 45_000_000, 'chr11': 40_000_000
    },
    'MB': {
        'Bchr01': 52_000_000, 'Bchr02': 40_000_000, 'Bchr03': 45_000_000,
        'Bchr04': 48_000_000, 'Bchr05': 45_000_000, 'Bchr06': 48_000_000,
        'Bchr07': 40_000_000, 'Bchr08': 48_000_000, 'Bchr09': 45_000_000,
        'Bchr10': 48_000_000, 'Bchr11': 40_000_000
    }
}


def load_nlr_data(analysis_dir: Path, genome: str) -> pd.DataFrame:
    """Load unique NLR loci for a genome from NLR_LOCI_master.tsv (or legacy unfiltered TSV)."""
    master_path = analysis_dir if analysis_dir.is_file() else analysis_dir / 'NLR_LOCI_master.tsv'
    if master_path.exists():
        df = pd.read_csv(master_path, sep='\t')
        df = df[df['genome'] == genome].copy()
        if 'redundant_NLR_loci_prediction' in df.columns:
            df = df[df['redundant_NLR_loci_prediction'] != True]
        df = df.rename(columns={
            'start': 'locus_start',
            'end': 'locus_end',
            'status': 'class_annot',
            'has_gene_overlap': 'has_protein_hits',
        })
        return df
    file_path = analysis_dir / f'NLR_loci_summary_unfiltered_{genome}.tsv'
    if not file_path.exists():
        raise FileNotFoundError(f'Neither {master_path} nor {file_path} found')
    return pd.read_csv(file_path, sep='\t')


def get_chromosome_order(genome: str) -> list:
    """Get ordered list of chromosomes for a genome."""
    if genome == 'MA':
        return [f'chr{i:02d}' for i in range(1, 12)]
    else:
        return [f'Bchr{i:02d}' for i in range(1, 12)]


def draw_chromosome(ax, x_start, y_pos, length, height=0.4, scale=1e-7):
    """Draw a stylized chromosome with rounded ends."""
    width = length * scale
    radius = height / 2

    # Main chromosome body - gradient effect using layered rectangles
    colors = ['#D4D4D4', '#E8E8E8', '#F5F5F5', '#E8E8E8', '#D4D4D4']
    n_layers = len(colors)
    layer_height = height / n_layers

    for i, color in enumerate(colors):
        y = y_pos - height/2 + i * layer_height
        rect = FancyBboxPatch(
            (x_start, y), width, layer_height,
            boxstyle=f"round,pad=0,rounding_size={radius/2}",
            facecolor=color, edgecolor='none'
        )
        ax.add_patch(rect)

    # Chromosome outline
    outline = FancyBboxPatch(
        (x_start, y_pos - height/2), width, height,
        boxstyle=f"round,pad=0,rounding_size={radius}",
        facecolor='none', edgecolor='#666666', linewidth=1.2
    )
    ax.add_patch(outline)

    return width


def plot_nlr_markers(ax, df, chrom, y_pos, scale=1e-7):
    """Plot NLR loci as markers on chromosome."""
    chrom_df = df[df['scaffold'] == chrom].copy()
    if chrom_df.empty:
        return 0, 0

    chrom_df['midpoint'] = (chrom_df['locus_start'] + chrom_df['locus_end']) / 2

    with_hits = chrom_df[chrom_df['has_protein_hits'] == True]
    without_hits = chrom_df[chrom_df['has_protein_hits'] == False]

    # Plot markers above chromosome for loci WITH protein hits
    for _, locus in with_hits.iterrows():
        x = locus['midpoint'] * scale
        # Vertical line from chromosome to marker
        ax.plot([x, x], [y_pos + 0.22, y_pos + 0.45], color='#2E86AB', linewidth=0.8, alpha=0.6)
        # Marker
        ax.scatter(x, y_pos + 0.48, c='#2E86AB', s=60, marker='o',
                   edgecolors='white', linewidths=0.5, zorder=10, alpha=0.9)

    # Plot markers below chromosome for loci WITHOUT protein hits (exceptions)
    # First, plot all markers
    exception_positions = []
    for _, locus in without_hits.iterrows():
        x = locus['midpoint'] * scale
        nlr_class = locus.get('nlr_class', 'N')
        exception_positions.append((x, nlr_class))
        # Vertical line from chromosome to marker
        ax.plot([x, x], [y_pos - 0.22, y_pos - 0.55], color='#E94F37', linewidth=0.8, alpha=0.6)
        # Marker
        ax.scatter(x, y_pos - 0.58, c='#E94F37', s=70, marker='s',
                   edgecolors='white', linewidths=0.5, zorder=10, alpha=0.9)

    # Group nearby labels by position (threshold: 0.3 in plot units = 3 Mb)
    if exception_positions:
        exception_positions.sort(key=lambda p: p[0])
        label_groups = []
        current_group = [exception_positions[0]]

        for pos, cls in exception_positions[1:]:
            last_pos, _ = current_group[-1]
            # If close enough, add to group (regardless of class)
            if pos - last_pos < 0.3:
                current_group.append((pos, cls))
            else:
                label_groups.append(current_group)
                current_group = [(pos, cls)]
        label_groups.append(current_group)

        # Plot labels for each group (on left side, stacked if different classes)
        for group in label_groups:
            # Use leftmost position in the group
            x = min(p[0] for p in group)

            # Get unique classes in order
            unique_classes = []
            for _, cls in group:
                if cls not in unique_classes:
                    unique_classes.append(cls)

            # Stack labels vertically if multiple different classes
            # Each label offset by 0.12 to avoid touching next chromosome
            for i, nlr_class in enumerate(unique_classes):
                y_offset = -0.58 - (i * 0.12)  # Stack downward
                ax.text(x - 0.12, y_pos + y_offset, nlr_class, fontsize=7, ha='right', va='center',
                        color='#E94F37', fontweight='bold', rotation=0)

    return len(with_hits), len(without_hits)


def create_dual_panel_ideogram(analysis_dir: Path, output_dir: Path, show_ratio: bool = True):
    """Create a dual-panel chromosome ideogram for MA and MB.

    Args:
        analysis_dir: Directory containing NLR summary TSV files
        output_dir: Output directory for figures
        show_ratio: If True, display with/without hit counts on right side of chromosomes
    """

    # Load data
    ma_data = load_nlr_data(analysis_dir, 'MA')
    mb_data = load_nlr_data(analysis_dir, 'MB')

    # Create figure
    fig, axes = plt.subplots(1, 2, figsize=(18, 12))
    scale = 1e-7

    totals = {'MA': {'with': 0, 'without': 0}, 'MB': {'with': 0, 'without': 0}}

    # =============== MA Panel (Left) ===============
    ax1 = axes[0]
    ax1.set_title(r'$\it{Musa}$ $\it{acuminata}$ (MA)' + '\nNLR Loci vs Homology to NLR Proteins',
                  fontsize=14, fontweight='bold', pad=15)

    ma_chroms = get_chromosome_order('MA')
    for i, chrom in enumerate(ma_chroms):
        y_pos = len(ma_chroms) - i
        chrom_size = CHROMOSOME_SIZES['MA'].get(chrom, 40_000_000)

        draw_chromosome(ax1, 0, y_pos, chrom_size, scale=scale)
        w, wo = plot_nlr_markers(ax1, ma_data, chrom, y_pos, scale)
        totals['MA']['with'] += w
        totals['MA']['without'] += wo

        # Chromosome label (format: Chr01, Chr02, etc.)
        label = chrom.replace('chr', 'Chr')
        ax1.text(-0.5, y_pos, label, fontsize=10, ha='right', va='center', fontweight='bold')

        # Count labels on right (with hits / without hits) - only if show_ratio is True
        if show_ratio and (w > 0 or wo > 0):
            ax1.text(5.5, y_pos, f'{w}/{wo}', fontsize=9, ha='left', va='center',
                     color='#444444', fontstyle='italic')

    # Adjust x-limits based on whether ratio is shown (extended left margin for Chr labels)
    ax1.set_xlim(-0.9, 5.8 if show_ratio else 5.3)
    ax1.set_ylim(0, len(ma_chroms) + 1.5)
    ax1.set_xlabel('Position (Mb)', fontsize=12, loc='left')
    ax1.set_xticks([0, 1, 2, 3, 4, 5])
    ax1.set_xticklabels(['0', '10', '20', '30', '40', '50'])
    ax1.tick_params(axis='x', pad=2)  # default ~4, smaller = labels closer to axis
    ax1.set_yticks([])
    for spine in ['left', 'top', 'right']:
        ax1.spines[spine].set_visible(False)

    # Summary box
    ax1.text(0.02, 0.98, f"Total: {totals['MA']['with'] + totals['MA']['without']} loci\n"
             f"With TBLASTN hits: {totals['MA']['with']}\n"
             f"Without hits: {totals['MA']['without']}",
             transform=ax1.transAxes, fontsize=10, va='top',
             bbox=dict(boxstyle='round,pad=0.4', facecolor='white', edgecolor='#CCCCCC', alpha=0.95))

    # =============== MB Panel (Right) ===============
    ax2 = axes[1]
    ax2.set_title(r'$\it{Musa}$ $\it{balbisiana}$ (MB)' + '\nNLR Loci vs Homology to NLR Proteins',
                  fontsize=14, fontweight='bold', pad=15)

    mb_chroms = get_chromosome_order('MB')
    for i, chrom in enumerate(mb_chroms):
        y_pos = len(mb_chroms) - i
        chrom_size = CHROMOSOME_SIZES['MB'].get(chrom, 40_000_000)

        draw_chromosome(ax2, 0, y_pos, chrom_size, scale=scale)
        w, wo = plot_nlr_markers(ax2, mb_data, chrom, y_pos, scale)
        totals['MB']['with'] += w
        totals['MB']['without'] += wo

        # Chromosome label (format: Chr01, Chr02, etc.)
        label = chrom.replace('Bchr', 'Chr')
        ax2.text(-0.5, y_pos, label, fontsize=10, ha='right', va='center', fontweight='bold')

        # Count labels on right (with hits / without hits) - only if show_ratio is True
        if show_ratio and (w > 0 or wo > 0):
            ax2.text(5.5, y_pos, f'{w}/{wo}', fontsize=9, ha='left', va='center',
                     color='#444444', fontstyle='italic')

    # Adjust x-limits based on whether ratio is shown (extended left margin for Chr labels)
    ax2.set_xlim(-0.9, 5.8 if show_ratio else 5.3)
    ax2.set_ylim(0, len(mb_chroms) + 1.5)
    ax2.set_xlabel('Position (Mb)', fontsize=12, loc='right')
    ax2.set_xticks([0, 1, 2, 3, 4, 5])
    ax2.set_xticklabels(['0', '10', '20', '30', '40', '50'])
    ax2.tick_params(axis='x')
    ax2.set_yticks([])
    for spine in ['left', 'top', 'right']:
        ax2.spines[spine].set_visible(False)

    # Summary box
    ax2.text(0.02, 0.98, f"Total: {totals['MB']['with'] + totals['MB']['without']} loci\n"
             f"With TBLASTN hits: {totals['MB']['with']}\n"
             f"Without hits: {totals['MB']['without']}",
             transform=ax2.transAxes, fontsize=10, va='top',
             bbox=dict(boxstyle='round,pad=0.4', facecolor='white', edgecolor='#CCCCCC', alpha=0.95))

    # =============== Shared Legend ===============
    legend_elements = [
        Line2D([0], [0], marker='o', color='w', markerfacecolor='#2E86AB',
               markersize=10, label='NLR loci WITH homology to NLR proteins'),
        Line2D([0], [0], marker='s', color='w', markerfacecolor='#E94F37',
               markersize=10, label='NLR loci WITHOUT homology to NLR proteins'),
    ]
    fig.legend(handles=legend_elements, loc='lower center', ncol=2,
               fontsize=11, frameon=True, fancybox=True,
               bbox_to_anchor=(0.5, 0.05))

    plt.tight_layout()
    plt.subplots_adjust(bottom=0.13, wspace=0.05)

    # Save with different filename based on show_ratio
    suffix = '' if show_ratio else '_no_ratio'
    output_path = output_dir / f'Musa_NLR_chromosome_ideogram{suffix}.png'
    fig.savefig(output_path, dpi=300, facecolor='white')
    print(f"Saved: {output_path}")

    pdf_path = output_path.with_suffix('.pdf')
    fig.savefig(pdf_path, facecolor='white')
    print(f"Saved: {pdf_path}")

    plt.close()

    return ma_data, mb_data, totals


def create_stacked_bar_chart(ma_data, mb_data, output_dir: Path):
    """Create a stacked bar chart comparing NLR loci counts across chromosomes."""

    fig, ax = plt.subplots(figsize=(14, 6))

    # Prepare data
    ma_chroms = get_chromosome_order('MA')
    mb_chroms = get_chromosome_order('MB')

    ma_with = [len(ma_data[(ma_data['scaffold'] == c) & (ma_data['has_protein_hits'] == True)]) for c in ma_chroms]
    ma_without = [len(ma_data[(ma_data['scaffold'] == c) & (ma_data['has_protein_hits'] == False)]) for c in ma_chroms]
    mb_with = [len(mb_data[(mb_data['scaffold'] == c) & (mb_data['has_protein_hits'] == True)]) for c in mb_chroms]
    mb_without = [len(mb_data[(mb_data['scaffold'] == c) & (mb_data['has_protein_hits'] == False)]) for c in mb_chroms]

    x = np.arange(11)
    width = 0.35

    # MA bars
    bars1 = ax.bar(x - width/2, ma_with, width, label='MA - With hits', color='#2E86AB', edgecolor='white')
    bars2 = ax.bar(x - width/2, ma_without, width, bottom=ma_with, label='MA - Without hits',
                   color='#2E86AB', alpha=0.4, edgecolor='white', hatch='///')

    # MB bars
    bars3 = ax.bar(x + width/2, mb_with, width, label='MB - With hits', color='#E94F37', edgecolor='white')
    bars4 = ax.bar(x + width/2, mb_without, width, bottom=mb_with, label='MB - Without hits',
                   color='#E94F37', alpha=0.4, edgecolor='white', hatch='///')

    ax.set_xlabel('Chromosome', fontsize=12)
    ax.set_ylabel('Number of NLR Loci', fontsize=12)
    ax.set_title('NLR Loci Distribution: MA vs MB by Chromosome', fontsize=14, fontweight='bold')
    ax.set_xticks(x)
    ax.set_xticklabels([str(i+1) for i in range(11)])
    ax.legend(loc='upper right', frameon=True, fancybox=True)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    # Add grid
    ax.yaxis.grid(True, linestyle='--', alpha=0.3)
    ax.set_axisbelow(True)

    plt.tight_layout()

    output_path = output_dir / 'Musa_NLR_chromosome_barplot.png'
    fig.savefig(output_path, dpi=300, facecolor='white')
    print(f"Saved: {output_path}")

    pdf_path = output_path.with_suffix('.pdf')
    fig.savefig(pdf_path, facecolor='white')
    print(f"Saved: {pdf_path}")

    plt.close()


def create_summary_table(ma_data, mb_data, output_dir: Path):
    """Generate summary statistics CSV."""

    rows = []
    for genome, data, chroms in [('MA', ma_data, get_chromosome_order('MA')),
                                   ('MB', mb_data, get_chromosome_order('MB'))]:
        for chrom in chroms:
            chrom_df = data[data['scaffold'] == chrom]
            rows.append({
                'genome': genome,
                'chromosome': chrom,
                'total_loci': len(chrom_df),
                'with_tblastn_hits': len(chrom_df[chrom_df['has_protein_hits'] == True]),
                'without_tblastn_hits': len(chrom_df[chrom_df['has_protein_hits'] == False]),
                'complete': len(chrom_df[chrom_df['class_annot'] == 'complete']),
                'pseudogene': len(chrom_df[chrom_df['class_annot'].str.contains('pseudogene', na=False)]),
                'CNL': len(chrom_df[chrom_df['nlr_class'] == 'CNL']),
                'TNL': len(chrom_df[chrom_df['nlr_class'] == 'TNL']),
            })

    df = pd.DataFrame(rows)
    output_path = output_dir / 'Musa_NLR_chromosome_distribution.csv'
    df.to_csv(output_path, index=False)
    print(f"Saved: {output_path}")

    # Print summary
    print("\n" + "="*70)
    print("NLR LOCI DISTRIBUTION BY CHROMOSOME")
    print("="*70)
    print(df.to_string(index=False))

    return df


def main():
    parser = argparse.ArgumentParser(description='Create Musa NLR chromosome visualizations')
    default_out = Path(__file__).resolve().parent.parent.parent / 'output'
    parser.add_argument('--analysis-dir', type=str, default=str(default_out),
                        help='Directory (or NLR_LOCI_master.tsv path) containing pipeline outputs')
    parser.add_argument('--output-dir', type=str, default=str(default_out / 'figures'),
                        help='Output directory for ideogram figures')
    args = parser.parse_args()

    analysis_dir = Path(args.analysis_dir)
    output_dir = Path(args.output_dir)

    if not analysis_dir.exists():
        raise FileNotFoundError(f'Analysis input not found: {analysis_dir}')
    output_dir.mkdir(parents=True, exist_ok=True)

    print("Creating Musa NLR chromosome visualizations...")
    print("="*50)

    # Create main ideogram WITH ratio counts
    print("\n[1/4] Creating ideogram WITH ratio display...")
    ma_data, mb_data, totals = create_dual_panel_ideogram(analysis_dir, output_dir, show_ratio=True)

    # Create ideogram WITHOUT ratio counts
    print("\n[2/4] Creating ideogram WITHOUT ratio display...")
    create_dual_panel_ideogram(analysis_dir, output_dir, show_ratio=False)

    # Create comparison bar chart
    print("\n[3/4] Creating stacked bar chart...")
    create_stacked_bar_chart(ma_data, mb_data, output_dir)

    # Create summary table
    print("\n[4/4] Creating summary table...")
    create_summary_table(ma_data, mb_data, output_dir)

    print("\n" + "="*50)
    print("Summary:")
    print(f"  MA: {totals['MA']['with']} with hits, {totals['MA']['without']} without")
    print(f"  MB: {totals['MB']['with']} with hits, {totals['MB']['without']} without")
    print("="*50)
    print("Done!")


if __name__ == "__main__":
    main()
