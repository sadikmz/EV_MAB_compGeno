#!/usr/bin/env python3
"""
Publication-quality scaffold ideogram visualization for Ensete ventricosum NLR loci.

Shows NLR loci distribution across scaffolds with homology to NLR proteins status
(TBLASTN hits) clearly distinguished. Uses scaffolds ordered by NLR count.

Usage:
    python enset_chromosome_ideogram.py [--analysis-dir DIR] [--output-dir DIR]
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


def load_nlr_data(analysis_dir: Path, cultivar: str) -> pd.DataFrame:
    """Load unique NLR loci for an enset landrace from NLR_LOCI_master.tsv (or legacy unfiltered TSV)."""
    master_path = analysis_dir if analysis_dir.is_file() else analysis_dir / 'NLR_LOCI_master.tsv'
    if master_path.exists():
        genome_key = cultivar.lower().replace('ev_', 'EV_')
        df = pd.read_csv(master_path, sep='\t')
        df = df[df['genome'] == genome_key].copy()
        if 'redundant_NLR_loci_prediction' in df.columns:
            df = df[df['redundant_NLR_loci_prediction'] != True]
        df = df.rename(columns={
            'start': 'locus_start',
            'end': 'locus_end',
            'status': 'class_annot',
            'has_gene_overlap': 'has_protein_hits',
        })
        return df
    file_path = analysis_dir / f'NLR_loci_summary_unfiltered_{cultivar}.tsv'
    if not file_path.exists():
        raise FileNotFoundError(f'Neither {master_path} nor {file_path} found')
    return pd.read_csv(file_path, sep='\t')


def get_scaffold_sizes(df: pd.DataFrame) -> dict:
    """Estimate scaffold sizes from NLR loci positions (with padding)."""
    sizes = {}
    for scaffold in df['scaffold'].unique():
        scaffold_df = df[df['scaffold'] == scaffold]
        max_pos = scaffold_df['locus_end'].max()
        # Add 20% padding
        sizes[scaffold] = int(max_pos * 1.2)
    return sizes


def get_top_scaffolds(df: pd.DataFrame, top_n: int = 15) -> list:
    """Get scaffolds ordered by NLR loci count."""
    counts = df['scaffold'].value_counts()
    return list(counts.head(top_n).index)


def get_mixed_scaffolds(df: pd.DataFrame) -> list:
    """Get scaffolds that have BOTH types (with AND without homology to NLR proteins)."""
    mixed = []
    for scaffold in df['scaffold'].unique():
        scaffold_df = df[df['scaffold'] == scaffold]
        has_with = (scaffold_df['has_protein_hits'] == True).any()
        has_without = (scaffold_df['has_protein_hits'] == False).any()
        if has_with and has_without:
            mixed.append(scaffold)

    # Sort by total NLR count
    counts = df[df['scaffold'].isin(mixed)]['scaffold'].value_counts()
    return list(counts.index)


def get_priority_scaffolds(df: pd.DataFrame, sizes: dict, min_total: int = 11) -> list:
    """Get scaffolds prioritizing mixed types, then largest scaffolds.

    Returns scaffolds with both hit types first, then adds largest scaffolds
    until reaching min_total scaffolds.
    Final list is sorted by scaffold size (largest to smallest).
    """
    # First: scaffolds with both types (mixed)
    mixed = []
    for scaffold in df['scaffold'].unique():
        scaffold_df = df[df['scaffold'] == scaffold]
        has_with = (scaffold_df['has_protein_hits'] == True).any()
        has_without = (scaffold_df['has_protein_hits'] == False).any()
        if has_with and has_without:
            mixed.append(scaffold)

    # Get all scaffolds sorted by size (largest first)
    all_by_size = sorted(df['scaffold'].unique(), key=lambda s: sizes.get(s, 0), reverse=True)

    # Start with mixed scaffolds
    result = mixed.copy()

    # Add largest scaffolds until we reach min_total
    for scaffold in all_by_size:
        if scaffold not in result:
            result.append(scaffold)
        if len(result) >= min_total:
            break

    # Sort final list by scaffold size (largest to smallest)
    result.sort(key=lambda s: sizes.get(s, 0), reverse=True)
    return result


def simplify_scaffold_name(name: str) -> str:
    """Simplify scaffold name for display."""
    if name.startswith('JTFG02'):
        # Bedadeti format: JTFG02000086.1 -> Scf086
        num = name.replace('JTFG02', '').replace('.1', '')
        return f"Scf{int(num):03d}"
    elif name.startswith('Contig_'):
        # Mazia format: Contig_1023 -> Ctg1023
        num = name.replace('Contig_', '')
        return f"Ctg{num}"
    return name[:10]


def draw_scaffold(ax, x_start, y_pos, length, height=0.4, scale=1e-5):
    """Draw a stylized scaffold with rounded ends."""
    width = length * scale
    radius = height / 2

    # Main scaffold body - gradient effect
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

    # Scaffold outline
    outline = FancyBboxPatch(
        (x_start, y_pos - height/2), width, height,
        boxstyle=f"round,pad=0,rounding_size={radius}",
        facecolor='none', edgecolor='#666666', linewidth=1.2
    )
    ax.add_patch(outline)

    return width


def plot_nlr_markers(ax, df, scaffold, y_pos, scale=1e-5):
    """Plot NLR loci as markers on scaffold."""
    scaffold_df = df[df['scaffold'] == scaffold].copy()
    if scaffold_df.empty:
        return 0, 0

    scaffold_df['midpoint'] = (scaffold_df['locus_start'] + scaffold_df['locus_end']) / 2

    with_hits = scaffold_df[scaffold_df['has_protein_hits'] == True]
    without_hits = scaffold_df[scaffold_df['has_protein_hits'] == False]

    # Plot markers above scaffold for loci WITH protein hits
    for _, locus in with_hits.iterrows():
        x = locus['midpoint'] * scale
        ax.plot([x, x], [y_pos + 0.22, y_pos + 0.45], color='#2E86AB', linewidth=0.8, alpha=0.6)
        ax.scatter(x, y_pos + 0.48, c='#2E86AB', s=60, marker='o',
                   edgecolors='white', linewidths=0.5, zorder=10, alpha=0.9)

    # Plot markers below scaffold for loci WITHOUT protein hits (exceptions)
    exception_positions = []
    for _, locus in without_hits.iterrows():
        x = locus['midpoint'] * scale
        nlr_class = locus.get('nlr_class', 'N')
        exception_positions.append((x, nlr_class))
        ax.plot([x, x], [y_pos - 0.22, y_pos - 0.55], color='#E94F37', linewidth=0.8, alpha=0.6)
        ax.scatter(x, y_pos - 0.58, c='#E94F37', s=70, marker='s',
                   edgecolors='white', linewidths=0.5, zorder=10, alpha=0.9)

    # Group nearby labels
    if exception_positions:
        exception_positions.sort(key=lambda p: p[0])
        label_groups = []
        current_group = [exception_positions[0]]

        for pos, cls in exception_positions[1:]:
            last_pos, _ = current_group[-1]
            if pos - last_pos < 0.3:
                current_group.append((pos, cls))
            else:
                label_groups.append(current_group)
                current_group = [(pos, cls)]
        label_groups.append(current_group)

        # Plot labels
        for group in label_groups:
            x = min(p[0] for p in group)
            unique_classes = []
            for _, cls in group:
                if cls not in unique_classes:
                    unique_classes.append(cls)

            for i, nlr_class in enumerate(unique_classes):
                y_offset = -0.58 - (i * 0.12)
                ax.text(x - 0.08, y_pos + y_offset, nlr_class, fontsize=7, ha='right', va='center',
                        color='#E94F37', fontweight='bold', rotation=0)

    return len(with_hits), len(without_hits)


def create_dual_panel_ideogram(analysis_dir: Path, output_dir: Path,
                                show_ratio: bool = True, top_n: int = 15):
    """Create a dual-panel scaffold ideogram for Bedadeti and Mazia."""

    # Load data
    bedadeti_data = load_nlr_data(analysis_dir, 'EV_Bedadeti')
    mazia_data = load_nlr_data(analysis_dir, 'EV_Mazia')

    # Get scaffold sizes first (needed for sorting)
    bedadeti_sizes = get_scaffold_sizes(bedadeti_data)
    mazia_sizes = get_scaffold_sizes(mazia_data)

    # Get priority scaffolds: mixed types first, then largest scaffolds (11 total)
    bedadeti_scaffolds = get_priority_scaffolds(bedadeti_data, bedadeti_sizes, min_total=11)
    mazia_scaffolds = get_priority_scaffolds(mazia_data, mazia_sizes, min_total=11)

    # Create figure - adjust size based on number of scaffolds
    max_scaffolds = max(len(bedadeti_scaffolds), len(mazia_scaffolds))
    fig_height = max(8, max_scaffolds * 0.8)  # Scale height with scaffold count
    fig_width = 16  # Narrower figure
    fig, axes = plt.subplots(1, 2, figsize=(fig_width, fig_height))

    # Calculate scale based on longest scaffold in each panel
    bedadeti_max_size = max(bedadeti_sizes.get(s, 100000) for s in bedadeti_scaffolds) if bedadeti_scaffolds else 100000
    mazia_max_size = max(mazia_sizes.get(s, 100000) for s in mazia_scaffolds) if mazia_scaffolds else 100000

    totals = {'Bedadeti': {'with': 0, 'without': 0}, 'Mazia': {'with': 0, 'without': 0}}

    # =============== Mazia Panel (Left) ===============
    ax1 = axes[0]
    ax1.set_title(r'$\it{Ensete}$ $\it{ventricosum}$ cv. Mazia' + '\nNLR Loci vs Homology to NLR Proteins',
                  fontsize=14, fontweight='bold', pad=15)

    # Scale for Mazia: normalize to max scaffold size -> 4 units width
    mazia_scale = 4.0 / mazia_max_size

    for i, scaffold in enumerate(mazia_scaffolds):
        y_pos = len(mazia_scaffolds) - i
        scaffold_size = mazia_sizes.get(scaffold, 100000)

        draw_scaffold(ax1, 0, y_pos, scaffold_size, scale=mazia_scale)
        w, wo = plot_nlr_markers(ax1, mazia_data, scaffold, y_pos, mazia_scale)
        totals['Mazia']['with'] += w
        totals['Mazia']['without'] += wo

        # Scaffold label (full name)
        ax1.text(-0.15, y_pos, scaffold, fontsize=8, ha='right', va='center', fontweight='bold')

        # Count labels on right
        if show_ratio and (w > 0 or wo > 0):
            ax1.text(4.5, y_pos, f'{w}/{wo}', fontsize=9, ha='left', va='center',
                     color='#444444', fontstyle='italic')

    ax1.set_xlim(-0.7, 5.0 if show_ratio else 4.5)
    ax1.set_ylim(0, len(mazia_scaffolds) + 1.5)
    ax1.set_xlabel('Position (kb)', fontsize=12)
    # Dynamic x-axis labels based on max scaffold size
    mazia_kb = mazia_max_size / 1000
    ax1.set_xticks([0, 1, 2, 3, 4])
    ax1.set_xticklabels(['0', f'{int(mazia_kb/4)}', f'{int(mazia_kb/2)}',
                         f'{int(3*mazia_kb/4)}', f'{int(mazia_kb)}'])
    ax1.set_yticks([])
    for spine in ['left', 'top', 'right']:
        ax1.spines[spine].set_visible(False)

    # Summary box - aligned to left with scaffold names
    total_with = len(mazia_data[mazia_data['has_protein_hits'] == True])
    total_without = len(mazia_data[mazia_data['has_protein_hits'] == False])
    shown_loci = len(mazia_data[mazia_data['scaffold'].isin(mazia_scaffolds)])
    ax1.text(-0.6, len(mazia_scaffolds) + 1.2, f"Top {len(mazia_scaffolds)} contigs\n"
             f"({shown_loci} of {len(mazia_data)} loci)\n"
             f"With hits: {total_with} | Without: {total_without}",
             fontsize=9, va='top', ha='left',
             bbox=dict(boxstyle='round,pad=0.3', facecolor='white', edgecolor='#CCCCCC', alpha=0.95))

    # =============== Bedadeti Panel (Right) ===============
    ax2 = axes[1]
    ax2.set_title(r'$\it{Ensete}$ $\it{ventricosum}$ cv. Bedadeti' + '\nNLR Loci vs Homology to NLR Proteins',
                  fontsize=14, fontweight='bold', pad=15)

    # Scale for Bedadeti: normalize to max scaffold size -> 4 units width
    bedadeti_scale = 4.0 / bedadeti_max_size

    for i, scaffold in enumerate(bedadeti_scaffolds):
        y_pos = len(bedadeti_scaffolds) - i
        scaffold_size = bedadeti_sizes.get(scaffold, 100000)

        draw_scaffold(ax2, 0, y_pos, scaffold_size, scale=bedadeti_scale)
        w, wo = plot_nlr_markers(ax2, bedadeti_data, scaffold, y_pos, bedadeti_scale)
        totals['Bedadeti']['with'] += w
        totals['Bedadeti']['without'] += wo

        # Scaffold label (full name)
        ax2.text(-0.15, y_pos, scaffold, fontsize=8, ha='right', va='center', fontweight='bold')

        # Count labels on right
        if show_ratio and (w > 0 or wo > 0):
            ax2.text(4.5, y_pos, f'{w}/{wo}', fontsize=9, ha='left', va='center',
                     color='#444444', fontstyle='italic')

    ax2.set_xlim(-0.7, 5.0 if show_ratio else 4.5)
    ax2.set_ylim(0, len(bedadeti_scaffolds) + 1.5)
    ax2.set_xlabel('Position (kb)', fontsize=12)
    # Dynamic x-axis labels based on max scaffold size
    bedadeti_kb = bedadeti_max_size / 1000
    ax2.set_xticks([0, 1, 2, 3, 4])
    ax2.set_xticklabels(['0', f'{int(bedadeti_kb/4)}', f'{int(bedadeti_kb/2)}',
                         f'{int(3*bedadeti_kb/4)}', f'{int(bedadeti_kb)}'])
    ax2.set_yticks([])
    for spine in ['left', 'top', 'right']:
        ax2.spines[spine].set_visible(False)

    # Summary box - aligned to left with scaffold names
    total_with = len(bedadeti_data[bedadeti_data['has_protein_hits'] == True])
    total_without = len(bedadeti_data[bedadeti_data['has_protein_hits'] == False])
    shown_loci = len(bedadeti_data[bedadeti_data['scaffold'].isin(bedadeti_scaffolds)])
    ax2.text(-1.1, len(bedadeti_scaffolds) + 1.2, f"Top {len(bedadeti_scaffolds)} scaffolds\n"
             f"({shown_loci} of {len(bedadeti_data)} loci)\n"
             f"With hits: {total_with} | Without: {total_without}",
             fontsize=9, va='top', ha='left',
             bbox=dict(boxstyle='round,pad=0.3', facecolor='white', edgecolor='#CCCCCC', alpha=0.95))

    # =============== Shared Legend ===============
    legend_elements = [
        Line2D([0], [0], marker='o', color='w', markerfacecolor='#2E86AB',
               markersize=10, label='NLR loci WITH homology to NLR proteins'),
        Line2D([0], [0], marker='s', color='w', markerfacecolor='#E94F37',
               markersize=10, label='NLR loci WITHOUT homology to NLR proteins'),
    ]
    fig.legend(handles=legend_elements, loc='lower center', ncol=1,
               fontsize=9, frameon=True, fancybox=True,
               bbox_to_anchor=(0.315, 0.2))

    plt.tight_layout()
    plt.subplots_adjust(bottom=0.1, wspace=0.05)

    # Save
    suffix = '' if show_ratio else '_no_ratio'
    output_path = output_dir / f'Enset_NLR_scaffold_ideogram{suffix}.png'
    fig.savefig(output_path, dpi=300, bbox_inches='tight', facecolor='white')
    print(f"Saved: {output_path}")

    pdf_path = output_path.with_suffix('.pdf')
    fig.savefig(pdf_path, bbox_inches='tight', facecolor='white')
    print(f"Saved: {pdf_path}")

    plt.close()

    return bedadeti_data, mazia_data, totals


def create_summary_table(bedadeti_data: pd.DataFrame, mazia_data: pd.DataFrame,
                          output_dir: Path):
    """Generate scaffold-level summary statistics CSV."""

    rows = []
    for cultivar, data in [('EV_Bedadeti', bedadeti_data), ('EV_Mazia', mazia_data)]:
        for scaffold in data['scaffold'].unique():
            scaffold_df = data[data['scaffold'] == scaffold]
            rows.append({
                'cultivar': cultivar,
                'scaffold': scaffold,
                'total_loci': len(scaffold_df),
                'with_tblastn_hits': len(scaffold_df[scaffold_df['has_protein_hits'] == True]),
                'without_tblastn_hits': len(scaffold_df[scaffold_df['has_protein_hits'] == False]),
                'complete': len(scaffold_df[scaffold_df['class_annot'] == 'complete']),
                'pseudogene': len(scaffold_df[scaffold_df['class_annot'].str.contains('pseudogene', na=False)]),
                'CNL': len(scaffold_df[scaffold_df['nlr_class'] == 'CNL']),
                'TNL': len(scaffold_df[scaffold_df['nlr_class'] == 'TNL']),
            })

    df = pd.DataFrame(rows)
    df = df.sort_values(['cultivar', 'total_loci'], ascending=[True, False])
    output_path = output_dir / 'Enset_NLR_scaffold_distribution.csv'
    df.to_csv(output_path, index=False)
    print(f"Saved: {output_path}")

    return df


def main():
    parser = argparse.ArgumentParser(description='Create Enset NLR scaffold ideogram')
    default_out = Path(__file__).resolve().parent.parent.parent / 'output'
    parser.add_argument('--analysis-dir', type=str, default=str(default_out),
                        help='Directory (or NLR_LOCI_master.tsv path) containing pipeline outputs')
    parser.add_argument('--output-dir', type=str, default=str(default_out / 'figures'),
                        help='Output directory for ideogram figures')
    parser.add_argument('--top-n', type=int, default=100,
                        help='Number of top scaffolds to display (default: 100 = all)')
    args = parser.parse_args()

    analysis_dir = Path(args.analysis_dir)
    output_dir = Path(args.output_dir)

    if not analysis_dir.exists():
        raise FileNotFoundError(f'Analysis input not found: {analysis_dir}')
    output_dir.mkdir(parents=True, exist_ok=True)

    print("Creating Ensete ventricosum NLR scaffold ideogram...")
    print("="*50)

    # Create ideogram WITH ratio counts
    print("\n[1/3] Creating ideogram WITH ratio display...")
    bedadeti_data, mazia_data, totals = create_dual_panel_ideogram(
        analysis_dir, output_dir, show_ratio=True, top_n=args.top_n)

    # Create ideogram WITHOUT ratio counts
    print("\n[2/3] Creating ideogram WITHOUT ratio display...")
    create_dual_panel_ideogram(analysis_dir, output_dir, show_ratio=False, top_n=args.top_n)

    # Create summary table
    print("\n[3/3] Creating summary table...")
    create_summary_table(bedadeti_data, mazia_data, output_dir)

    print("\n" + "="*50)
    print("Summary (top scaffolds shown):")
    print(f"  Bedadeti: {totals['Bedadeti']['with']} with hits, {totals['Bedadeti']['without']} without")
    print(f"  Mazia: {totals['Mazia']['with']} with hits, {totals['Mazia']['without']} without")
    print("="*50)
    print("Done!")


if __name__ == "__main__":
    main()
