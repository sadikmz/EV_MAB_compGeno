#!/usr/bin/env python3
"""
Plotting module for NLR cross-genome analysis.

This module provides publication-quality visualizations for:
- NLR class distribution (stacked bar charts)
- Chromosome/scaffold ideograms
- DR classification summaries

"""

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, FancyBboxPatch
from matplotlib.lines import Line2D
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from config import GENOMES, OUTPUT_DIR

# =============================================================================
# COLOR PALETTES
# =============================================================================

# Colorblind-friendly palette for NLR classes
NLR_COLORS = {
    # Core NLR classes (present in most analyses)
    'CNL': '#FFFFB3',    # Light yellow (coiled-coil NBS-LRR)
    'TNL': '#332288',    # Dark indigo (TIR NBS-LRR)
    'RNL': '#B3DE69',    # Light green (RPW8 NBS-LRR)
    'NL': '#FB8072',     # Salmon/coral (NBS-LRR only)
    'N': '#BC80BD',      # Purple (NBS only)
    # Partial domain classes
    'CN': '#8DD3C7',     # Teal (CC-NBS)
    'TN': '#80B1D3',     # Light blue (TIR-NBS)
    'RN': '#FDB462',     # Orange (RPW8-NBS)
    # Complex/rare classes
    'TCN': '#BEBADA',    # Light purple
    'TCNL': '#E69F00',   # Golden orange
    'C': '#CCEBC5',      # Pale green
    'T': '#FFED6F',      # Bright yellow
    'Other': '#999999',  # Gray
}

# Default genome display names (can be overridden via config or function parameters)
# This is a flexible mapping - add your own genome names as needed
DEFAULT_GENOME_DISPLAY_NAMES = {}

# Try to load from config if available
try:
    from config import GENOMES
    # Auto-generate display names from config
    for genome_id, genome_config in GENOMES.items():
        species = genome_config.get('species_name', genome_id)
        landrace = genome_config.get('landrace')
        if landrace:
            DEFAULT_GENOME_DISPLAY_NAMES[genome_id] = f"{genome_id.split('_')[0]} ({landrace})"
        else:
            DEFAULT_GENOME_DISPLAY_NAMES[genome_id] = genome_id
except ImportError:
    pass


def get_genome_order(genomes: list = None, display_names: dict = None) -> list:
    """
    Get genome display order from data or config.

    Args:
        genomes: List of genome names from data
        display_names: Optional custom display name mapping

    Returns:
        Ordered list of genome display names
    """
    if genomes is None:
        try:
            from config import GENOMES
            genomes = list(GENOMES.keys())
        except ImportError:
            return []

    names = display_names or DEFAULT_GENOME_DISPLAY_NAMES
    return [names.get(g, g) for g in genomes]

# Ideogram marker colors
IDEOGRAM_COLORS = {
    'with_hits': '#2E86AB',      # Blue for loci with protein hits
    'without_hits': '#E94F37',   # Red for loci without protein hits
}


# =============================================================================
# NLR CLASS BAR PLOTS
# =============================================================================

def plot_nlr_class_distribution(
    data: pd.DataFrame,
    output_path: Path,
    genome_col: str = 'genome',
    nlr_class_col: str = 'nlr_class',
    title: str = None,
    xlabel: str = 'Number of NLR loci',
    min_label_count: int = 5,
    figsize: Tuple[float, float] = (8, 4),
    formats: List[str] = ['png', 'pdf'],
    genome_order: List[str] = None,
    display_names: Dict[str, str] = None
) -> None:
    """
    Create horizontal stacked bar chart of NLR class distribution.

    Args:
        data: DataFrame with genome and nlr_class columns
        output_path: Output file path (without extension)
        genome_col: Column name for genome/species
        nlr_class_col: Column name for NLR class
        title: Optional figure title
        xlabel: X-axis label
        min_label_count: Minimum count to show label on bar segment
        figsize: Figure dimensions
        formats: List of output formats
        genome_order: Optional custom genome ordering (default: alphabetical)
        display_names: Optional custom genome display names
    """
    # Standardize genome names and exclude redundant duplicate coordinate calls if flagged
    df = data.copy()
    if 'redundant_NLR_loci_prediction' in df.columns:
        df = df[df['redundant_NLR_loci_prediction'] != True]
    names = display_names or DEFAULT_GENOME_DISPLAY_NAMES
    df[genome_col] = df[genome_col].replace(names)

    # Get counts by genome and class
    counts = df.groupby([genome_col, nlr_class_col]).size().reset_index(name='count')

    # Get unique classes and order (CNL first, then alphabetical)
    all_classes = sorted(counts[nlr_class_col].unique())
    class_order = ['CNL'] + [c for c in all_classes if c != 'CNL']
    class_order = [c for c in class_order if c in all_classes]

    # Determine genome order (use provided or derive from data)
    if genome_order:
        genome_order = [names.get(g, g) for g in genome_order if names.get(g, g) in counts[genome_col].unique()]
    else:
        genome_order = sorted(counts[genome_col].unique())

    # Create figure
    fig, ax = plt.subplots(figsize=figsize)
    y_pos = np.arange(len(genome_order))
    bar_height = 0.85

    # Build stacked bars
    left = np.zeros(len(genome_order))
    for nlr_class in class_order:
        values = []
        for genome in genome_order:
            val = counts[(counts[genome_col] == genome) &
                        (counts[nlr_class_col] == nlr_class)]['count'].sum()
            values.append(val)
        values = np.array(values)

        color = NLR_COLORS.get(nlr_class, '#999999')
        ax.barh(y_pos, values, bar_height, left=left,
               label=nlr_class, color=color, edgecolor='white', linewidth=0.5)

        # Add count labels for large segments
        for i, (val, left_val) in enumerate(zip(values, left)):
            if val >= min_label_count:
                x_pos = left_val + val / 2
                ax.text(x_pos, i, str(int(val)), ha='center', va='center',
                       fontsize=9, fontweight='bold', color='#333333')

        left += values

    # Add total counts at end of bars
    for i, total in enumerate(left):
        ax.text(total + max(left) * 0.02, i, f'n={int(total)}',
               ha='left', va='center', fontsize=10, fontweight='bold', color='#333333')

    # Formatting
    ax.set_yticks(y_pos)
    ax.set_yticklabels(genome_order, fontsize=11, fontweight='bold')
    ax.set_xlabel(xlabel, fontsize=11, fontweight='bold')
    if title:
        ax.set_title(title, fontsize=14, fontweight='bold', loc='left', pad=10)
    ax.set_xlim(0, max(left) * 1.15)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_visible(False)
    ax.tick_params(left=False, axis='x', labelsize=10)

    # Legend
    legend_elements = [Patch(facecolor=NLR_COLORS.get(cls, '#999999'),
                            edgecolor='#666666', linewidth=0.5, label=cls)
                      for cls in class_order]
    ax.legend(handles=legend_elements, loc='upper right',
             ncol=min(4, len(class_order)), frameon=False, fontsize=9,
             title='NLR class', title_fontproperties={'weight': 'bold', 'size': 10})

    plt.tight_layout()

    # Save in multiple formats
    output_path = Path(output_path)
    for fmt in formats:
        fig.savefig(output_path.with_suffix(f'.{fmt}'), dpi=300, bbox_inches='tight',
                   facecolor='white', edgecolor='none')
        print(f"Saved: {output_path.with_suffix(f'.{fmt}')}")

    plt.close()


def plot_dual_panel_nlr_comparison(
    genomic_data: pd.DataFrame,
    protein_data: pd.DataFrame,
    output_path: Path,
    figsize: Tuple[float, float] = (12, 5),
    formats: List[str] = ['png', 'pdf']
) -> None:
    """
    Create dual-panel figure comparing genomic NLR loci vs protein NLR genes.

    Args:
        genomic_data: DataFrame of NLR loci from genomic sequences
        protein_data: DataFrame of NLR genes from protein predictions
        output_path: Output file path (without extension)
        figsize: Figure dimensions
        formats: Output formats
    """
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=figsize)

    # Panel A: Genomic
    _plot_stacked_bars(ax1, genomic_data, title='(A)',
                       xlabel='Number of NLR loci\n(genomic predictions)')

    # Panel B: Protein
    _plot_stacked_bars(ax2, protein_data, title='(B)',
                       xlabel='Number of NLR genes\n(protein predictions)')

    # Unified legend
    all_classes = sorted(set(genomic_data['nlr_class'].unique()) |
                        set(protein_data['nlr_class'].unique()))
    legend_elements = [Patch(facecolor=NLR_COLORS.get(cls, '#999999'),
                            edgecolor='#666666', linewidth=0.5, label=cls)
                      for cls in all_classes]
    fig.legend(handles=legend_elements, loc='upper center',
              ncol=len(all_classes), frameon=False, fontsize=10,
              title='NLR class', title_fontproperties={'weight': 'bold', 'size': 11},
              bbox_to_anchor=(0.5, 1.02))

    plt.tight_layout()
    plt.subplots_adjust(top=0.88, wspace=0.35)

    # Save
    output_path = Path(output_path)
    for fmt in formats:
        fig.savefig(output_path.with_suffix(f'.{fmt}'), dpi=300, bbox_inches='tight',
                   facecolor='white', edgecolor='none')
        print(f"Saved: {output_path.with_suffix(f'.{fmt}')}")

    plt.close()


def _plot_stacked_bars(ax, data: pd.DataFrame, title: str, xlabel: str,
                       display_names: Dict[str, str] = None) -> None:
    """Internal helper to plot stacked bars on an axis."""
    df = data.copy()
    names = display_names or DEFAULT_GENOME_DISPLAY_NAMES
    if 'genome' in df.columns:
        df['genome'] = df['genome'].replace(names)
    elif 'species' in df.columns:
        df['genome'] = df['species'].replace(names)

    counts = df.groupby(['genome', 'nlr_class']).size().reset_index(name='count')
    all_classes = sorted(counts['nlr_class'].unique())
    class_order = ['CNL'] + [c for c in all_classes if c != 'CNL']
    genome_order = sorted(counts['genome'].unique())  # Alphabetical order by default

    y_pos = np.arange(len(genome_order))
    bar_height = 0.85
    left = np.zeros(len(genome_order))

    for nlr_class in class_order:
        values = []
        for genome in genome_order:
            val = counts[(counts['genome'] == genome) &
                        (counts['nlr_class'] == nlr_class)]['count'].sum()
            values.append(val)
        values = np.array(values)

        color = NLR_COLORS.get(nlr_class, '#999999')
        ax.barh(y_pos, values, bar_height, left=left,
               label=nlr_class, color=color, edgecolor='white', linewidth=0.5)

        for i, (val, left_val) in enumerate(zip(values, left)):
            if val >= 5:
                ax.text(left_val + val / 2, i, str(int(val)),
                       ha='center', va='center', fontsize=9, fontweight='bold', color='#333333')

        left += values

    for i, total in enumerate(left):
        ax.text(total + 3, i, f'n={int(total)}', ha='left', va='center',
               fontsize=10, fontweight='bold', color='#333333')

    ax.set_yticks(y_pos)
    ax.set_yticklabels(genome_order, fontsize=11, fontweight='bold')
    ax.set_xlabel(xlabel, fontsize=11, fontweight='bold')
    ax.set_title(title, fontsize=14, fontweight='bold', loc='left', pad=10)
    ax.set_xlim(0, max(left) * 1.18)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_visible(False)
    ax.tick_params(left=False, axis='x', labelsize=10)


# =============================================================================
# CHROMOSOME/SCAFFOLD IDEOGRAMS
# =============================================================================

def draw_chromosome(
    ax,
    x_start: float,
    y_pos: float,
    length: int,
    height: float = 0.4,
    scale: float = 1e-7
) -> float:
    """
    Draw a stylized chromosome/scaffold with rounded ends.

    Args:
        ax: Matplotlib axes
        x_start: Starting x coordinate
        y_pos: Y position (center)
        length: Chromosome length in bp
        height: Bar height
        scale: Scale factor (bp to plot units)

    Returns:
        Width of the chromosome in plot units
    """
    width = length * scale
    radius = height / 2

    # Gradient effect using layered rectangles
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

    # Outline
    outline = FancyBboxPatch(
        (x_start, y_pos - height/2), width, height,
        boxstyle=f"round,pad=0,rounding_size={radius}",
        facecolor='none', edgecolor='#666666', linewidth=1.2
    )
    ax.add_patch(outline)

    return width


def plot_nlr_markers_on_chromosome(
    ax,
    df: pd.DataFrame,
    scaffold: str,
    y_pos: float,
    scale: float = 1e-7,
    hit_column: str = 'has_protein_hits'
) -> Tuple[int, int]:
    """
    Plot NLR loci as markers on a chromosome/scaffold.

    Args:
        ax: Matplotlib axes
        df: DataFrame with locus data
        scaffold: Scaffold/chromosome name to plot
        y_pos: Y position for the chromosome
        scale: Scale factor
        hit_column: Column name for hit status

    Returns:
        Tuple of (count_with_hits, count_without_hits)
    """
    scaffold_df = df[df['scaffold'] == scaffold].copy()
    if scaffold_df.empty:
        return 0, 0

    # Calculate midpoint
    if 'locus_start' in scaffold_df.columns and 'locus_end' in scaffold_df.columns:
        scaffold_df['midpoint'] = (scaffold_df['locus_start'] + scaffold_df['locus_end']) / 2
    elif 'start' in scaffold_df.columns and 'end' in scaffold_df.columns:
        scaffold_df['midpoint'] = (scaffold_df['start'] + scaffold_df['end']) / 2
    else:
        print(f"Warning: No position columns found for {scaffold}")
        return 0, 0

    with_hits = scaffold_df[scaffold_df[hit_column] == True]
    without_hits = scaffold_df[scaffold_df[hit_column] == False]

    # Plot markers above chromosome for loci WITH hits
    for _, locus in with_hits.iterrows():
        x = locus['midpoint'] * scale
        ax.plot([x, x], [y_pos + 0.22, y_pos + 0.45],
               color=IDEOGRAM_COLORS['with_hits'], linewidth=0.8, alpha=0.6)
        ax.scatter(x, y_pos + 0.48, c=IDEOGRAM_COLORS['with_hits'], s=60, marker='o',
                  edgecolors='white', linewidths=0.5, zorder=10, alpha=0.9)

    # Plot markers below chromosome for loci WITHOUT hits
    for _, locus in without_hits.iterrows():
        x = locus['midpoint'] * scale
        ax.plot([x, x], [y_pos - 0.22, y_pos - 0.55],
               color=IDEOGRAM_COLORS['without_hits'], linewidth=0.8, alpha=0.6)
        ax.scatter(x, y_pos - 0.58, c=IDEOGRAM_COLORS['without_hits'], s=70, marker='s',
                  edgecolors='white', linewidths=0.5, zorder=10, alpha=0.9)

    return len(with_hits), len(without_hits)


def create_ideogram_legend() -> List[Line2D]:
    """Create legend elements for ideogram plots."""
    return [
        Line2D([0], [0], marker='o', color='w',
               markerfacecolor=IDEOGRAM_COLORS['with_hits'],
               markersize=10, label='NLR loci WITH homology to NLR proteins'),
        Line2D([0], [0], marker='s', color='w',
               markerfacecolor=IDEOGRAM_COLORS['without_hits'],
               markersize=10, label='NLR loci WITHOUT homology to NLR proteins'),
    ]


# =============================================================================
# DR CLASSIFICATION PLOTS
# =============================================================================

def plot_dr_classification_summary(
    data: pd.DataFrame,
    output_path: Path,
    genome_col: str = 'genome',
    dr_col: str = 'is_disease_resistance',
    figsize: Tuple[float, float] = (8, 4),
    formats: List[str] = ['png', 'pdf'],
    genome_order: List[str] = None,
    display_names: Dict[str, str] = None
) -> None:
    """
    Create bar chart showing DR vs non-DR classification by genome.

    Args:
        data: DataFrame with genome and DR classification
        output_path: Output file path
        genome_col: Column name for genome
        dr_col: Column name for DR classification
        figsize: Figure dimensions
        formats: Output formats
        genome_order: Optional custom genome ordering
        display_names: Optional custom genome display names
    """
    df = data.copy()
    names = display_names or DEFAULT_GENOME_DISPLAY_NAMES
    df[genome_col] = df[genome_col].replace(names)

    # Count DR and non-DR by genome
    counts = df.groupby([genome_col, dr_col]).size().unstack(fill_value=0)

    # Ensure columns exist
    if True not in counts.columns:
        counts[True] = 0
    if False not in counts.columns:
        counts[False] = 0

    # Reorder genomes (use provided order, or alphabetical)
    if genome_order:
        genome_order = [names.get(g, g) for g in genome_order if names.get(g, g) in counts.index]
    else:
        genome_order = sorted(counts.index)
    counts = counts.reindex(genome_order)

    # Create figure
    fig, ax = plt.subplots(figsize=figsize)
    x = np.arange(len(genome_order))
    width = 0.35

    dr_counts = counts[True].values
    non_dr_counts = counts[False].values

    bars1 = ax.bar(x - width/2, dr_counts, width, label='Disease Resistance',
                  color='#2E86AB', edgecolor='white')
    bars2 = ax.bar(x + width/2, non_dr_counts, width, label='Non-DR/Unknown',
                  color='#E94F37', alpha=0.7, edgecolor='white')

    # Add value labels
    for bar, val in zip(bars1, dr_counts):
        ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.5,
               str(int(val)), ha='center', va='bottom', fontsize=10, fontweight='bold')
    for bar, val in zip(bars2, non_dr_counts):
        ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.5,
               str(int(val)), ha='center', va='bottom', fontsize=10, fontweight='bold')

    ax.set_ylabel('Number of orphan NLR loci', fontsize=11, fontweight='bold')
    ax.set_xticks(x)
    ax.set_xticklabels(genome_order, fontsize=11, fontweight='bold')
    ax.legend(loc='upper right', frameon=False, fontsize=10)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    plt.tight_layout()

    # Save
    output_path = Path(output_path)
    for fmt in formats:
        fig.savefig(output_path.with_suffix(f'.{fmt}'), dpi=300, bbox_inches='tight',
                   facecolor='white', edgecolor='none')
        print(f"Saved: {output_path.with_suffix(f'.{fmt}')}")

    plt.close()


def plot_dr_family_distribution(
    data: pd.DataFrame,
    output_path: Path,
    family_col: str = 'dr_gene_family',
    figsize: Tuple[float, float] = (10, 5),
    formats: List[str] = ['png', 'pdf']
) -> None:
    """
    Create bar chart of DR gene family distribution.

    Args:
        data: DataFrame with DR gene family assignments
        output_path: Output file path
        family_col: Column name for DR family
        figsize: Figure dimensions
        formats: Output formats
    """
    # Count families (excluding None/empty)
    family_counts = data[data[family_col].notna()][family_col].value_counts()

    if len(family_counts) == 0:
        print("No DR family data to plot")
        return

    fig, ax = plt.subplots(figsize=figsize)

    colors = plt.cm.Set2(np.linspace(0, 1, len(family_counts)))
    bars = ax.bar(family_counts.index, family_counts.values, color=colors, edgecolor='white')

    # Add value labels
    for bar, val in zip(bars, family_counts.values):
        ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.3,
               str(int(val)), ha='center', va='bottom', fontsize=10, fontweight='bold')

    ax.set_ylabel('Number of loci', fontsize=11, fontweight='bold')
    ax.set_xlabel('DR Gene Family', fontsize=11, fontweight='bold')
    ax.set_title('Disease Resistance Gene Family Distribution', fontsize=12, fontweight='bold')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    plt.xticks(rotation=45, ha='right')

    plt.tight_layout()

    # Save
    output_path = Path(output_path)
    for fmt in formats:
        fig.savefig(output_path.with_suffix(f'.{fmt}'), dpi=300, bbox_inches='tight',
                   facecolor='white', edgecolor='none')
        print(f"Saved: {output_path.with_suffix(f'.{fmt}')}")

    plt.close()


# =============================================================================
# SUMMARY STATISTICS
# =============================================================================

def print_nlr_summary(data: pd.DataFrame, genome_col: str = 'genome') -> None:
    """Print summary statistics for NLR analysis."""
    print("\n" + "=" * 70)
    print("NLR ANALYSIS SUMMARY")
    print("=" * 70)

    for genome in data[genome_col].unique():
        genome_df = data[data[genome_col] == genome]
        print(f"\n{genome}:")
        print(f"  Total loci: {len(genome_df)}")

        if 'nlr_class' in genome_df.columns:
            class_counts = genome_df['nlr_class'].value_counts()
            print("  By NLR class:")
            for cls, count in class_counts.items():
                print(f"    {cls}: {count}")

        if 'is_species_specific' in genome_df.columns:
            specific = genome_df['is_species_specific'].sum()
            print(f"  Species-specific: {specific}")

        if 'has_gene_overlap' in genome_df.columns:
            orphan = (~genome_df['has_gene_overlap']).sum()
            print(f"  Without gene annotation: {orphan}")


if __name__ == "__main__":
    # Example usage
    print("NLR Plotting Module")
    print("Import this module and use the plotting functions:")
    print("  from plotting import plot_nlr_class_distribution")
    print("  from plotting import plot_dr_classification_summary")
