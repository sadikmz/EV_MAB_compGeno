#!/usr/bin/env python3
"""
NLR Domain Architecture Diagram (Data-Driven Version)
Schematic showing the domain structures of different NLR classes.
Reads data from genomic and protein-based NLR prediction files.

Usage:
    python NLR_domain_architecture_v2.py --genomic FILE --protein FILE [--no-notes] [--output PREFIX]

Examples:
    python NLR_domain_architecture_v2.py -g genomic_nlr.tsv -p protein_nlr.tsv
    python NLR_domain_architecture_v2.py -g genomic_nlr.tsv -p protein_nlr.tsv --no-notes
    python NLR_domain_architecture_v2.py -g genomic_nlr.tsv -p protein_nlr.tsv -o my_figure
"""

import argparse
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import os

# Domain colors (consistent with literature conventions)
DOMAIN_COLORS = {
    'CC': '#E41A1C',      # Red - Coiled-coil
    'TIR': '#984EA3',     # Purple - TIR domain
    'RPW8': '#4DAF4A',    # Green - RPW8 domain
    'NB-ARC': '#377EB8',  # Blue - NB-ARC domain
    'LRR': '#FF7F00',     # Orange - Leucine-rich repeat
    'ID': '#A65628',      # Brown - Integrated domain
}

# Standard NLR class domain definitions
NLR_CLASS_DOMAINS = {
    'CNL': ['CC', 'NB-ARC', 'LRR'],
    'NL': ['NB-ARC', 'LRR'],
    'N': ['NB-ARC'],
    'CN': ['CC', 'NB-ARC'],
    'RNL': ['RPW8', 'NB-ARC', 'LRR'],
    'RPW8': ['RPW8', 'NB-ARC', 'LRR'],  # Alias for RNL
    'TNL': ['TIR', 'NB-ARC', 'LRR'],
    'TN': ['TIR', 'NB-ARC'],
    'TCN': ['TIR', 'CC', 'NB-ARC'],
    'TCNL': ['TIR', 'CC', 'NB-ARC', 'LRR'],
}

# Default notes for NLR classes
DEFAULT_NOTES = {
    'CNL': 'Most common class',
    'NL': 'Missing N-terminal',
    'N': 'Minimal NLR',
    'CN': 'Missing LRR',
    'RNL': 'Helper NLRs',
    'RPW8': 'Helper NLRs',
    'TNL': 'Rare in monocots',
    'TN': 'TIR type, missing LRR',
    'TCN': 'TIR + CC, missing LRR',
    'TCNL': 'Full TIR-CC type',
}

# Domain sizes (relative)
DOMAIN_WIDTHS = {
    'CC': 0.8,
    'TIR': 1.0,
    'RPW8': 0.9,
    'NB-ARC': 1.5,
    'LRR': 2.0,
    'ID': 0.7,
}


def parse_species_name(full_name):
    """
    Parse species name and genotype from full name.

    Examples:
        'Ensete ventricosum (Mazia)' -> ('Ensete ventricosum', 'Mazia')
        'Musa acuminata' -> ('Musa acuminata', None)
        'E. ventricosum (Bedadeti)' -> ('E. ventricosum', 'Bedadeti')
    """
    full_name = str(full_name).strip()
    if '(' in full_name and ')' in full_name:
        species = full_name[:full_name.index('(')].strip()
        genotype = full_name[full_name.index('(')+1:full_name.index(')')].strip()
        return species, genotype
    return full_name, None


def create_species_abbreviation(species, genotype=None):
    """
    Create abbreviation for species.

    Examples:
        ('Ensete ventricosum', 'Mazia') -> 'EV (Mazia)'
        ('Musa acuminata', None) -> 'MA'
        ('E. ventricosum', 'Bedadeti') -> 'EV (Bedadeti)'
    """
    # Handle abbreviated genus names
    species_lower = species.lower()

    if 'ensete' in species_lower or species_lower.startswith('e.'):
        abbrev = 'EV'
    elif 'acuminata' in species_lower:
        abbrev = 'MA'
    elif 'balbisiana' in species_lower:
        abbrev = 'MB'
    else:
        # Generic: first letter of each word
        words = species.split()
        abbrev = ''.join(w[0].upper() for w in words if w)

    if genotype:
        return f"{abbrev} ({genotype})"
    return abbrev


def load_genomic_data(filepath):
    """
    Load genomic NLR data (e.g., NLR-Annotator output).

    Expected columns: 'genome', 'NLR_class'
    """
    df = pd.read_csv(filepath, sep='\t')
    df = df[df['genome'].str.contains(r'\w+', regex=True, na=False)]
    df['NLR_class'] = df['NLR_class'].str.strip()
    return df


def load_protein_data(filepath):
    """
    Load protein-based NLR data.

    Expected columns: 'species', 'NLR_class'
    Optional column: 'Tree_Id_node' (used to filter out Arabidopsis entries)
    """
    df = pd.read_csv(filepath, sep='\t')
    df = df[df['species'].str.contains(r'\w+', regex=True, na=False)]
    # Filter out Arabidopsis if Tree_Id_node column exists
    if 'Tree_Id_node' in df.columns:
        df = df[~df['Tree_Id_node'].str.contains('At', na=False)]
    df['NLR_class'] = df['NLR_class'].str.strip()
    # Rename species to genome for consistency
    df = df.rename(columns={'species': 'genome'})
    # rename column RPW8 to RNL
    df['NLR_class'] = df['NLR_class'].str.replace('RPW8', 'RNL')

    return df


def extract_species_info(genomic_df, protein_df):
    """
    Extract unique species from both datasets.

    Returns:
        dict: full_name -> {abbreviation, species, genotype, full_name}
    """
    all_names = set()

    if genomic_df is not None:
        all_names.update(genomic_df['genome'].unique())
    if protein_df is not None:
        all_names.update(protein_df['genome'].unique())

    species_info = {}
    for full_name in all_names:
        species, genotype = parse_species_name(full_name)
        abbrev = create_species_abbreviation(species, genotype)
        species_info[full_name] = {
            'abbreviation': abbrev,
            'species': species,
            'genotype': genotype,
            'full_name': full_name
        }

    return species_info


def build_detection_matrix(genomic_df, protein_df, species_info):
    """
    Build matrix of which NLR classes are detected by which method for each species.

    Returns:
        detection: dict {nlr_class: {species_abbrev: [genomic_detected, protein_detected]}}
        nlr_classes: list of NLR class names in display order
    """
    # Get all NLR classes
    all_classes = set()
    if genomic_df is not None:
        all_classes.update(genomic_df['NLR_class'].unique())
    if protein_df is not None:
        all_classes.update(protein_df['NLR_class'].unique())

    # Filter to known NLR classes
    known_classes = [c for c in all_classes if c in NLR_CLASS_DOMAINS]

    # Define display order (common classes first)
    class_order = ['CNL', 'NL', 'N', 'CN', 'RNL','TNL', 'TN', 'TCN', 'TCNL']
    known_classes = [c for c in class_order if c in known_classes]

    # Build detection matrix
    detection = {}

    for nlr_class in known_classes:
        detection[nlr_class] = {}

        for full_name, info in species_info.items():
            abbrev = info['abbreviation']

            # Check genomic detection
            genomic_detected = False
            if genomic_df is not None:
                genomic_detected = ((genomic_df['genome'] == full_name) &
                                   (genomic_df['NLR_class'] == nlr_class)).any()

            # Check protein detection
            protein_detected = False
            if protein_df is not None:
                protein_detected = ((protein_df['genome'] == full_name) &
                                   (protein_df['NLR_class'] == nlr_class)).any()

            detection[nlr_class][abbrev] = [genomic_detected, protein_detected]

    return detection, known_classes


def draw_domain(ax, x, y, domain, width=None, height=0.4):
    """Draw a single domain box."""
    if width is None:
        width = DOMAIN_WIDTHS.get(domain, 1.0)

    color = DOMAIN_COLORS.get(domain, '#CCCCCC')

    # Draw rounded rectangle
    box = FancyBboxPatch((x, y - height/2), width, height,
                         boxstyle="round,pad=0.02,rounding_size=0.1",
                         facecolor=color, edgecolor='black',
                         linewidth=1.5, alpha=0.9)
    ax.add_patch(box)

    # Add domain label
    ax.text(x + width/2, y, domain, ha='center', va='center',
           fontsize=9, fontweight='bold', color='white')

    return x + width


def draw_nlr_structure(ax, y, nlr_class, domains, species_list, detection_data,
                       species_start_x, col_width, species_gap, show_notes=True, note=''):
    """Draw a complete NLR structure with per-species prediction indicators."""

    # Starting position
    x = 1.2
    spacing = 0.12

    # Draw class label
    ax.text(0.1, y, nlr_class, ha='left', va='center',
           fontsize=12, fontweight='bold', color='#333333')

    # Draw domains
    for domain in domains:
        x = draw_domain(ax, x, y, domain) + spacing

    # Draw description
    description = ' - '.join(domains)
    ax.text(x + 0.2, y, f"({description})", ha='left', va='center',
           fontsize=9, color='#666666', style='italic')

    # Draw per-species prediction indicators
    for i, species_abbrev in enumerate(species_list):
        detection = detection_data.get(species_abbrev, [False, False])
        genomic_detected, protein_detected = detection
        base_x = species_start_x + i * species_gap

        # Genomic indicator
        marker = '●' if genomic_detected else '○'
        color = '#2E7D32' if genomic_detected else '#D32F2F'
        ax.text(base_x, y, marker, ha='center', va='center',
               fontsize=12, color=color)

        # Protein indicator
        marker = '●' if protein_detected else '○'
        color = '#2E7D32' if protein_detected else '#D32F2F'
        ax.text(base_x + col_width, y, marker, ha='center', va='center',
               fontsize=12, color=color)

    # Draw note if enabled
    if show_notes and note:
        notes_x = species_start_x + len(species_list) * species_gap + 0.5
        ax.text(notes_x, y, note, ha='left', va='center',
               fontsize=9, color='#888888')


def create_domain_figure(detection_matrix, nlr_classes, species_info, output_prefix, show_notes=True, include_tiff=False):
    """Create the domain architecture diagram."""

    # Get sorted species list (by abbreviation)
    species_list = sorted(set(info['abbreviation'] for info in species_info.values()))

    # Calculate figure width based on number of species and notes
    n_species = len(species_list)
    base_width = 8
    species_width = n_species * 1.0
    notes_width = 3 if show_notes else 0
    fig_width = base_width + species_width + notes_width

    fig, ax = plt.subplots(figsize=(fig_width, max(6, len(nlr_classes) * 0.8 + 3)))

    # Title (reduced gaps)
    ax.text(0.5, 0.995, 'NLR Domain Architecture',
           transform=ax.transAxes, ha='center', va='top',
           fontsize=16, fontweight='bold')

    ax.text(0.5, 0.97, 'Schematic representation of nucleotide-binding leucine-rich repeat (NLR) protein classes',
           transform=ax.transAxes, ha='center', va='top',
           fontsize=11, color='#666666', style='italic')

    # Layout parameters
    col_width = 0.4
    species_gap = 1.4
    species_start_x = 10.0  # Moved right to avoid overlap with domain descriptions

    # Column headers (closer to subtitle)
    row_spacing = 0.55  # Vertical spacing between NLR class rows
    y_header = len(nlr_classes) * row_spacing + 0.9
    y_subheader = y_header - 0.40

    ax.text(0.1, y_header, 'Class', ha='left', va='center',
           fontsize=11, fontweight='bold', color='#333333')
    ax.text(3.2, y_header, 'Domain structure', ha='center', va='center',
           fontsize=11, fontweight='bold', color='#333333')

    # Prediction method label (on same line as G, P, just before first species column)
    ax.text(species_start_x - 0.3, y_subheader, 'Prediction method:',
           ha='right', va='center', fontsize=9, fontweight='bold', color='#333333')

    # Per-species headers (wrap genotype names under species abbreviation)
    for i, species_abbrev in enumerate(species_list):
        base_x = species_start_x + i * species_gap

        # Check if species has genotype (contains parentheses)
        if '(' in species_abbrev and ')' in species_abbrev:
            # Split into base abbreviation and genotype
            base_abbrev = species_abbrev[:species_abbrev.index('(')].strip()
            genotype = species_abbrev[species_abbrev.index('('):].strip()
            # Species abbreviation on top
            ax.text(base_x + col_width/2, y_header + 0.12, base_abbrev, ha='center', va='center',
                   fontsize=10, fontweight='bold', color='#333333')
            # Genotype below (in smaller font)
            ax.text(base_x + col_width/2, y_header - 0.12, genotype, ha='center', va='center',
                   fontsize=8, fontweight='bold', color='#333333')
        else:
            # Single line for species without genotype
            ax.text(base_x + col_width/2, y_header, species_abbrev, ha='center', va='center',
                   fontsize=10, fontweight='bold', color='#333333')

        # G and P subheaders
        ax.text(base_x, y_subheader, 'G', ha='center', va='center',
               fontsize=8, color='#666666')
        ax.text(base_x + col_width, y_subheader, 'P', ha='center', va='center',
               fontsize=8, color='#666666')

    # Notes header (if enabled)
    notes_x = species_start_x + n_species * species_gap + 0.5
    if show_notes:
        ax.text(notes_x, y_header, 'Notes', ha='left', va='center',
               fontsize=11, fontweight='bold', color='#333333')

    # Draw separator line (just below G, P and above CNL)
    separator_y = y_subheader - 0.18
    ax.axhline(y=separator_y, xmin=0.01, xmax=0.99, color='#CCCCCC', linewidth=1)

    # Draw each NLR class (start closer to separator line)
    y_positions = [separator_y - 0.3 - i * row_spacing for i in range(len(nlr_classes))]

    for y, nlr_class in zip(y_positions, nlr_classes):
        domains = NLR_CLASS_DOMAINS.get(nlr_class, ['NB-ARC'])
        note = DEFAULT_NOTES.get(nlr_class, '')
        detection_data = detection_matrix.get(nlr_class, {})

        draw_nlr_structure(ax, y, nlr_class, domains, species_list, detection_data,
                          species_start_x, col_width, species_gap, show_notes, note)

    # Calculate legend y position (add space after last NLR class)
    legend_y = y_positions[-1] - 1.3

    # Add domain legend (ordered to match figure display)
    ax.text(0.1, legend_y + 0.4, 'Domain Legend:', ha='left', va='center',
           fontsize=11, fontweight='bold')

    # Domain order and full names for legend
    legend_domains = [
        ('CC', 'Coiled-coil'),
        ('TIR', 'TIR domain'),
        ('RPW8', 'RPW8 domain'),
        ('NB-ARC', 'NB-ARC'),
        ('LRR', 'Leucine-rich repeat'),
    ]

    legend_x = 0.1
    for domain, full_name in legend_domains:
        color = DOMAIN_COLORS[domain]
        box = FancyBboxPatch((legend_x, legend_y - 0.15), 0.6, 0.3,
                             boxstyle="round,pad=0.02,rounding_size=0.05",
                             facecolor=color, edgecolor='black',
                             linewidth=1, alpha=0.9)
        ax.add_patch(box)
        ax.text(legend_x + 0.3, legend_y, domain, ha='center', va='center',
               fontsize=8, fontweight='bold', color='white')
        ax.text(legend_x + 0.3, legend_y - 0.35, full_name,
               ha='center', va='center', fontsize=7, color='#666666')
        legend_x += 1.8

    # Add key for indicators (colors matching figure)
    key_x = species_start_x
    ax.text(key_x, legend_y + 0.4, 'Key:', ha='left', va='center',
           fontsize=11, fontweight='bold')
    # Green filled circle for detected
    ax.text(key_x, legend_y, '●', ha='left', va='center',
           fontsize=12, color='#2E7D32')
    ax.text(key_x + 0.3, legend_y, 'Detected', ha='left', va='center',
           fontsize=10, color='#666666')
    # Red open circle for not detected
    ax.text(key_x + 1.5, legend_y, '○', ha='left', va='center',
           fontsize=12, color='#D32F2F')
    ax.text(key_x + 1.8, legend_y, 'Not detected', ha='left', va='center',
           fontsize=10, color='#666666')

    # Add prediction method explanation
    ax.text(0.1, legend_y - 0.85, 'Prediction methods:', ha='left', va='center',
           fontsize=10, fontweight='bold', color='#333333')
    ax.text(0.1, legend_y - 1.15, 'G = Using assembled genomic sequences (via NLR-Annotator) - detects NLR loci',
           ha='left', va='center', fontsize=9, color='#666666')
    ax.text(0.1, legend_y - 1.45, 'P = Using gene models - detects NLR-encoding genes from annotated proteins',
           ha='left', va='center', fontsize=9, color='#666666')

    # Species abbreviations - sorted alphabetically, with genotypes listed under species
    species_legend_y = legend_y - 1.75

    # Group species by whether they have genotypes
    species_without_genotypes = {}  # {abbrev: species_name}
    species_with_genotypes = {}  # {species_name: {'abbrev': abbrev, 'genotypes': [...]}}

    for full_name, info in species_info.items():
        abbrev_base = create_species_abbreviation(info['species'], None)  # Get base abbreviation
        species = info['species']
        genotype = info['genotype']

        if genotype:
            if species not in species_with_genotypes:
                species_with_genotypes[species] = {'abbrev': abbrev_base, 'genotypes': []}
            species_with_genotypes[species]['genotypes'].append(genotype)
        else:
            species_without_genotypes[abbrev_base] = species

    # Combine all species into one list for alphabetical sorting by abbreviation
    all_species = []
    for abbrev, species_name in species_without_genotypes.items():
        all_species.append({'abbrev': abbrev, 'species': species_name, 'genotypes': None})
    for species_name, data in species_with_genotypes.items():
        all_species.append({'abbrev': data['abbrev'], 'species': species_name, 'genotypes': data['genotypes']})

    # Sort alphabetically by abbreviation
    all_species.sort(key=lambda x: x['abbrev'])

    # Render species legend alphabetically
    for entry in all_species:
        abbrev = entry['abbrev']
        species_name = entry['species']
        genotypes = entry['genotypes']

        # Species line: "EV: Ensete ventricosum" or "MA: Musa acuminata"
        ax.text(0.1, species_legend_y, f"{abbrev}: ",
               ha='left', va='center', fontsize=9, color='#333333')
        ax.text(0.1 + 0.35 + len(abbrev) * 0.08, species_legend_y, species_name,
               ha='left', va='center', fontsize=9, color='#333333', style='italic')
        species_legend_y -= 0.3

        # If has genotypes, add on next line indented
        if genotypes:
            genotypes_str = ', '.join(sorted(genotypes))
            ax.text(0.3, species_legend_y, f'(Genotypes: {genotypes_str})',
                   ha='left', va='center', fontsize=9, color='#666666')
            species_legend_y -= 0.3

    # Formatting - adjust xlim based on content (tighter margins)
    if show_notes:
        # With notes: extend to accommodate notes text
        x_max = species_start_x + n_species * species_gap + 3.5
    else:
        # Without notes: end after species columns
        x_max = species_start_x + n_species * species_gap + 0.5

    ax.set_xlim(-0.5, x_max)
    ax.set_ylim(min(legend_y - 2.3, species_legend_y - 0.5), y_header + 0.8)
    ax.axis('off')

    plt.tight_layout()

    # Save
    formats = [('png', 300), ('pdf', 300)] + ([('tiff', 300)] if include_tiff else [])
    for fmt, dpi in formats:
        output_file = f'{output_prefix}.{fmt}'
        fig.savefig(output_file, dpi=dpi, bbox_inches='tight',
                   facecolor='white', edgecolor='none')
        print(f"Saved: {output_file}")

    plt.close()


def main():
    parser = argparse.ArgumentParser(
        description='Generate NLR domain architecture diagram from prediction data.',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Input file formats:

  Genomic file (TSV with tab separator):
    Required columns: 'genome', 'NLR_class'

    Example:
    genome                          NLR_class
    Ensete ventricosum (Mazia)      CNL
    Ensete ventricosum (Bedadeti)   NL
    Musa acuminata                  CNL
    Musa balbisiana                 RNL

  Protein file (TSV with tab separator):
    Required columns: 'species', 'NLR_class'
    Optional column: 'Tree_Id_node' (entries with 'At' are filtered out)

    Example:
    species                         NLR_class    Tree_Id_node
    Ensete ventricosum (Mazia)      CNL          EV_001
    Musa acuminata                  NL           MA_002

Notes:
  - Species names with parentheses indicate genotypes:
    'Ensete ventricosum (Mazia)' -> abbreviation: 'EV (Mazia)'
  - Species without parentheses use standard abbreviations:
    'Musa acuminata' -> 'MA'
  - The script auto-detects species and NLR classes from input files
        """
    )

    parser.add_argument('--genomic', '-g', type=str, required=True,
                       help='Path to genomic NLR predictions TSV file (required)')
    parser.add_argument('--protein', '-p', type=str, required=True,
                       help='Path to protein-based NLR predictions TSV file (required)')
    parser.add_argument('--output', '-o', type=str, default='NLR_domain_architecture',
                       help='Output file prefix (default: NLR_domain_architecture)')
    parser.add_argument('--no-notes', action='store_true',
                       help='Disable notes column in the figure')
    parser.add_argument('--tiff', action='store_true',
                       help='Also export uncompressed TIFF')

    args = parser.parse_args()

    # Load data
    genomic_df = None
    protein_df = None

    if os.path.exists(args.genomic):
        print(f"Loading genomic data from: {args.genomic}")
        genomic_df = load_genomic_data(args.genomic)
        print(f"  Found {len(genomic_df)} genomic NLR entries")
    else:
        print(f"Error: Genomic file not found: {args.genomic}")
        return

    if os.path.exists(args.protein):
        print(f"Loading protein data from: {args.protein}")
        protein_df = load_protein_data(args.protein)
        print(f"  Found {len(protein_df)} protein NLR entries")
    else:
        print(f"Error: Protein file not found: {args.protein}")
        return

    # Extract species information
    species_info = extract_species_info(genomic_df, protein_df)
    print(f"\nDetected species:")
    for full_name, info in sorted(species_info.items(), key=lambda x: x[1]['abbreviation']):
        print(f"  {info['abbreviation']}: {info['species']}" +
              (f" (genotype: {info['genotype']})" if info['genotype'] else ""))

    # Build detection matrix
    detection_matrix, nlr_classes = build_detection_matrix(genomic_df, protein_df, species_info)
    print(f"\nDetected NLR classes: {', '.join(nlr_classes)}")

    # Create figure
    print(f"\nCreating domain architecture figure...")
    show_notes = not args.no_notes
    create_domain_figure(detection_matrix, nlr_classes, species_info, args.output, show_notes, include_tiff=args.tiff)

    print("\nDone!")


if __name__ == '__main__':
    main()
