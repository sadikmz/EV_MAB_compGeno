#!/usr/bin/env python3
"""
FASTA sequence utilities for NLR analysis.

Standalone script for extracting, filtering, and manipulating FASTA sequences.
Can be run directly or imported as a module.

Usage:
    # Extract sequences by IDs
    python fasta_utils.py extract --input genome.fasta --ids ids.txt --output extracted.fasta

    # Extract regions from coordinates
    python fasta_utils.py regions --input genome.fasta --bed regions.bed --output extracted.fasta

    # Get sequence statistics
    python fasta_utils.py stats --input sequences.fasta

"""

import argparse
import sys
from pathlib import Path
from typing import Dict, List, Tuple, Optional, Iterator
from collections import defaultdict


def parse_fasta(filepath: Path) -> Iterator[Tuple[str, str]]:
    """
    Parse FASTA file yielding (header, sequence) tuples.

    Args:
        filepath: Path to FASTA file

    Yields:
        Tuple of (header without '>', sequence)
    """
    header = None
    sequence_parts = []

    with open(filepath, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if header is not None:
                    yield header, ''.join(sequence_parts)
                header = line[1:].split()[0]  # Take first word as ID
                sequence_parts = []
            else:
                sequence_parts.append(line)

        if header is not None:
            yield header, ''.join(sequence_parts)


def load_fasta_dict(filepath: Path) -> Dict[str, str]:
    """
    Load FASTA file into dictionary.

    Args:
        filepath: Path to FASTA file

    Returns:
        Dictionary mapping sequence ID to sequence
    """
    return {header: seq for header, seq in parse_fasta(filepath)}


def write_fasta(
    sequences: Dict[str, str],
    output_path: Path,
    line_width: int = 80
) -> int:
    """
    Write sequences to FASTA file.

    Args:
        sequences: Dictionary mapping ID to sequence
        output_path: Output file path
        line_width: Number of characters per line

    Returns:
        Number of sequences written
    """
    count = 0
    with open(output_path, 'w') as f:
        for seq_id, sequence in sequences.items():
            f.write(f">{seq_id}\n")
            # Write sequence with line breaks
            for i in range(0, len(sequence), line_width):
                f.write(sequence[i:i+line_width] + '\n')
            count += 1
    return count


def extract_by_ids(
    fasta_path: Path,
    ids: List[str],
    output_path: Path
) -> Tuple[int, int]:
    """
    Extract sequences by ID list.

    Args:
        fasta_path: Input FASTA file
        ids: List of sequence IDs to extract
        output_path: Output FASTA file

    Returns:
        Tuple of (found_count, missing_count)
    """
    id_set = set(ids)
    found = {}

    for header, seq in parse_fasta(fasta_path):
        if header in id_set:
            found[header] = seq

    write_fasta(found, output_path)

    missing = id_set - set(found.keys())
    if missing:
        print(f"Warning: {len(missing)} IDs not found:", file=sys.stderr)
        for m in list(missing)[:5]:
            print(f"  {m}", file=sys.stderr)
        if len(missing) > 5:
            print(f"  ... and {len(missing) - 5} more", file=sys.stderr)

    return len(found), len(missing)


def extract_regions(
    fasta_path: Path,
    regions: List[Tuple[str, int, int, str]],
    output_path: Path
) -> int:
    """
    Extract sequence regions by coordinates.

    Args:
        fasta_path: Input FASTA file
        regions: List of (scaffold, start, end, name) tuples (1-based, inclusive)
        output_path: Output FASTA file

    Returns:
        Number of regions extracted
    """
    sequences = load_fasta_dict(fasta_path)
    extracted = {}

    for scaffold, start, end, name in regions:
        if scaffold not in sequences:
            print(f"Warning: Scaffold '{scaffold}' not found", file=sys.stderr)
            continue

        seq = sequences[scaffold]
        # Convert to 0-based indexing
        region_seq = seq[start-1:end]

        if not region_seq:
            print(f"Warning: Empty sequence for {name} ({scaffold}:{start}-{end})",
                  file=sys.stderr)
            continue

        extracted[name] = region_seq

    write_fasta(extracted, output_path)
    return len(extracted)


def parse_bed_file(filepath: Path) -> List[Tuple[str, int, int, str]]:
    """
    Parse BED file for region coordinates.

    Args:
        filepath: Path to BED file

    Returns:
        List of (scaffold, start, end, name) tuples
    """
    regions = []
    with open(filepath, 'r') as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            fields = line.strip().split('\t')
            if len(fields) >= 3:
                scaffold = fields[0]
                start = int(fields[1]) + 1  # BED is 0-based, convert to 1-based
                end = int(fields[2])
                name = fields[3] if len(fields) > 3 else f"{scaffold}:{start}-{end}"
                regions.append((scaffold, start, end, name))
    return regions


def parse_locus_ids(ids: List[str]) -> List[Tuple[str, int, int, str]]:
    """
    Parse locus IDs in format scaffold:start-end.

    Args:
        ids: List of locus ID strings

    Returns:
        List of (scaffold, start, end, name) tuples
    """
    regions = []
    for locus_id in ids:
        if ':' in locus_id and '-' in locus_id:
            scaffold, coords = locus_id.rsplit(':', 1)
            start, end = coords.split('-')
            regions.append((scaffold, int(start), int(end), locus_id))
        else:
            print(f"Warning: Invalid locus ID format: {locus_id}", file=sys.stderr)
    return regions


def calculate_stats(fasta_path: Path) -> Dict:
    """
    Calculate sequence statistics.

    Args:
        fasta_path: Input FASTA file

    Returns:
        Dictionary of statistics
    """
    lengths = []
    gc_counts = []

    for header, seq in parse_fasta(fasta_path):
        lengths.append(len(seq))
        seq_upper = seq.upper()
        gc = seq_upper.count('G') + seq_upper.count('C')
        gc_counts.append(gc / len(seq) * 100 if seq else 0)

    if not lengths:
        return {'count': 0}

    sorted_lengths = sorted(lengths, reverse=True)
    total_length = sum(lengths)

    # Calculate N50
    cumsum = 0
    n50 = 0
    for length in sorted_lengths:
        cumsum += length
        if cumsum >= total_length / 2:
            n50 = length
            break

    return {
        'count': len(lengths),
        'total_length': total_length,
        'min_length': min(lengths),
        'max_length': max(lengths),
        'mean_length': total_length / len(lengths),
        'median_length': sorted_lengths[len(sorted_lengths) // 2],
        'n50': n50,
        'mean_gc': sum(gc_counts) / len(gc_counts),
    }


def print_stats(stats: Dict) -> None:
    """Print statistics in formatted output."""
    print("\n" + "=" * 50)
    print("FASTA SEQUENCE STATISTICS")
    print("=" * 50)

    if stats['count'] == 0:
        print("No sequences found!")
        return

    print(f"  Number of sequences: {stats['count']:,}")
    print(f"  Total length:        {stats['total_length']:,} bp")
    print(f"  Min length:          {stats['min_length']:,} bp")
    print(f"  Max length:          {stats['max_length']:,} bp")
    print(f"  Mean length:         {stats['mean_length']:,.1f} bp")
    print(f"  Median length:       {stats['median_length']:,} bp")
    print(f"  N50:                 {stats['n50']:,} bp")
    print(f"  Mean GC content:     {stats['mean_gc']:.1f}%")
    print("=" * 50)


def main():
    """Main entry point."""
    parser = argparse.ArgumentParser(
        description='FASTA sequence utilities for NLR analysis'
    )
    subparsers = parser.add_subparsers(dest='command', help='Commands')

    # Extract by IDs
    extract_parser = subparsers.add_parser('extract', help='Extract sequences by ID')
    extract_parser.add_argument('--input', '-i', type=Path, required=True,
                               help='Input FASTA file')
    extract_parser.add_argument('--ids', type=Path, required=True,
                               help='File with sequence IDs (one per line)')
    extract_parser.add_argument('--output', '-o', type=Path, required=True,
                               help='Output FASTA file')

    # Extract by regions
    regions_parser = subparsers.add_parser('regions', help='Extract regions by coordinates')
    regions_parser.add_argument('--input', '-i', type=Path, required=True,
                               help='Input FASTA file')
    regions_parser.add_argument('--bed', type=Path,
                               help='BED file with coordinates')
    regions_parser.add_argument('--loci', type=Path,
                               help='File with locus IDs (scaffold:start-end format)')
    regions_parser.add_argument('--output', '-o', type=Path, required=True,
                               help='Output FASTA file')

    # Statistics
    stats_parser = subparsers.add_parser('stats', help='Calculate sequence statistics')
    stats_parser.add_argument('--input', '-i', type=Path, required=True,
                             help='Input FASTA file')

    args = parser.parse_args()

    if args.command == 'extract':
        with open(args.ids) as f:
            ids = [line.strip() for line in f if line.strip()]
        found, missing = extract_by_ids(args.input, ids, args.output)
        print(f"Extracted {found} sequences, {missing} IDs not found")
        print(f"Output: {args.output}")

    elif args.command == 'regions':
        if args.bed:
            regions = parse_bed_file(args.bed)
        elif args.loci:
            with open(args.loci) as f:
                loci = [line.strip() for line in f if line.strip()]
            regions = parse_locus_ids(loci)
        else:
            print("Error: Must specify --bed or --loci", file=sys.stderr)
            sys.exit(1)

        count = extract_regions(args.input, regions, args.output)
        print(f"Extracted {count} regions")
        print(f"Output: {args.output}")

    elif args.command == 'stats':
        stats = calculate_stats(args.input)
        print_stats(stats)

    else:
        parser.print_help()


if __name__ == '__main__':
    main()
