#!/usr/bin/env python3
"""
Gene-to-Loci Overlap Analysis Module

Analyzes overlap between NLR genes (protein predictions) and NLR loci (genomic predictions)
using TBLASTN results.

This module adds gene overlap information to NLR loci:
- has_gene_overlap: Whether any gene maps to this locus
- gene_overlap_count: Number of genes overlapping this locus
"""

import pandas as pd
from pathlib import Path
from typing import Dict, List, Tuple
from dataclasses import dataclass

from config import (
    GENE_OVERLAP_MIN_IDENTITY as MIN_IDENTITY,
    GENE_OVERLAP_MIN_COVERAGE as COVERAGE_THRESHOLD,
    MIN_OVERLAP_BP,
)


@dataclass
class TblastnHit:
    """Represents a TBLASTN hit."""
    query: str  # Gene ID
    subject: str  # Scaffold/chromosome
    identity: float
    length: int
    qstart: int
    qend: int
    sstart: int
    send: int
    evalue: float
    bitscore: float
    query_genome: str
    target_genome: str


def parse_tblastn_file(filepath: Path, query_genome: str, target_genome: str,
                       min_identity: float = MIN_IDENTITY) -> List[TblastnHit]:
    """
    Parse a TBLASTN output file.

    Args:
        filepath: Path to TBLASTN tabular output
        query_genome: Source genome of query genes
        target_genome: Target genome being searched
        min_identity: Minimum % identity threshold

    Returns:
        List of TblastnHit objects
    """
    hits = []

    if not filepath.exists():
        return hits

    with open(filepath, 'r') as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue

            fields = line.strip().split('\t')
            if len(fields) < 12:
                continue

            try:
                identity = float(fields[2])
                if identity < min_identity:
                    continue

                # Handle start/end ordering
                sstart = int(fields[8])
                send = int(fields[9])
                if sstart > send:
                    sstart, send = send, sstart

                hit = TblastnHit(
                    query=fields[0],
                    subject=fields[1],
                    identity=identity,
                    length=int(fields[3]),
                    qstart=int(fields[6]),
                    qend=int(fields[7]),
                    sstart=sstart,
                    send=send,
                    evalue=float(fields[10]),
                    bitscore=float(fields[11]),
                    query_genome=query_genome,
                    target_genome=target_genome
                )
                hits.append(hit)
            except (ValueError, IndexError):
                continue

    return hits


def calculate_overlap(start1: int, end1: int, start2: int, end2: int) -> int:
    """Calculate overlap between two ranges."""
    return max(0, min(end1, end2) - max(start1, start2))


def analyze_gene_loci_overlap(
    loci_df: pd.DataFrame,
    tblastn_dir: Path,
    genomes: Dict[str, dict]
) -> pd.DataFrame:
    """
    Analyze gene-to-loci overlap using TBLASTN results.

    Args:
        loci_df: DataFrame with NLR loci (must have genome, scaffold, start, end, locus_id)
        tblastn_dir: Directory containing TBLASTN output files
        genomes: Dictionary of genome configurations

    Returns:
        DataFrame with added gene overlap columns
    """
    print("Analyzing gene-to-loci overlap using TBLASTN results...")

    # Initialize columns
    loci_df = loci_df.copy()
    loci_df['has_gene_overlap'] = False
    loci_df['gene_overlap_count'] = 0
    loci_df['gene_overlap_ids'] = ''
    loci_df['gene_overlap_max_identity'] = 0.0
    loci_df['gene_overlap_best_gene'] = ''

    # Create loci lookup by genome and scaffold
    loci_by_genome = {}
    for genome in genomes:
        genome_loci = loci_df[loci_df['genome'] == genome].copy()
        loci_by_genome[genome] = genome_loci

    # Track gene overlaps per locus: {locus_id: {gene_id: identity}}
    locus_gene_overlaps = {row['locus_id']: {} for _, row in loci_df.iterrows()}

    # Process TBLASTN files for self-genome comparisons
    for query_genome in genomes:
        target_genome = query_genome  # Self-comparison only

        # Find TBLASTN file
        # Pattern: {query_genome}.{target_genome_file}.e5.tblastn.out
        genome_info = genomes[query_genome]
        target_file_prefix = genome_info.get('tblastn_target', query_genome)

        tblastn_file = tblastn_dir / f"{query_genome}.{target_file_prefix}.fna.e5.tblastn.out"

        if not tblastn_file.exists():
            # Try alternative naming
            alt_patterns = [
                f"{query_genome}.{query_genome}.fna.e5.tblastn.out",
                f"{query_genome}.*.fna.e5.tblastn.out"
            ]
            for pattern in alt_patterns:
                matches = list(tblastn_dir.glob(pattern.replace('*', '*')))
                if matches:
                    # Find self-comparison file
                    for m in matches:
                        if query_genome in m.name.split('.')[1]:
                            tblastn_file = m
                            break

        if not tblastn_file.exists():
            print(f"  Warning: TBLASTN file not found for {query_genome}")
            continue

        print(f"  Processing {query_genome} self-comparison: {tblastn_file.name}")

        # Parse TBLASTN hits
        hits = parse_tblastn_file(tblastn_file, query_genome, target_genome)
        print(f"    Found {len(hits)} TBLASTN hits (>={MIN_IDENTITY}% identity)")

        # Get target loci
        target_loci = loci_by_genome.get(target_genome)
        if target_loci is None or target_loci.empty:
            continue

        # Find overlapping loci for each hit
        for hit in hits:
            scaffold_loci = target_loci[target_loci['scaffold'] == hit.subject]

            for _, locus in scaffold_loci.iterrows():
                locus_id = locus['locus_id']
                locus_start = locus['start']
                locus_end = locus['end']
                locus_length = locus['length']

                overlap = calculate_overlap(hit.sstart, hit.send, locus_start, locus_end)

                if overlap >= MIN_OVERLAP_BP:
                    coverage = 100 * overlap / locus_length
                    if coverage >= COVERAGE_THRESHOLD:
                        # Store max identity per gene
                        current_identity = locus_gene_overlaps[locus_id].get(hit.query, 0)
                        if hit.identity > current_identity:
                            locus_gene_overlaps[locus_id][hit.query] = hit.identity

    # Update DataFrame with results
    overlap_count = 0
    for idx, row in loci_df.iterrows():
        locus_id = row['locus_id']
        gene_identities = locus_gene_overlaps.get(locus_id, {})

        if gene_identities:
            loci_df.at[idx, 'has_gene_overlap'] = True
            loci_df.at[idx, 'gene_overlap_count'] = len(gene_identities)
            loci_df.at[idx, 'gene_overlap_ids'] = ';'.join(sorted(gene_identities.keys()))

            # Find best gene (highest identity)
            best_gene = max(gene_identities, key=gene_identities.get)
            max_identity = gene_identities[best_gene]
            loci_df.at[idx, 'gene_overlap_max_identity'] = max_identity
            loci_df.at[idx, 'gene_overlap_best_gene'] = best_gene
            overlap_count += 1

    print(f"  Loci with gene overlap: {overlap_count} / {len(loci_df)}")

    return loci_df


def load_tblastn_config(base_dir: Path) -> Dict[str, str]:
    """
    Determine TBLASTN file naming pattern for each genome.

    Returns dict mapping genome -> target file prefix
    """
    tblastn_dir = base_dir / 'NLRgenes_mapping_out'

    config = {
        'EV_mazia': 'EV.mazia',
        'EV_bedadeti': 'EV.bedadeti',
        'MA': 'MA',
        'MB': 'MB'
    }

    return config
