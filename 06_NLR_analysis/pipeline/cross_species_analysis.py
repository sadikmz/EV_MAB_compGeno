#!/usr/bin/env python3
"""
Cross-species NLR loci analysis module.

This module analyzes:
- Cross-species NLR loci homology
- Non-NLR region hits
- Species-specific and orphan loci identification

"""

import os
from pathlib import Path
from typing import Dict, List, Tuple, Set, Optional
from collections import defaultdict
from dataclasses import dataclass, field
import pandas as pd

from config import (
    GENOMES, SPECIES_GROUPS, BLASTN_LOCI_DIR,
    BLASTN_MIN_IDENTITY, MIN_OVERLAP_BP,
    PARALOG_MIN_IDENTITY, PARALOG_MIN_COVERAGE,
    get_cross_species_pairs, get_within_group_pairs,
)


@dataclass
class BlastnHit:
    """Represents a BLASTN hit."""
    query: str
    subject: str
    pident: float
    length: int
    qstart: int
    qend: int
    sstart: int
    send: int
    evalue: float
    bitscore: float


@dataclass
class NLRLocus:
    """Represents an NLR locus with cross-genome mapping results."""
    locus_id: str
    genome: str
    scaffold: str
    start: int
    end: int
    length: int
    status: str
    nlr_class: str
    motifs: str

    # Same-genome NLR paralog analysis (BLASTN loci vs loci, same genome)
    has_same_genome_multi_nlr_hits: bool = False  # True if locus has BLASTN hits to OTHER NLR loci in SAME genome
    same_genome_nlr_hit_loci: List[str] = field(default_factory=list)
    same_genome_nlr_max_identity: float = 0.0

    has_within_group_hit: bool = False
    within_group_loci: List[str] = field(default_factory=list)
    within_group_genomes: Set[str] = field(default_factory=set)

    has_cross_species_hit: bool = False
    cross_species_loci: List[str] = field(default_factory=list)
    cross_species_genomes: Set[str] = field(default_factory=set)
    cross_species_max_identity: float = 0.0

    has_cross_species_non_nlr_hit: bool = False
    non_nlr_hit_count: int = 0
    non_nlr_hit_regions: List[str] = field(default_factory=list)

    # Gene overlap (TBLASTN)
    has_gene_overlap: bool = False
    gene_overlap_count: int = 0
    gene_overlap_ids: List[str] = field(default_factory=list)
    gene_overlap_max_identity: float = 0.0
    gene_overlap_best_gene: str = ""

    # NCBI BLASTX results (protein database)
    ncbi_blastx_hit: bool = False
    ncbi_blastx_top_hit: str = ""
    ncbi_blastx_top_pident: float = 0.0
    ncbi_blastx_top_evalue: float = 0.0
    ncbi_blastx_top_bitscore: float = 0.0
    ncbi_blastx_top_description: str = ""

    # NCBI BLASTN results (nucleotide database)
    ncbi_blastn_hit: bool = False
    ncbi_blastn_top_hit: str = ""
    ncbi_blastn_top_pident: float = 0.0
    ncbi_blastn_top_evalue: float = 0.0
    ncbi_blastn_top_bitscore: float = 0.0
    ncbi_blastn_top_description: str = ""

    # Combined NCBI BLAST results
    ncbi_blast_hit: bool = False  # True if either BLASTX or BLASTN has hits
    ncbi_hit_count: int = 0
    is_disease_resistance: bool = False
    dr_gene_family: str = ""
    ncbi_selection_reason: str = ""

    # Classification
    is_singleton: bool = False
    is_species_specific: bool = False
    is_orphan: bool = False
    classification: str = ""

    # Redundancy tracking (duplicate locus IDs in source FASTAs)
    redundant_NLR_loci_prediction: bool = False


def parse_blastn_file(filepath: Path, min_identity: float = BLASTN_MIN_IDENTITY) -> List[BlastnHit]:
    """
    Parse a BLASTN output file.

    Args:
        filepath: Path to BLASTN tabular output
        min_identity: Minimum % identity to include

    Returns:
        List of BlastnHit objects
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
                pident = float(fields[2])
                if pident < min_identity:
                    continue

                hit = BlastnHit(
                    query=fields[0],
                    subject=fields[1],
                    pident=pident,
                    length=int(fields[3]),
                    qstart=int(fields[6]),
                    qend=int(fields[7]),
                    sstart=int(fields[8]),
                    send=int(fields[9]),
                    evalue=float(fields[10]),
                    bitscore=float(fields[11])
                )
                hits.append(hit)
            except (ValueError, IndexError):
                continue

    return hits


def check_overlap(
    hit_start: int,
    hit_end: int,
    loci_list: List[Tuple[int, int, str]],
    min_overlap: int = MIN_OVERLAP_BP
) -> Tuple[bool, List[str]]:
    """
    Check if a BLASTN hit overlaps with any NLR locus.

    Args:
        hit_start: Hit start position
        hit_end: Hit end position
        loci_list: List of (start, end, locus_id) tuples
        min_overlap: Minimum overlap in bp

    Returns:
        Tuple of (overlaps, list of overlapping locus IDs)
    """
    # Normalize coordinates
    hit_start, hit_end = min(hit_start, hit_end), max(hit_start, hit_end)

    overlapping = []
    for locus_start, locus_end, locus_id in loci_list:
        overlap_start = max(hit_start, locus_start)
        overlap_end = min(hit_end, locus_end)
        overlap_bp = max(0, overlap_end - overlap_start)

        if overlap_bp >= min_overlap:
            overlapping.append(locus_id)

    return len(overlapping) > 0, overlapping


def load_nlr_loci_by_scaffold(
    loci: List[NLRLocus]
) -> Dict[str, Dict[str, List[Tuple[int, int, str]]]]:
    """
    Organize NLR loci by genome and scaffold for efficient lookup.

    Args:
        loci: List of NLRLocus objects

    Returns:
        Dict: {genome: {scaffold: [(start, end, locus_id), ...]}}
    """
    organized = defaultdict(lambda: defaultdict(list))
    seen = set()
    for locus in loci:
        key = (locus.genome, locus.scaffold, locus.start, locus.end, locus.locus_id)
        if key not in seen:
            seen.add(key)
            organized[locus.genome][locus.scaffold].append(
                (locus.start, locus.end, locus.locus_id)
            )
    return organized


def analyze_cross_species_hits(
    loci: List[NLRLocus],
    blastn_dir: Path = BLASTN_LOCI_DIR
) -> List[NLRLocus]:
    """
    Analyze cross-species BLASTN hits for all NLR loci.

    This identifies:
    - Loci with hits to NLR regions in other species
    - Loci with hits to non-NLR regions in other species
    - Species-specific loci (no cross-species hits)

    Args:
        loci: List of NLRLocus objects
        blastn_dir: Directory with BLASTN output files

    Returns:
        Updated list of NLRLocus objects
    """
    print("\nAnalyzing cross-species BLASTN hits...")

    # Organize loci by genome and scaffold
    loci_by_scaffold = load_nlr_loci_by_scaffold(loci)
    loci_by_id = defaultdict(list)
    for l in loci:
        if l.genome in GENOMES:
            loci_by_id[(l.genome, l.locus_id)].append(l)

    for query_genome, target_genome in get_cross_species_pairs():
        target_config = GENOMES[target_genome]
        blastn_file = blastn_dir / f"{query_genome}.{target_config['fasta_suffix']}.e5.blastn.out"

        if not blastn_file.exists():
            print(f"  Warning: {blastn_file.name} not found")
            continue

        hits = parse_blastn_file(blastn_file)
        print(f"  {query_genome} -> {target_genome}: {len(hits)} hits")

        for hit in hits:
            matched_loci = loci_by_id.get((query_genome, hit.query))
            if not matched_loci:
                continue

            target_loci = loci_by_scaffold[target_genome].get(hit.subject, [])
            overlaps_nlr, overlapping = check_overlap(hit.sstart, hit.send, target_loci)
            region = f"{target_genome}:{hit.subject}:{hit.sstart}-{hit.send}"

            for locus in matched_loci:
                locus.has_cross_species_hit = True
                locus.cross_species_genomes.add(target_genome)
                if hit.pident > locus.cross_species_max_identity:
                    locus.cross_species_max_identity = hit.pident
                if overlaps_nlr:
                    for ov in overlapping:
                        if ov not in locus.cross_species_loci:
                            locus.cross_species_loci.append(ov)
                else:
                    locus.has_cross_species_non_nlr_hit = True
                    locus.non_nlr_hit_count += 1
                    if len(locus.non_nlr_hit_regions) < 5 and region not in locus.non_nlr_hit_regions:
                        locus.non_nlr_hit_regions.append(region)

    return loci


def analyze_within_group_hits(
    loci: List[NLRLocus],
    blastn_dir: Path = BLASTN_LOCI_DIR
) -> List[NLRLocus]:
    """
    Analyze within-species-group BLASTN hits.

    Args:
        loci: List of NLRLocus objects
        blastn_dir: Directory with BLASTN output files

    Returns:
        Updated list of NLRLocus objects
    """
    print("\nAnalyzing within-group BLASTN hits...")

    loci_by_id = defaultdict(list)
    for l in loci:
        loci_by_id[(l.genome, l.locus_id)].append(l)
    loci_by_scaffold = load_nlr_loci_by_scaffold(loci)

    for query_genome, target_genome in get_within_group_pairs():
        target_config = GENOMES[target_genome]
        blastn_file = blastn_dir / f"{query_genome}.{target_config['fasta_suffix']}.e5.blastn.out"

        if not blastn_file.exists():
            continue

        hits = parse_blastn_file(blastn_file)
        print(f"  {query_genome} -> {target_genome}: {len(hits)} hits")

        for hit in hits:
            matched_loci = loci_by_id.get((query_genome, hit.query))
            if not matched_loci:
                continue
            target_loci = loci_by_scaffold[target_genome].get(hit.subject, [])
            overlaps, overlapping = check_overlap(hit.sstart, hit.send, target_loci)
            if overlaps:
                for locus in matched_loci:
                    locus.has_within_group_hit = True
                    locus.within_group_genomes.add(target_genome)
                    for ov in overlapping:
                        if ov not in locus.within_group_loci:
                            locus.within_group_loci.append(ov)

    return loci


def analyze_same_genome_hits(
    loci: List[NLRLocus],
    blastn_dir: Path = BLASTN_LOCI_DIR,
    min_identity: float = PARALOG_MIN_IDENTITY,
    min_coverage: float = PARALOG_MIN_COVERAGE
) -> List[NLRLocus]:
    """
    Analyze same-genome BLASTN hits to identify NLR paralogs.

    This determines whether each NLR locus has BLASTN hits to OTHER NLR loci
    within the SAME genome (i.e., paralogs). A locus is a "singleton" if it
    has no such hits.

    Args:
        loci: List of NLRLocus objects
        blastn_dir: Directory with BLASTN output files
        min_identity: Minimum % identity threshold (default 25%)
        min_coverage: Minimum target locus coverage threshold (default 25%)
            Coverage = overlap_bp / target_locus_length

    Returns:
        Updated list of NLRLocus objects with has_same_genome_multi_nlr_hits set
    """
    print(f"\nAnalyzing same-genome BLASTN hits (paralog detection)...")
    print(f"  Thresholds: identity >= {min_identity}%, target coverage >= {min_coverage}%")

    loci_by_id = defaultdict(list)
    for l in loci:
        loci_by_id[(l.genome, l.locus_id)].append(l)
    loci_by_scaffold = load_nlr_loci_by_scaffold(loci)

    for genome, gconfig in GENOMES.items():
        fasta_suffix = gconfig.get('fasta_suffix', f"{genome}.fna")
        blastn_file = blastn_dir / f"{genome}.{fasta_suffix}.e5.blastn.out"

        if not blastn_file.exists():
            print(f"  WARNING: Self-comparison file not found: {blastn_file}")
            continue

        hits = parse_blastn_file(blastn_file, min_identity=min_identity)
        print(f"  {genome} self-comparison: {len(hits)} hits (after identity filter)")

        # Track which loci have hits to OTHER loci
        paralog_hits = 0
        for hit in hits:
            matched_loci = loci_by_id.get((genome, hit.query))
            if not matched_loci:
                continue

            # Normalize hit coordinates
            hit_start = min(hit.sstart, hit.send)
            hit_end = max(hit.sstart, hit.send)

            # Check overlaps with target loci on the same scaffold
            target_loci = loci_by_scaffold[genome].get(hit.subject, [])

            for target_start, target_end, target_locus_id in target_loci:
                # Skip self-hits
                if target_locus_id == hit.query:
                    continue

                # Calculate overlap
                overlap_start = max(hit_start, target_start)
                overlap_end = min(hit_end, target_end)
                overlap_bp = max(0, overlap_end - overlap_start)

                if overlap_bp < MIN_OVERLAP_BP:
                    continue

                # Calculate target coverage (overlap_bp / target_locus_length)
                target_length = target_end - target_start
                target_coverage = (overlap_bp / target_length) * 100 if target_length > 0 else 0

                if target_coverage < min_coverage:
                    continue

                paralog_hits += 1
                for locus in matched_loci:
                    locus.has_same_genome_multi_nlr_hits = True
                    if target_locus_id not in locus.same_genome_nlr_hit_loci:
                        locus.same_genome_nlr_hit_loci.append(target_locus_id)
                    locus.same_genome_nlr_max_identity = max(
                        locus.same_genome_nlr_max_identity, hit.pident
                    )

        print(f"    Paralog relationships detected: {paralog_hits}")

    # Count singletons
    singleton_count = sum(1 for l in loci if not l.has_same_genome_multi_nlr_hits)
    paralog_count = sum(1 for l in loci if l.has_same_genome_multi_nlr_hits)
    print(f"  Singletons (no same-genome paralogs): {singleton_count}")
    print(f"  With paralogs: {paralog_count}")

    return loci


def classify_loci(loci: List[NLRLocus]) -> List[NLRLocus]:
    """
    Classify NLR loci based on cross-genome analysis.

    Classifications:
    - CONSERVED_ANNOTATED: Has gene overlap and cross-species NLR hits
    - CONSERVED_UNANNOTATED: No gene but has cross-species NLR hits
    - SPECIES_SPECIFIC_ANNOTATED: Has gene but no cross-species NLR hits
    - SPECIES_SPECIFIC_UNANNOTATED: No gene and no cross-species hits
    - WITHIN_GROUP_ONLY: Only has within-group hits
    - SINGLETON: No hits to any other loci

    Args:
        loci: List of NLRLocus objects

    Returns:
        Updated list with classifications
    """
    print("\nClassifying NLR loci...")

    for locus in loci:
        has_gene = locus.has_gene_overlap
        has_cross = bool(locus.cross_species_loci)
        has_within = locus.has_within_group_hit
        has_same_genome_paralogs = locus.has_same_genome_multi_nlr_hits

        # Set is_singleton based on same-genome paralog analysis
        # A singleton has NO BLASTN hits to OTHER NLR loci in the SAME genome
        locus.is_singleton = not has_same_genome_paralogs

        # Determine classification
        if has_gene and has_cross:
            locus.classification = "CONSERVED_ANNOTATED"
        elif not has_gene and has_cross:
            locus.classification = "CONSERVED_UNANNOTATED"
        elif has_gene and has_within and not has_cross:
            locus.classification = "WITHIN_GROUP_ANNOTATED"
        elif not has_gene and has_within and not has_cross:
            locus.classification = "WITHIN_GROUP_UNANNOTATED"
        elif has_gene and not has_cross and not has_within:
            locus.classification = "SPECIES_SPECIFIC_ANNOTATED"
        elif not has_gene and not has_cross and not has_within:
            locus.classification = "SINGLETON"

        # Set flags
        if not has_cross:
            locus.is_species_specific = True

        if not has_gene and not has_cross:
            locus.is_orphan = True

    # Print summary
    classifications = defaultdict(int)
    for locus in loci:
        classifications[locus.classification] += 1

    print("\nClassification summary:")
    for cls, count in sorted(classifications.items()):
        print(f"  {cls}: {count}")

    return loci


def get_species_specific_loci(
    loci: List[NLRLocus],
    genome: Optional[str] = None
) -> List[NLRLocus]:
    """
    Get species-specific loci (no cross-species homology).

    Args:
        loci: List of NLRLocus objects
        genome: Optional filter by genome

    Returns:
        Filtered list of species-specific loci
    """
    specific = [l for l in loci if l.is_species_specific]
    if genome:
        specific = [l for l in specific if l.genome == genome]
    return specific


def get_orphan_loci(loci: List[NLRLocus]) -> List[NLRLocus]:
    """
    Get orphan loci (no gene annotation support).

    Args:
        loci: List of NLRLocus objects

    Returns:
        Filtered list of orphan loci
    """
    return [l for l in loci if not l.has_gene_overlap]
