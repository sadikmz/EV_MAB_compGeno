#!/usr/bin/env python3
"""
NCBI BLASTX result parser with disease resistance prioritization.

This module parses NCBI BLASTX results and selects the best hit for each
locus, prioritizing disease resistance genes over hypothetical proteins.

"""

import os
import re
from pathlib import Path
from typing import Dict, List, Optional, Tuple, Set
from collections import defaultdict
from dataclasses import dataclass

from config import (
    BLASTX_DIR, BLASTX_SKIP_FILES, BLASTX_COMBINED_FILES,
    BLASTX_FILE_PATTERNS, BLASTX_MIN_IDENTITY,
)
from ncbi_utils import (
    NCBIProteinCache, fetch_protein_descriptions,
    is_disease_resistance, get_dr_gene_family, calculate_hit_score
)


@dataclass
class BlastxHit:
    """Represents a single BLASTX hit."""
    accession: str
    pident: float
    length: int
    qstart: int
    qend: int
    sstart: int
    send: int
    evalue: float
    bitscore: float
    qcov: float = 0.0
    score: float = 0.0

    def calculate_qcov(self, query_length: int) -> None:
        """Calculate query coverage percentage."""
        alignment_length = abs(self.qend - self.qstart) + 1
        self.qcov = (alignment_length / query_length) * 100 if query_length > 0 else 0

    def calculate_score(self) -> None:
        """Calculate combined score (pident * qcov)."""
        self.score = calculate_hit_score(self.pident, self.qcov)


@dataclass
class LocusBlastxResult:
    """BLAST results for a single locus (BLASTX or BLASTN)."""
    locus_id: str
    query_length: int
    hits: List[BlastxHit]
    blast_type: str = "blastx"  # "blastx" or "blastn"
    best_hit: Optional[BlastxHit] = None
    best_dr_hit: Optional[BlastxHit] = None
    is_dr_prioritized: bool = False


def is_valid_blastx_file(filepath: Path) -> bool:
    """
    Check if a BLASTX file is valid (plain-text BLAST output).

    Args:
        filepath: Path to BLASTX file

    Returns:
        True if file should be processed
    """
    filename = filepath.name

    # Check skip list
    if filename in BLASTX_SKIP_FILES:
        return False

    # Check if ZIP file (binary archive)
    try:
        with open(filepath, 'rb') as f:
            header = f.read(2)
            if header == b'PK':  # ZIP signature
                return False
    except IOError:
        return False

    return True


def parse_blastx_file(filepath: Path) -> Dict[str, LocusBlastxResult]:
    """
    Parse a single BLAST output file (BLASTX or BLASTN).

    Expected format: NCBI BLAST tabular output with standard columns
    or NCBI web BLAST alignment format.

    Args:
        filepath: Path to BLAST file

    Returns:
        Dict mapping locus_id to LocusBlastxResult
    """
    results = {}

    if not is_valid_blastx_file(filepath):
        return results

    current_query = None
    current_length = 0
    hits = []

    with open(filepath, 'r') as f:
        content = f.read()

    # Detect BLAST type from content
    blast_type = "blastx"  # default
    if '# blastn' in content.lower() or 'BLASTN' in content:
        blast_type = "blastn"
    elif '# blastx' in content.lower() or 'BLASTX' in content:
        blast_type = "blastx"

    # Detect format and parse
    if 'Query=' in content or 'BLASTP' in content or 'BLASTX' in content or 'BLASTN' in content:
        # NCBI web format
        results = _parse_ncbi_web_format(content, blast_type)
    else:
        # Tabular format
        results = _parse_tabular_format(content, blast_type)

    return results


def _parse_ncbi_web_format(content: str, blast_type: str = "blastx") -> Dict[str, LocusBlastxResult]:
    """Parse NCBI web BLAST alignment format."""
    results = {}

    # Split by Query
    query_blocks = re.split(r'Query=\s*', content)

    for block in query_blocks[1:]:  # Skip first empty block
        lines = block.strip().split('\n')
        if not lines:
            continue

        # Extract query info
        query_line = lines[0].strip()
        locus_id = query_line.split()[0] if query_line else None
        if not locus_id:
            continue

        # Find query length
        query_length = 0
        for line in lines[:20]:
            if 'Length=' in line:
                match = re.search(r'Length=(\d+)', line)
                if match:
                    query_length = int(match.group(1))
                    break

        # Parse hits
        hits = []
        current_hit = None

        for i, line in enumerate(lines):
            # New hit starts with ">"
            if line.startswith('>'):
                if current_hit:
                    hits.append(current_hit)

                # Extract accession
                parts = line[1:].split()
                accession = parts[0] if parts else ''
                # Clean up accession
                if '|' in accession:
                    acc_parts = accession.split('|')
                    accession = acc_parts[-1] if acc_parts[-1] else acc_parts[-2]

                current_hit = BlastxHit(
                    accession=accession,
                    pident=0.0, length=0,
                    qstart=0, qend=0, sstart=0, send=0,
                    evalue=0.0, bitscore=0.0
                )

            # Parse identity line
            elif current_hit and 'Identities' in line:
                match = re.search(r'(\d+)/(\d+)\s*\((\d+)%\)', line)
                if match:
                    current_hit.length = int(match.group(2))
                    current_hit.pident = float(match.group(3))

            # Parse score line
            elif current_hit and 'Score' in line and 'Expect' in line:
                score_match = re.search(r'Score\s*=\s*([\d.]+)', line)
                evalue_match = re.search(r'Expect\s*=\s*([\d.e\-]+)', line)
                if score_match:
                    current_hit.bitscore = float(score_match.group(1))
                if evalue_match:
                    try:
                        current_hit.evalue = float(evalue_match.group(1))
                    except ValueError:
                        current_hit.evalue = 0.0

            # Parse query range (Query <start> <seq> <end>)
            elif current_hit and line.strip().startswith('Query'):
                match_pair = re.search(r'Query\s+(\d+)\s+\S+\s+(\d+)', line)
                if match_pair:
                    start_pos = int(match_pair.group(1))
                    end_pos = int(match_pair.group(2))
                    if current_hit.qstart == 0:
                        current_hit.qstart = start_pos
                    current_hit.qend = end_pos
                else:
                    match_single = re.search(r'Query\s+(\d+)', line)
                    if match_single:
                        pos = int(match_single.group(1))
                        if current_hit.qstart == 0:
                            current_hit.qstart = pos
                        current_hit.qend = pos

        # Add last hit
        if current_hit:
            hits.append(current_hit)

        # Calculate coverage and score for each hit
        for hit in hits:
            hit.calculate_qcov(query_length)
            hit.calculate_score()

        if hits:
            results[locus_id] = LocusBlastxResult(
                locus_id=locus_id,
                query_length=query_length,
                hits=hits,
                blast_type=blast_type
            )

    return results


def _parse_tabular_format(content: str, blast_type: str = "blastx") -> Dict[str, LocusBlastxResult]:
    """Parse BLAST tabular format (outfmt 6)."""
    results = defaultdict(list)

    for line in content.strip().split('\n'):
        if line.startswith('#') or not line.strip():
            continue

        fields = line.split('\t')
        if len(fields) < 12:
            continue

        try:
            locus_id = fields[0]
            hit = BlastxHit(
                accession=fields[1],
                pident=float(fields[2]),
                length=int(fields[3]),
                qstart=int(fields[6]),
                qend=int(fields[7]),
                sstart=int(fields[8]),
                send=int(fields[9]),
                evalue=float(fields[10]),
                bitscore=float(fields[11])
            )
            results[locus_id].append(hit)
        except (ValueError, IndexError):
            continue

    # Convert to LocusBlastxResult
    final_results = {}
    for locus_id, hits in results.items():
        # Estimate query length from max qend
        query_length = max(h.qend for h in hits) if hits else 0

        for hit in hits:
            hit.calculate_qcov(query_length)
            hit.calculate_score()

        final_results[locus_id] = LocusBlastxResult(
            locus_id=locus_id,
            query_length=query_length,
            hits=hits,
            blast_type=blast_type
        )

    return final_results


def parse_all_blastx_files(
    blastx_dir: Path = BLASTX_DIR
) -> Tuple[Dict[str, LocusBlastxResult], Dict[str, LocusBlastxResult]]:
    """
    Parse all BLAST files in directory, separating BLASTX and BLASTN results.

    Args:
        blastx_dir: Directory containing BLAST result files

    Returns:
        Tuple of (blastx_results, blastn_results) dicts mapping locus_id to LocusBlastxResult
    """
    blastx_results = {}
    blastn_results = {}

    if not blastx_dir.exists():
        print(f"Warning: BLASTX directory not found: {blastx_dir}")
        return blastx_results, blastn_results

    # Prefer combined BLAST files if present to avoid double-counting individual chunks
    combined_present = [
        blastx_dir / fn for fn in BLASTX_COMBINED_FILES
        if (blastx_dir / fn).exists() and is_valid_blastx_file(blastx_dir / fn)
    ]
    if combined_present:
        blastx_files = combined_present
    else:
        blastx_files = []
        for pattern in BLASTX_FILE_PATTERNS:
            for f in blastx_dir.glob(pattern):
                if f not in blastx_files and is_valid_blastx_file(f):
                    blastx_files.append(f)

    print(f"\nParsing {len(blastx_files)} BLAST files...")

    for filepath in sorted(blastx_files):
        if not is_valid_blastx_file(filepath):
            print(f"  Skipping: {filepath.name} (skipped)")
            continue

        print(f"  Parsing: {filepath.name}")
        results = parse_blastx_file(filepath)
        print(f"    Found {len(results)} loci with hits")

        # Merge results into appropriate dict based on blast_type
        for locus_id, result in results.items():
            target_dict = blastx_results if result.blast_type == "blastx" else blastn_results

            if locus_id in target_dict:
                existing_keys = {
                    (h.accession, h.pident, h.length, h.qstart, h.qend, h.sstart, h.send, h.bitscore)
                    for h in target_dict[locus_id].hits
                }
                for h in result.hits:
                    hk = (h.accession, h.pident, h.length, h.qstart, h.qend, h.sstart, h.send, h.bitscore)
                    if hk not in existing_keys:
                        existing_keys.add(hk)
                        target_dict[locus_id].hits.append(h)
            else:
                target_dict[locus_id] = result

    print(f"\nTotal: {len(blastx_results)} loci with BLASTX hits")
    print(f"Total: {len(blastn_results)} loci with BLASTN hits")

    return blastx_results, blastn_results


def select_best_hits(
    results: Dict[str, LocusBlastxResult],
    cache: NCBIProteinCache
) -> Dict[str, LocusBlastxResult]:
    """
    Select best hit for each locus, prioritizing DR genes.

    Args:
        results: Dict of BLASTX results
        cache: NCBI protein cache with descriptions

    Returns:
        Updated results with best_hit and best_dr_hit set
    """
    print("\nSelecting best hits (prioritizing disease resistance)...")

    dr_prioritized = 0
    non_dr_selected = 0

    for locus_id, result in results.items():
        if not result.hits:
            continue

        # Filter by minimum identity
        valid_hits = [h for h in result.hits if h.pident >= BLASTX_MIN_IDENTITY]
        if not valid_hits:
            valid_hits = result.hits  # Fall back to all hits

        # Separate DR and non-DR hits
        dr_hits = []
        non_dr_hits = []

        for hit in valid_hits:
            desc = cache.get(hit.accession) or ''
            if is_disease_resistance(desc):
                dr_hits.append(hit)
            else:
                non_dr_hits.append(hit)

        # Sort by score (pident * coverage)
        dr_hits.sort(key=lambda x: x.score, reverse=True)
        non_dr_hits.sort(key=lambda x: x.score, reverse=True)

        # Select best hits
        result.best_dr_hit = dr_hits[0] if dr_hits else None
        result.best_hit = non_dr_hits[0] if non_dr_hits else None

        # Prioritize DR hit as final selection
        if dr_hits:
            result.best_hit = dr_hits[0]
            result.is_dr_prioritized = True
            dr_prioritized += 1
        elif non_dr_hits:
            result.best_hit = non_dr_hits[0]
            result.is_dr_prioritized = False
            non_dr_selected += 1

    print(f"  DR-prioritized: {dr_prioritized}")
    print(f"  Non-DR (no DR available): {non_dr_selected}")

    return results


def get_all_accessions(results: Dict[str, LocusBlastxResult]) -> Set[str]:
    """Get all unique accessions from BLASTX results."""
    accessions = set()
    for result in results.values():
        for hit in result.hits:
            accessions.add(hit.accession)
    return accessions


def summarize_dr_results(
    results: Dict[str, LocusBlastxResult],
    cache: NCBIProteinCache
) -> Dict[str, Dict]:
    """
    Summarize disease resistance classification results.

    Args:
        results: Dict of BLASTX results with best hits selected
        cache: NCBI protein cache

    Returns:
        Dict with summary statistics
    """
    summary = {
        'total_loci': len(results),
        'with_dr_hit': 0,
        'without_dr_hit': 0,
        'dr_families': defaultdict(int),
        'by_genome': defaultdict(lambda: {'total': 0, 'dr': 0})
    }

    for locus_id, result in results.items():
        if not result.best_hit:
            continue

        # Extract genome from locus_id
        # Format: scaffold:start-end or genome_scaffold:start-end
        genome = 'Unknown'
        if locus_id.startswith('Contig_') or locus_id.startswith('JTFG'):
            genome = 'EV_mazia' if 'Contig_' in locus_id else 'EV_bedadeti'
        elif locus_id.startswith('chr'):
            genome = 'MA'
        elif locus_id.startswith('Bchr'):
            genome = 'MB'

        summary['by_genome'][genome]['total'] += 1

        desc = cache.get(result.best_hit.accession) or ''
        if is_disease_resistance(desc):
            summary['with_dr_hit'] += 1
            summary['by_genome'][genome]['dr'] += 1
            family = get_dr_gene_family(desc)
            if family:
                summary['dr_families'][family] += 1
        else:
            summary['without_dr_hit'] += 1

    return summary
