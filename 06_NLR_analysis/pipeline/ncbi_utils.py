#!/usr/bin/env python3
"""
NCBI utilities for fetching protein descriptions and annotations.

This module provides functions for:
- Fetching protein descriptions from NCBI using EFetch API
- Caching descriptions to avoid redundant API calls
- Classifying disease resistance genes based on descriptions

"""

import json
import time
import urllib.request
import urllib.error
from pathlib import Path
from typing import Dict, List, Set, Optional, Tuple

from config import (
    NCBI_EMAIL, NCBI_API_KEY, NCBI_BATCH_SIZE, NCBI_DELAY,
    NCBI_CACHE_FILE, DR_KEYWORDS, DR_FAMILY_PATTERNS
)


class NCBIProteinCache:
    """Cache for NCBI protein descriptions."""

    def __init__(self, cache_file: Path = NCBI_CACHE_FILE):
        self.cache_file = cache_file
        self.cache: Dict[str, str] = {}
        self.load()

    def load(self) -> None:
        """Load cache from file."""
        if self.cache_file.exists():
            try:
                with open(self.cache_file, 'r') as f:
                    self.cache = json.load(f)
                print(f"Loaded {len(self.cache)} cached descriptions")
            except (json.JSONDecodeError, IOError) as e:
                print(f"Warning: Could not load cache: {e}")
                self.cache = {}

    def save(self) -> None:
        """Save cache to file."""
        self.cache_file.parent.mkdir(parents=True, exist_ok=True)
        with open(self.cache_file, 'w') as f:
            json.dump(self.cache, f, indent=2)

    def get(self, accession: str) -> Optional[str]:
        """Get description for accession."""
        return self.cache.get(accession)

    def set(self, accession: str, description: str) -> None:
        """Set description for accession."""
        self.cache[accession] = description

    def get_missing(self, accessions: Set[str]) -> Set[str]:
        """Get accessions not in cache."""
        return accessions - set(self.cache.keys())


def fetch_protein_descriptions(
    accessions: List[str],
    cache: NCBIProteinCache,
    email: str = NCBI_EMAIL,
    api_key: Optional[str] = NCBI_API_KEY,
    batch_size: int = NCBI_BATCH_SIZE,
    delay: float = NCBI_DELAY,
    offline: bool = False,
) -> Dict[str, str]:
    """
    Fetch protein descriptions from NCBI for given accessions.

    Args:
        accessions: List of protein accession IDs
        cache: NCBIProteinCache instance
        email: Email for NCBI API (required)
        api_key: Optional API key for faster requests
        batch_size: Number of accessions per request
        delay: Seconds between requests

    Returns:
        Dict mapping accession to description
    """
    # Filter to accessions not in cache
    missing = cache.get_missing(set(accessions))

    if not missing:
        print("All accessions already cached")
        return {acc: cache.get(acc) or '' for acc in accessions}

    if offline or not email:
        reason = "offline mode enabled" if offline else "NCBI_EMAIL not set"
        print(f"Skipping live NCBI EFetch for {len(missing)} uncached accessions ({reason}); using cached entries.")
        return {acc: cache.get(acc) or '' for acc in accessions}

    print(f"\nFetching {len(missing)} protein descriptions from NCBI...")

    missing_list = list(missing)
    num_batches = (len(missing_list) + batch_size - 1) // batch_size

    for i in range(0, len(missing_list), batch_size):
        batch = missing_list[i:i + batch_size]
        batch_num = i // batch_size + 1

        # Build URL
        ids = ','.join(batch)
        url = (
            f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
            f"?db=protein&id={ids}&rettype=fasta&retmode=text"
            f"&email={email}"
        )
        if api_key:
            url += f"&api_key={api_key}"

        try:
            with urllib.request.urlopen(url, timeout=30) as response:
                content = response.read().decode('utf-8')

            # Parse FASTA headers
            for line in content.split('\n'):
                if line.startswith('>'):
                    parts = line[1:].split(' ', 1)
                    if len(parts) >= 2:
                        # Extract accession (handle formats like >XP_123456.1 or >gi|123|ref|XP_123456.1|)
                        acc_part = parts[0]
                        if '|' in acc_part:
                            # Handle gi|xxx|ref|accession| format
                            acc_fields = acc_part.split('|')
                            for j, field in enumerate(acc_fields):
                                if field in ('ref', 'gb', 'emb', 'dbj') and j + 1 < len(acc_fields):
                                    acc = acc_fields[j + 1].split('.')[0]
                                    break
                            else:
                                acc = acc_fields[-1] if acc_fields[-1] else acc_fields[-2]
                        else:
                            acc = acc_part.split('.')[0]

                        desc = parts[1] if len(parts) > 1 else ''

                        # Also store with version
                        cache.set(acc_part, desc)
                        cache.set(acc, desc)

            print(f"  Fetched batch {batch_num}/{num_batches}")

        except urllib.error.URLError as e:
            print(f"  Warning: Failed to fetch batch {batch_num}: {e}")

        # Rate limiting
        if i + batch_size < len(missing_list):
            time.sleep(delay)

    # Save updated cache
    cache.save()

    return {acc: cache.get(acc) or '' for acc in accessions}


def is_disease_resistance(description: str, keywords: List[str] = DR_KEYWORDS) -> bool:
    """
    Check if a protein description indicates disease resistance.

    Args:
        description: Protein description text
        keywords: List of keywords to search for

    Returns:
        True if description matches any DR keyword
    """
    if not description:
        return False

    desc_lower = description.lower()
    return any(kw.lower() in desc_lower for kw in keywords)


def get_dr_gene_family(description: str, patterns: Dict[str, List[str]] = DR_FAMILY_PATTERNS) -> str:
    """
    Extract disease resistance gene family from description.

    Args:
        description: Protein description text
        patterns: Dict mapping family names to keyword patterns

    Returns:
        Gene family name or empty string if not identified
    """
    if not description:
        return ""

    desc_lower = description.lower()

    # Check specific families first (more specific patterns)
    for family, keywords in patterns.items():
        for kw in keywords:
            if kw.lower() in desc_lower:
                return family

    # Generic classifications
    if 'resistance protein' in desc_lower:
        return 'Resistance protein'
    elif 'disease resistance' in desc_lower:
        return 'Disease resistance'
    elif any(term in desc_lower for term in ['nb-arc', 'nbarc', 'nbs-lrr']):
        return 'Other DR'

    return ""


def classify_blastx_hit(
    accession: str,
    pident: float,
    qcov: float,
    cache: NCBIProteinCache
) -> Tuple[bool, str, str]:
    """
    Classify a BLASTX hit as disease resistance or not.

    Args:
        accession: Protein accession ID
        pident: Percent identity
        qcov: Query coverage
        cache: NCBIProteinCache instance

    Returns:
        Tuple of (is_dr, family, description)
    """
    description = cache.get(accession) or ''
    is_dr = is_disease_resistance(description)
    family = get_dr_gene_family(description) if is_dr else ''

    return is_dr, family, description


def calculate_hit_score(pident: float, qcov: float) -> float:
    """
    Calculate combined score for BLASTX hit ranking.

    Args:
        pident: Percent identity
        qcov: Query coverage (0-100)

    Returns:
        Combined score (higher is better)
    """
    return pident * (qcov / 100.0)
