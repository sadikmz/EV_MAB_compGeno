#!/usr/bin/env python3
"""Regression and integration test suite for the NLR analysis pipeline."""

import sys
import tempfile
from pathlib import Path

PACKAGE_ROOT = Path(__file__).resolve().parent.parent
PIPELINE_DIR = PACKAGE_ROOT / "pipeline"
UTILS_DIR = PACKAGE_ROOT / "utils"
STANDALONE_DIR = UTILS_DIR / "standalone"

sys.path.insert(0, str(PIPELINE_DIR))
sys.path.insert(0, str(UTILS_DIR))
sys.path.insert(0, str(STANDALONE_DIR))

import config
from run_pipeline import (
    configure_data_dir,
    determine_nlr_class,
    load_all_nlr_loci,
    run_cross_genome_analysis,
    run_gene_overlap_analysis,
    run_blastx_analysis,
    generate_output_files,
)
from cross_species_analysis import classify_loci
from blastx_parser import _parse_ncbi_web_format
from fasta_utils import parse_locus_ids


def test_motif_classification() -> bool:
    """Verify Steuernagel motif combinations map to expected NLR classes."""
    cases = [
        ("16,1,2,7,9,14", "complete", "CNL"),
        ("13,1,7,9,14", "complete", "TNL"),
        ("1,7,9,14", "complete", "NL"),
        ("1,14", "complete", "N"),
        ("16,1,2", "complete", "CN"),
        ("13,1,7", "complete", "TN"),
        ("999", "complete", "Other"),
    ]
    for motifs, status, expected in cases:
        got = determine_nlr_class(motifs, status)
        assert got == expected, f"Motifs {motifs}: expected {expected}, got {got}"
    return True


def test_web_blast_qend_parsing() -> bool:
    """Verify multi-line web BLAST Query alignments record true end coordinates."""
    sample_web = """BLASTX 2.15.0+
Query= Contig_1461:4401-4719
Length=318

>XP_064969251.1 disease resistance protein RGA2-like
Length=980

 Score = 120 bits (300),  Expect = 1e-28
 Identities = 65/100 (65%), Positives = 78/100 (78%)

Query  4    ATGCCGTA  63
Sbjct  10   MPV-----  29

Query  64   CGATCGAT  303
Sbjct  30   RS------  109
"""
    parsed = _parse_ncbi_web_format(sample_web, "blastx")
    hit = parsed["Contig_1461:4401-4719"].hits[0]
    assert hit.qstart == 4 and hit.qend == 303, (hit.qstart, hit.qend)
    assert round(hit.qcov, 1) == round(300 / 318 * 100, 1)
    return True


def test_end_to_end_manuscript_counts() -> bool:
    """Run full pipeline offline on bundled data and verify manuscript counts."""
    configure_data_dir(PACKAGE_ROOT / "data")
    loci = load_all_nlr_loci()
    assert len(loci) == 346, f"Expected 346 total locus calls, got {len(loci)}"
    unique_loci = [l for l in loci if not l.redundant_NLR_loci_prediction]
    assert len(unique_loci) == 341, f"Expected 341 unique loci, got {len(unique_loci)}"

    loci = run_cross_genome_analysis(loci)
    loci = run_gene_overlap_analysis(loci)
    loci = classify_loci(loci)
    loci = run_blastx_analysis(loci, offline=True)

    # 1. Execution-order regression check: *_ANNOTATED classes must be populated
    annotated_cls = [l for l in loci if l.classification.endswith("_ANNOTATED")]
    assert len(annotated_cls) > 0, "Expected non-zero *_ANNOTATED classifications"

    # 2. Symmetric within-group regression check: both genomes in each group must have hits
    for g in ("EV_mazia", "EV_bedadeti", "MA", "MB"):
        assert any(l.has_within_group_hit for l in loci if l.genome == g), f"Missing within-group hits for {g}"

    # 3. Exact self-genome TBLASTN unique locus overlap counts (Results Section 3.6)
    expected_unique = {
        "EV_bedadeti": (58, 48, 10),
        "EV_mazia": (64, 55, 9),
        "MB": (92, 66, 26),
        "MA": (127, 106, 21),
    }
    for g, (exp_tot, exp_sup, exp_unsup) in expected_unique.items():
        gl = [l for l in unique_loci if l.genome == g]
        sup = sum(1 for l in gl if l.has_gene_overlap)
        unsup = sum(1 for l in gl if not l.has_gene_overlap)
        assert (len(gl), sup, unsup) == (exp_tot, exp_sup, exp_unsup), (g, len(gl), sup, unsup)

    # 4. Exact NCBI BLASTX/BLASTN validation counts on the 66 unsupported loci
    unsupported = [l for l in unique_loci if not l.has_gene_overlap]
    assert len(unsupported) == 66
    blast_hits = sum(1 for l in unsupported if l.ncbi_blast_hit)
    dr_hits = sum(1 for l in unsupported if l.is_disease_resistance)
    assert blast_hits == 65, f"Expected 65/66 BLAST hits, got {blast_hits}"
    assert dr_hits == 62, f"Expected 62/66 DR hits, got {dr_hits}"

    # 5. Verify orphan FASTA writes real nucleotide sequences (no N*1000 placeholders)
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_out = Path(tmpdir)
        generate_output_files(loci, tmp_out)
        orphan_fa = (tmp_out / "NLR_orphan_loci_for_NCBI_BLASTX.fasta").read_text()
        seqs = [line.strip() for line in orphan_fa.splitlines() if line.strip() and not line.startswith(">")]
        assert len(seqs) == 66, f"Expected 66 orphan FASTA sequences, got {len(seqs)}"
        assert all(set(s.upper()) != {"N"} for s in seqs), "Found placeholder N-only sequence!"
    return True


def test_fasta_utils() -> bool:
    res = parse_locus_ids(["Contig_244:314064-317161"])
    assert res[0] == ("Contig_244", 314064, 317161, "Contig_244:314064-317161")
    return True


def main() -> int:
    tests = [
        ("Motif-to-class mapping", test_motif_classification),
        ("Web BLAST qend coordinate parsing", test_web_blast_qend_parsing),
        ("FASTA locus ID utility", test_fasta_utils),
        ("End-to-end manuscript NLR counts & FASTA export", test_end_to_end_manuscript_counts),
    ]
    passed = 0
    for name, fn in tests:
        fn()
        print(f"[PASS] {name}")
        passed += 1
    print(f"All {passed}/{len(tests)} tests passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
