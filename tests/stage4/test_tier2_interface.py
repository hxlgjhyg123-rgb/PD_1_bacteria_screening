"""TDD tests for tier2_interface.interface_pd1_residues."""
import glob
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts.stage4.tier2_interface import (
    interface_pd1_residues,
    CANONICAL_PD1_TO_PDL1,
)

A0A7W6HUA9_PDB = glob.glob(
    "results/stage3/adhoc/A0A7W6HUA9_pdl1/**/*_unrelaxed_rank_001_*.pdb",
    recursive=True
)[0]


def test_interface_pd1_residues_a0a7w6hua9():
    """A0A7W6HUA9 rank_001 should hit canonical PD-1 footprint 7/9."""
    pd1_resi, query_resi = interface_pd1_residues(
        A0A7W6HUA9_PDB,
        pd1_chain="A",
        query_chain="B",
        pd1_uniprot_offset=24,  # construct starts at UniProt 25
        cutoff_A=4.5,
    )
    canon_hits = sorted(set(pd1_resi) & CANONICAL_PD1_TO_PDL1)
    assert len(canon_hits) == 7, f"expected 7 canonical hits, got {canon_hits}"
    # specific residues we observed in the audit
    for r in (66, 68, 78, 85, 132, 134, 136):
        assert r in canon_hits, f"missing canonical residue {r}"


def test_interface_returns_sorted_lists():
    pd1, q = interface_pd1_residues(
        A0A7W6HUA9_PDB, "A", "B", pd1_uniprot_offset=24
    )
    assert pd1 == sorted(pd1)
    assert q == sorted(q)
    assert len(pd1) > 0 and len(q) > 0
