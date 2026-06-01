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


from scripts.stage4.tier2_interface import spatial_overlap_with_pdl1


def test_spatial_overlap_a0a7w6hua9():
    """A0A7W6HUA9: 89% of query Cα within 5A of PD-L1 Cα in 4ZQK frame."""
    pct = spatial_overlap_with_pdl1(
        pred_pdb=A0A7W6HUA9_PDB,
        pred_pd1_chain="A",
        pred_query_chain="B",
        ref_4zqk="data/refs/4ZQK_complex.pdb",
        ref_pd1_chain="B",
        ref_pdl1_chain="A",
        cutoff_A=5.0,
    )
    assert 80 <= pct <= 95, f"expected 80-95% overlap, got {pct:.1f}%"


from scripts.stage4.tier2_interface import tier2_gate


def test_gate_passes_when_both_tools_and_canonical():
    row = {"af2_iptm": 0.85, "boltz_iptm": 0.62, "canonical_hits": 7, "spatial_overlap_pct": 89}
    assert tier2_gate(row) is True


def test_gate_passes_with_spatial_only():
    """Canonical < 3 but spatial overlap >=50% and both ipTM >=0.6 -> pass."""
    row = {"af2_iptm": 0.7, "boltz_iptm": 0.62, "canonical_hits": 2, "spatial_overlap_pct": 65}
    assert tier2_gate(row) is True


def test_gate_fails_low_iptm():
    row = {"af2_iptm": 0.55, "boltz_iptm": 0.7, "canonical_hits": 5, "spatial_overlap_pct": 60}
    assert tier2_gate(row) is False


def test_gate_fails_no_site_evidence():
    """Both ipTM >=0.6 but no canonical hits and low spatial -> off-target dock, fail."""
    row = {"af2_iptm": 0.92, "boltz_iptm": 0.65, "canonical_hits": 0, "spatial_overlap_pct": 15}
    assert tier2_gate(row) is False


def test_gate_handles_missing_keys():
    """Missing Boltz score -> fail-closed (Boltz is required at Tier 1)."""
    row = {"af2_iptm": 0.85, "boltz_iptm": None, "canonical_hits": 7, "spatial_overlap_pct": 89}
    assert tier2_gate(row) is False


def test_gate_plan_b_af2_optional():
    """Plan B: AF2 dropped at Tier 1. With af2_iptm absent, Boltz + site is enough."""
    row = {"af2_iptm": None, "boltz_iptm": 0.7, "canonical_hits": 5, "spatial_overlap_pct": 60}
    assert tier2_gate(row) is True
    # Same row without the af2_iptm key entirely
    row2 = {"boltz_iptm": 0.7, "canonical_hits": 5, "spatial_overlap_pct": 60}
    assert tier2_gate(row2) is True
    # But if AF2 IS provided and fails, still gate it (back-compat)
    row3 = {"af2_iptm": 0.4, "boltz_iptm": 0.7, "canonical_hits": 5, "spatial_overlap_pct": 60}
    assert tier2_gate(row3) is False
