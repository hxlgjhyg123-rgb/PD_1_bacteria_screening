from pathlib import Path
import pytest
from scripts.stage2.run_foldseek_3strategy import parse_hits_tsv, compute_intersection

FIX = Path(__file__).parent / "fixtures"


def test_parse_hits_tsv_returns_set_above_threshold():
    hits = parse_hits_tsv(FIX / "hits_full.tsv", prob_min=0.5)
    assert "AF-A0A011PNG3-F1-model_v6" in hits
    assert "AF-C0C033-F1-model_v6" not in hits   # prob=0.30 < 0.5


def test_parse_hits_tsv_also_returns_prob_map():
    _, prob_map = parse_hits_tsv(FIX / "hits_full.tsv", prob_min=0.5, return_prob=True)
    assert abs(prob_map["AF-A0A011PNG3-F1-model_v6"] - 0.82) < 1e-6


def test_compute_intersection_3of3():
    full = {"A", "B", "C"}
    igv = {"A", "B", "D"}
    iface = {"A", "C", "D"}
    result = compute_intersection(full, igv, iface, mode="3of3")
    assert result == {"A"}


def test_compute_intersection_respects_mode():
    full = {"A", "B"}
    igv = {"A", "C"}
    iface = {"D"}
    result = compute_intersection(full, igv, iface, mode="3of3")
    assert result == set()


def test_intersection_from_fixture_files():
    full, _ = parse_hits_tsv(FIX / "hits_full.tsv", prob_min=0.5, return_prob=True)
    igv, _ = parse_hits_tsv(FIX / "hits_IgV.tsv", prob_min=0.5, return_prob=True)
    iface, _ = parse_hits_tsv(FIX / "hits_interface.tsv", prob_min=0.5, return_prob=True)
    result = compute_intersection(full, igv, iface, mode="3of3")
    # AF-A0A011PNG3: full=0.82 ✓, IgV=0.78 ✓, interface=0.65 ✓ -> PASS
    assert "AF-A0A011PNG3-F1-model_v6" in result
    # MGYP000963693850: full=0.55 ✓, IgV=0.48 ✗ -> FAIL (3of3)
    assert "MGYP000963693850" not in result
