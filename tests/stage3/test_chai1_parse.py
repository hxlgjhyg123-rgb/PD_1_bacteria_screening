"""Lightweight tests for run_chai1_batch (no Modal dispatch)."""
import pytest
from pathlib import Path
from scripts.stage3.run_chai1_batch import get_candidate_sequence, PD1_ECD_SEQ


def test_pd1_ecd_seq_length():
    # Q15116 residues 34-150 = 117 residues
    assert len(PD1_ECD_SEQ) == 117


def test_get_sequence_raises_when_missing(tmp_path):
    with pytest.raises(FileNotFoundError):
        get_candidate_sequence("FAKE_ID", tmp_path)


def test_get_sequence_from_pdb(tmp_path):
    afdb = tmp_path / "afdb"
    afdb.mkdir()
    pdb = afdb / "AF-XYZ.pdb"
    pdb.write_text(
        "ATOM      1  CA  GLY A   1      0.0  0.0  0.0  1.00  0.50           C\n"
        "ATOM      2  CA  ALA A   2      1.0  0.0  0.0  1.00  0.50           C\n"
    )
    seq = get_candidate_sequence("AF-XYZ", tmp_path)
    assert seq == "GA"
