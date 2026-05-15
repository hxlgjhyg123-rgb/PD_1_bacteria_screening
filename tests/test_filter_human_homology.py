from pathlib import Path
import pytest
from scripts.stage2.filter_human_homology import (
    label_homology,
    extract_seqres_from_pdb,
    parse_mmseqs_hits,
)

SAMPLE_PDB_LINES = """\
SEQRES   1 A   10  MET LYS THR ILE ILE ALA LEU SER TYR ILE
SEQRES   2 A   10  PHE CYS LEU VAL PHE ALA
ATOM      1  N   MET A   1      11.000  10.000   9.000  1.00 50.00           N
"""


def test_extract_seqres_from_pdb_returns_sequence():
    seq = extract_seqres_from_pdb(SAMPLE_PDB_LINES.splitlines())
    assert len(seq) > 5
    assert "M" in seq   # MET -> M


def test_label_homology_hard_exclude():
    label = label_homology(
        evalue=1e-15, identity=45.0, evalue_max=1e-10, identity_min=30.0
    )
    assert label == "hard_excluded"


def test_label_homology_soft_hgt():
    label = label_homology(
        evalue=1e-15, identity=20.0, evalue_max=1e-10, identity_min=30.0
    )
    assert label == "soft_hgt"


def test_label_homology_none():
    label = label_homology(
        evalue=0.5, identity=5.0, evalue_max=1e-10, identity_min=30.0
    )
    assert label == "none"


def test_parse_mmseqs_hits_returns_dict(tmp_path):
    hits_file = tmp_path / "hits.tsv"
    hits_file.write_text(
        "AF-A0A011PNG3-F1-model_v6\tHSPA1A\t45.0\t100\t0\t0\t1\t100\t1\t100\t1e-20\t200\n"
        "MGYP000963693850\tTP53\t12.0\t80\t0\t0\t1\t80\t1\t80\t0.1\t50\n"
    )
    result = parse_mmseqs_hits(hits_file)
    assert result["AF-A0A011PNG3-F1-model_v6"]["evalue"] == pytest.approx(1e-20)
    assert result["AF-A0A011PNG3-F1-model_v6"]["identity"] == pytest.approx(45.0)
    assert "MGYP000963693850" not in result   # evalue=0.1, not significant
