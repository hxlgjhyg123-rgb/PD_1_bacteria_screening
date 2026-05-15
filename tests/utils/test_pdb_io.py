from pathlib import Path
from scripts.utils.pdb_io import truncate_pdb_to_range, extract_chain_residues


SAMPLE = """\
HEADER    SAMPLE
ATOM      1  N   MET A  10      10.000  10.000  10.000  1.00  0.50           N
ATOM      2  CA  MET A  10      11.000  10.000  10.000  1.00  0.50           C
ATOM      3  N   GLY A  11      12.000  10.000  10.000  1.00  0.50           N
ATOM      4  CA  GLY A  11      13.000  10.000  10.000  1.00  0.50           C
ATOM      5  CA  ALA A  20      14.000  10.000  10.000  1.00  0.50           C
ATOM      6  CA  CYS B  10      15.000  10.000  10.000  1.00  0.50           C
END
"""


def test_truncate_filters_by_chain_and_range(tmp_path):
    src = tmp_path / "in.pdb"
    src.write_text(SAMPLE)
    dst = tmp_path / "out.pdb"
    n = truncate_pdb_to_range(src, dst, chain="A", res_start=10, res_end=11)
    # Should keep MET 10 + GLY 11 ATOM rows only (4 ATOMs), drop ALA 20 and chain B
    assert n == 4
    body = dst.read_text()
    assert "MET A  10" in body
    assert "GLY A  11" in body
    assert "ALA A  20" not in body
    assert "CYS B" not in body


def test_extract_chain_residues_returns_ca_sequence(tmp_path):
    src = tmp_path / "in.pdb"
    src.write_text(SAMPLE)
    residues = extract_chain_residues(src, chain="A")
    assert residues == [(10, "M"), (11, "G"), (20, "A")]


def test_extract_chain_residues_skips_other_chains(tmp_path):
    src = tmp_path / "in.pdb"
    src.write_text(SAMPLE)
    residues = extract_chain_residues(src, chain="B")
    assert residues == [(10, "C")]
