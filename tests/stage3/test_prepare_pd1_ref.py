"""Smoke test the truncate logic; full network test is manual."""
from scripts.utils.pdb_io import truncate_pdb_to_range


PD1_FRAGMENT = """\
HEADER    PD1 SAMPLE
ATOM      1  CA  GLN A  30      10.0  10.0  10.0  1.00  0.50           C
ATOM      2  CA  PRO A  34      11.0  10.0  10.0  1.00  0.50           C
ATOM      3  CA  GLY A  35      12.0  10.0  10.0  1.00  0.50           C
ATOM      4  CA  ASP A 150      13.0  10.0  10.0  1.00  0.50           C
ATOM      5  CA  ARG A 151      14.0  10.0  10.0  1.00  0.50           C
END
"""


def test_truncate_pd1_ecd_range(tmp_path):
    src = tmp_path / "pd1_full.pdb"
    src.write_text(PD1_FRAGMENT)
    dst = tmp_path / "pd1_ecd.pdb"
    n = truncate_pdb_to_range(src, dst, chain="A", res_start=34, res_end=150)
    # Should include PRO 34, GLY 35, ASP 150 (3 atoms); exclude GLN 30 (< 34) and ARG 151 (> 150)
    assert n == 3
    body = dst.read_text()
    assert "PRO A  34" in body
    assert "GLY A  35" in body
    assert "ASP A 150" in body
    assert "GLN A  30" not in body
    assert "ARG A 151" not in body
