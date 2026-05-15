"""Test only the chain relabel + pair PDB construction (no foldseek run)."""
from scripts.stage3.run_foldseek_multimer import make_paired_pdb


def test_make_paired_pdb_relabels_chains(tmp_path):
    cand = tmp_path / "cand.pdb"
    cand.write_text(
        "ATOM      1  CA  GLY X  10      0.0  0.0  0.0  1.00  0.50           C\n"
    )
    pd1 = tmp_path / "pd1.pdb"
    pd1.write_text(
        "ATOM      2  CA  ALA Y  20      1.0  0.0  0.0  1.00  0.50           C\n"
    )
    out = tmp_path / "pair.pdb"
    make_paired_pdb(cand, pd1, out)
    body = out.read_text()
    # candidate chain X -> A, PD-1 chain Y -> B
    assert "GLY A  10" in body
    assert "ALA B  20" in body
    assert "TER\n" in body
    assert body.endswith("END\n")
