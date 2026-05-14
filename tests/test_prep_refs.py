from pathlib import Path
import pytest
from prep_refs import download_pdb


def test_download_pdb_5jds(tmp_path):
    out = tmp_path / "5JDS.pdb"
    download_pdb("5JDS", out)
    assert out.exists()
    text = out.read_text()
    assert text.startswith("HEADER") or "ATOM" in text[:5000]
    assert len(text) > 10_000  # PD-L1 ECD is not tiny


def test_download_pdb_invalid_raises(tmp_path):
    out = tmp_path / "ZZZZ.pdb"
    with pytest.raises(Exception):
        download_pdb("ZZZZ", out)
