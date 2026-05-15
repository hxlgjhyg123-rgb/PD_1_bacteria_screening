"""Local tests for generate_msa.py (no actual ColabFold POST)."""
import io
import tarfile
import pytest
from scripts.stage3.generate_msa import (
    filter_a3m_eukaryotic, extract_a3m_from_tar, get_candidate_sequence,
)


def test_filter_drops_eukaryotic_taxid():
    a3m = (
        ">query\nMVKL\n"
        ">UniRef100_X TaxID=9606 RepID=Y\nMVKE\n"
        ">UniRef100_Z\nMVKA\n"
    )
    out = filter_a3m_eukaryotic(a3m)
    assert ">query" in out
    assert ">UniRef100_Z" in out          # no TaxID -> kept
    assert ">UniRef100_X" not in out      # human TaxID -> dropped
    assert "MVKE" not in out


def test_filter_keeps_bacterial_taxid():
    a3m = ">UniRef100_B TaxID=562 RepID=ECO\nMVKL\n"
    out = filter_a3m_eukaryotic(a3m)
    assert ">UniRef100_B" in out          # E. coli TaxID 562 not in blacklist


def test_extract_a3m_from_tar_concats_and_dedups_query():
    # Build a synthetic tar with uniref + bfd a3m, both containing the same query.
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tar:
        for name, body in [
            ("uniref.a3m", ">query\nMVKL\n>U1 TaxID=2\nMVKA\n"),
            ("bfd.mgnify30.metaeuk30.smag30.a3m", ">query\nMVKL\n>B1\nMVKD\n"),
        ]:
            data = body.encode()
            info = tarfile.TarInfo(name=name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
    out = extract_a3m_from_tar(buf.getvalue())
    # query appears once (from uniref), bfd's redundant query header is stripped
    assert out.count(">query") == 1
    assert ">U1" in out and ">B1" in out
    assert "MVKA" in out and "MVKD" in out


def test_get_candidate_sequence_missing(tmp_path):
    with pytest.raises(FileNotFoundError):
        get_candidate_sequence("MISSING_ID", tmp_path)
