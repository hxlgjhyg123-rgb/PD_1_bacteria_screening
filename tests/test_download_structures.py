import pytest
from pathlib import Path
from scripts.stage2.download_structures import (
    afdb_url_from_target,
    mgyp_id_from_target,
    parse_target_ids,
    download_afdb_structure,
)


def test_afdb_url_from_target():
    url = afdb_url_from_target("AF-A0A011PNG3-F1-model_v6")
    assert url == "https://alphafold.ebi.ac.uk/files/AF-A0A011PNG3-F1-model_v6.pdb"


def test_afdb_url_handles_no_model_suffix():
    url = afdb_url_from_target("AF-Q9NZQ7-F1")
    assert url == "https://alphafold.ebi.ac.uk/files/AF-Q9NZQ7-F1.pdb"


def test_mgyp_id_from_target_strips_extension():
    assert mgyp_id_from_target("MGYP000963693850.pdb.gz") == "MGYP000963693850"
    assert mgyp_id_from_target("MGYP000963693850") == "MGYP000963693850"


def test_parse_target_ids_splits_by_source(tmp_path):
    tsv = tmp_path / "pool.tsv"
    tsv.write_text(
        "target_id\tsource_db\n"
        "AF-A0A011PNG3-F1-model_v6\tAFDB\n"
        "MGYP000963693850.pdb.gz\tMGnify\n"
    )
    afdb, mgnify = parse_target_ids(tsv)
    assert "AF-A0A011PNG3-F1-model_v6" in afdb
    assert "MGYP000963693850.pdb.gz" in mgnify


def test_download_afdb_skips_existing(tmp_path, monkeypatch):
    out = tmp_path / "AF-A0A011PNG3-F1-model_v6.pdb"
    out.write_text("ATOM  ...")
    calls = []
    monkeypatch.setattr("requests.get", lambda *a, **k: calls.append(1))
    result = download_afdb_structure("AF-A0A011PNG3-F1-model_v6", tmp_path)
    assert result == out
    assert len(calls) == 0


def test_download_afdb_404_returns_none(tmp_path, monkeypatch):
    class FakeResp:
        status_code = 404
        def raise_for_status(self): pass

    monkeypatch.setattr("requests.get", lambda *a, **k: FakeResp())
    result = download_afdb_structure("AF-MISSING-F1", tmp_path)
    assert result is None
