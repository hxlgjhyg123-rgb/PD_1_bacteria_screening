from pathlib import Path
import json
import pytest

from scripts.utils.taxonomy import (
    accession_from_afdb_id,
    fetch_uniprot_lineage,
    phylum_from_lineage,
    enrich_organism_phylum,
)


def test_accession_from_afdb_id():
    assert accession_from_afdb_id("AF-Q9NZQ7-F1-model_v4") == "Q9NZQ7"
    assert accession_from_afdb_id("AF-B2UR41-F1") == "B2UR41"
    assert accession_from_afdb_id("Q9NZQ7") == "Q9NZQ7"
    assert accession_from_afdb_id("MGYP123") is None


def test_phylum_skips_clade_after_bacteria():
    # NCBI 2023+ adds clade-level taxa like Pseudomonadati between Bacteria
    # and the actual phylum. The "-ati" suffix marks these clades.
    lineage = [
        {"scientificName": "cellular organisms"},
        {"scientificName": "Bacteria"},
        {"scientificName": "Pseudomonadati"},   # clade — should be skipped
        {"scientificName": "Verrucomicrobiota"},  # actual phylum (-ota)
        {"scientificName": "Verrucomicrobiia"},
    ]
    assert phylum_from_lineage(lineage) == "Verrucomicrobiota"


def test_phylum_legacy_lineage_no_clade():
    # Pre-2023 lineages without clade level
    lineage = [
        {"scientificName": "Bacteria"},
        {"scientificName": "Bacteroidota"},
    ]
    assert phylum_from_lineage(lineage) == "Bacteroidota"


def test_phylum_archaea():
    lineage = [
        {"scientificName": "Archaea"},
        {"scientificName": "Methanobacteriati"},
        {"scientificName": "Methanobacteriota"},
    ]
    assert phylum_from_lineage(lineage) == "Methanobacteriota"


def test_phylum_no_bacteria_marker():
    lineage = [{"scientificName": "Eukaryota"}, {"scientificName": "Metazoa"}]
    assert phylum_from_lineage(lineage) is None


@pytest.mark.network
def test_fetch_uniprot_lineage_amuc1100(tmp_path):
    cache = tmp_path / "uniprot.json"
    result = fetch_uniprot_lineage("B2UR41", cache_file=cache)
    assert result.get("organism", "").startswith("Akkermansia")
    assert any("Verrucomicrob" in t.get("scientificName", "") for t in result["lineage"])
    assert "B2UR41" in json.loads(cache.read_text())


def test_enrich_uses_cache(tmp_path, monkeypatch):
    cache = tmp_path / "uniprot.json"
    cache.write_text(json.dumps({
        "B2UR41": {
            "organism": "Akkermansia muciniphila",
            "lineage": [
                {"scientificName": "cellular organisms"},
                {"scientificName": "Bacteria"},
                {"scientificName": "Pseudomonadati"},
                {"scientificName": "Verrucomicrobiota"},
            ],
        }
    }))

    def fake_get(*a, **k):
        raise AssertionError("network should not be called when cache is hot")
    monkeypatch.setattr("requests.get", fake_get)

    out = enrich_organism_phylum(["AF-B2UR41-F1"], cache_file=cache)
    assert out["AF-B2UR41-F1"]["organism"] == "Akkermansia muciniphila"
    assert out["AF-B2UR41-F1"]["phylum"] == "Verrucomicrobiota"
