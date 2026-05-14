from pathlib import Path
import json
import pytest
import pandas as pd

from scripts.stage1.merge_candidate_pool import merge

FIX = Path(__file__).parent / "fixtures"


@pytest.fixture
def mock_taxonomy_cache(tmp_path):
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
        },
        "X1X1X1": {
            "organism": "Bacteroides fragilis",
            "lineage": [{"scientificName": "Bacteria"}, {"scientificName": "Bacteroidota"}],
        },
        "Y2Y2Y2": {
            "organism": "Clostridium difficile",
            "lineage": [{"scientificName": "Bacteria"}, {"scientificName": "Bacillati"}, {"scientificName": "Bacillota"}],
        },
        "Z3Z3Z3": {
            "organism": "Faecalibacterium prausnitzii",
            "lineage": [{"scientificName": "Bacteria"}, {"scientificName": "Bacillota"}],
        },
        "K3K3K3": {
            "organism": "Methanobrevibacter smithii",
            "lineage": [{"scientificName": "Archaea"}, {"scientificName": "Methanobacteriati"}, {"scientificName": "Methanobacteriota"}],
        },
    }))
    return cache


def test_merge_dedups_and_aggregates_provenance(tmp_path, mock_taxonomy_cache, monkeypatch):
    def fake_get(*a, **k):
        raise AssertionError("no network calls expected; cache should be hot")
    monkeypatch.setattr("requests.get", fake_get)

    out = tmp_path / "candidate_pool.tsv"
    df = merge(
        inputs={
            ("full", "cluster"): FIX / "parsed_cluster_full.tsv",
            ("IgV", "cluster"): FIX / "parsed_cluster_IgV.tsv",
            ("full", "search"): FIX / "parsed_search_full.tsv",
            ("IgV", "search"): FIX / "parsed_search_IgV.tsv",
        },
        out_tsv=out,
        taxonomy_cache=mock_taxonomy_cache,
        taxonomy_filter="Bacteria",
        keep_archaea_flagged=True,
    )
    assert out.exists()
    # B2UR41 appears in 3 parsed inputs -> 1 merged row with 3 provenances
    b2 = df[df["target_id"] == "AF-B2UR41-F1"]
    assert len(b2) == 1
    assert b2.iloc[0]["phylum"] == "Verrucomicrobiota"
    notes = b2.iloc[0]["notes"]
    assert "full/cluster" in notes
    assert "IgV/cluster" in notes
    assert "full/search" in notes
    # Archaea kept and flagged
    arch = df[df["target_id"] == "AF-K3K3K3-F1"]
    assert len(arch) == 1
    assert "archaea_flagged" in arch.iloc[0]["notes"]


def test_merge_columns_match_config_schema(tmp_path, mock_taxonomy_cache):
    out = tmp_path / "pool.tsv"
    df = merge(
        inputs={
            ("full", "cluster"): FIX / "parsed_cluster_full.tsv",
            ("IgV", "cluster"): FIX / "parsed_cluster_IgV.tsv",
            ("full", "search"): FIX / "parsed_search_full.tsv",
            ("IgV", "search"): FIX / "parsed_search_IgV.tsv",
        },
        out_tsv=out,
        taxonomy_cache=mock_taxonomy_cache,
        taxonomy_filter="Bacteria",
        keep_archaea_flagged=True,
    )
    expected = [
        "target_id", "source_db", "query_type", "tool", "tm_score",
        "seq_identity", "aln_length", "organism", "phylum", "hit_rank", "notes",
    ]
    assert list(df.columns) == expected
