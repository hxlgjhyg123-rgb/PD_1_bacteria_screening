from pathlib import Path
import pandas as pd
import pytest

from scripts.stage1.parse_foldseek_result import parse, infer_source_db

FIX = Path(__file__).parent / "fixtures"


def test_parse_cluster_sample(tmp_path):
    out = tmp_path / "parsed.tsv"
    df = parse(FIX / "raw_cluster_sample.tsv", out)
    assert list(df.columns) == [
        "target_id", "raw_tm_score", "seq_identity", "aln_length", "organism", "source_db", "hit_rank"
    ]
    assert len(df) == 4
    assert df.iloc[1]["target_id"] == "AF-B2UR41-F1"
    assert df.iloc[1]["organism"].startswith("Akkermansia")
    assert df.iloc[1]["source_db"] == "AFDB"
    assert df.iloc[3]["source_db"] == "MGnify"
    assert out.exists()


def test_parse_search_sample(tmp_path):
    out = tmp_path / "parsed.tsv"
    df = parse(FIX / "raw_search_sample.tsv", out)
    assert df.iloc[0]["target_id"] == "AF-B2UR41-F1"
    assert df.iloc[0]["raw_tm_score"] == pytest.approx(0.518)
    assert df.iloc[0]["source_db"] == "AFDB"


def test_parse_rejects_missing_target_column(tmp_path):
    bad = tmp_path / "bad.tsv"
    bad.write_text("query\ttmscore\nPDL1_full\t0.5\n")
    with pytest.raises(ValueError, match="target"):
        parse(bad, tmp_path / "out.tsv")


def test_infer_source_db():
    assert infer_source_db("AF-Q9NZQ7-F1") == "AFDB"
    assert infer_source_db("MGYP123456789") == "MGnify"
    assert infer_source_db("Q9NZQ7") == "UniProt"
    assert infer_source_db("xyz_random") == "Unknown"
