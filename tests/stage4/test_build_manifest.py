import pandas as pd
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts.stage4.build_rescreen_manifest import build_manifest

def test_manifest_has_required_columns(tmp_path):
    df = build_manifest(
        stage2_strict="results/stage2/stage2_pool_gut_strict.tsv",
        cross_val="results/stage3/cross_validation.tsv",
        stage1_pool="results/stage1_online/candidate_pool.tsv",
    )
    assert set(["target_id", "source", "sequence", "has_local_pdb"]).issubset(df.columns)

def test_manifest_source_counts():
    df = build_manifest(
        stage2_strict="results/stage2/stage2_pool_gut_strict.tsv",
        cross_val="results/stage3/cross_validation.tsv",
        stage1_pool="results/stage1_online/candidate_pool.tsv",
    )
    counts = df["source"].value_counts().to_dict()
    # Allow ±5 tolerance for any post-hoc filtering of malformed entries
    assert 118 <= counts.get("afdb_stage2_strict", 0) <= 128
    assert 15 <= counts.get("mgnify_unknown", 0) <= 22
    assert 1850 <= counts.get("afdb_stage1_lost", 0) <= 1900
    assert counts.get("control_positive", 0) == 8
    assert counts.get("control_negative", 0) == 1

def test_manifest_no_duplicates():
    df = build_manifest(
        stage2_strict="results/stage2/stage2_pool_gut_strict.tsv",
        cross_val="results/stage3/cross_validation.tsv",
        stage1_pool="results/stage1_online/candidate_pool.tsv",
    )
    assert df["target_id"].duplicated().sum() == 0
