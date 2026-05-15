import pytest
import pandas as pd
from pathlib import Path
from scripts.stage2.merge_stage2_pool import merge_stage2_pool

FIX = Path(__file__).parent / "fixtures"


def _make_uhgg_tsv(tmp_path):
    f = tmp_path / "uhgg_annotated.tsv"
    f.write_text(
        "target_id\tsource_db\ttm_score_full\ttm_score_igv\tfs_prob_full\tfs_prob_igv\t"
        "fs_prob_interface\thuman_homology\tgut_confirmed\n"
        "AF-A0A011PNG3-F1-model_v6\tAFDB\t0.62\t0.55\t0.82\t0.78\t0.65\tnone\tNA\n"
        "MGYP000963693850\tMGnify\t0.51\t0.48\t0.55\t0.48\t0.51\tsoft_hgt\tTrue\n"
    )
    return f


def _make_stage1_pool(tmp_path):
    f = tmp_path / "candidate_pool.tsv"
    f.write_text(
        "target_id\torganism\tphylum\tseq_identity\taln_length\tnotes\n"
        "AF-A0A011PNG3-F1-model_v6\tBacteroidota bacterium\tFCB group\t12.5\t110\tfull/cluster@rank1\n"
        "MGYP000963693850\t\t\t8.0\t88\tsearch@rank5\n"
    )
    return f


def test_merge_produces_correct_schema(tmp_path):
    uhgg = _make_uhgg_tsv(tmp_path)
    pool1 = _make_stage1_pool(tmp_path)
    out = tmp_path / "stage2_pool.tsv"
    df = merge_stage2_pool(uhgg_tsv=uhgg, stage1_pool=pool1, out_tsv=out)
    expected_cols = [
        "target_id", "source_db", "tm_score_full", "tm_score_igv",
        "fs_prob_full", "fs_prob_igv", "fs_prob_interface",
        "seq_identity", "aln_length", "organism", "phylum",
        "gut_confirmed", "human_homology", "notes",
    ]
    assert list(df.columns) == expected_cols
    assert out.exists()


def test_merge_inherits_stage1_organism(tmp_path):
    uhgg = _make_uhgg_tsv(tmp_path)
    pool1 = _make_stage1_pool(tmp_path)
    out = tmp_path / "stage2_pool.tsv"
    df = merge_stage2_pool(uhgg_tsv=uhgg, stage1_pool=pool1, out_tsv=out)
    afdb_row = df[df["target_id"] == "AF-A0A011PNG3-F1-model_v6"].iloc[0]
    assert afdb_row["organism"] == "Bacteroidota bacterium"
    assert afdb_row["phylum"] == "FCB group"
