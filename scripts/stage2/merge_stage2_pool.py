"""Merge all Stage 2 filter results into final stage2_pool.tsv."""
from __future__ import annotations
import argparse
import sys
from pathlib import Path

import pandas as pd
import yaml

if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

SCHEMA = [
    "target_id", "source_db", "tm_score_full", "tm_score_igv",
    "fs_prob_full", "fs_prob_igv", "fs_prob_interface",
    "seq_identity", "aln_length", "organism", "phylum",
    "gut_confirmed", "human_homology", "notes",
]


def merge_stage2_pool(
    uhgg_tsv: Path,
    stage1_pool: Path,
    out_tsv: Path,
) -> pd.DataFrame:
    """Join UHGG-annotated Stage 2 survivors with Stage 1 metadata."""
    df = pd.read_csv(uhgg_tsv, sep="\t")
    # Foldseek prob column name in upstream artifacts is mixed-case (fs_prob_IgV);
    # SCHEMA uses lowercase per spec §5.
    df = df.rename(columns={"fs_prob_IgV": "fs_prob_igv"})

    s1 = pd.read_csv(stage1_pool, sep="\t")[
        ["target_id", "source_db", "organism", "phylum", "seq_identity", "aln_length", "notes"]
    ].rename(columns={"seq_identity": "_s1_seqid", "aln_length": "_s1_alnlen"})
    # Stage 1 MGnify ids carry a `.pdb.gz` suffix; Stage 2 outputs use the bare id.
    # Strip the suffix on Stage 1 so the merge keys match.
    s1["target_id"] = s1["target_id"].str.replace(r"\.pdb(\.gz)?$", "", regex=True)
    # Stage 1 may have multiple rows per target (different query_types); keep one.
    s1 = s1.drop_duplicates(subset="target_id", keep="first")

    merged = df.merge(s1, on="target_id", how="left")

    # Pull seq_identity and aln_length from Stage 1 if not already present
    if "seq_identity" not in merged.columns:
        merged["seq_identity"] = merged["_s1_seqid"]
        merged["aln_length"] = merged["_s1_alnlen"]
    else:
        merged["seq_identity"] = merged["seq_identity"].fillna(merged["_s1_seqid"])
        merged["aln_length"] = merged["aln_length"].fillna(merged["_s1_alnlen"])

    if "notes" not in merged.columns:
        merged["notes"] = merged.get("_s1_notes", "")

    out = merged[SCHEMA].copy()
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(out_tsv, sep="\t", index=False)
    _print_summary(out)
    return out


def _print_summary(df: pd.DataFrame) -> None:
    print(f"\n=== Stage 2 pool summary ===")
    print(f"Total candidates: {len(df)}")
    by_source = df.groupby("source_db").size()
    for src, cnt in by_source.items():
        print(f"  {src}: {cnt}")
    phyla = sorted(df["phylum"].dropna().unique())
    print(f"Phyla ({len(phyla)}): {phyla[:10]}{'...' if len(phyla) > 10 else ''}")
    gut = (df["gut_confirmed"] == "True").sum()
    print(f"MGnify gut-confirmed: {gut}")
    hgt = (df["human_homology"] == "soft_hgt").sum()
    print(f"HGT candidates (soft_hgt): {hgt}")


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--config", default="config.yaml")
    args = p.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())
    s2 = cfg["stage2"]
    merge_stage2_pool(
        uhgg_tsv=Path(s2["uhgg_dir"]) / "uhgg_annotated.tsv",
        stage1_pool=Path("results/stage1_online/candidate_pool.tsv"),
        out_tsv=Path(s2["stage2_pool"]),
    )


if __name__ == "__main__":
    main()
