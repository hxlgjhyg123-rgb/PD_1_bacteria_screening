"""Merge parsed Foldseek TSVs into a single candidate_pool.tsv.

Aggregation rule: one row per target_id. Provenance (which queries/tools
found this target) is concatenated into `notes`. Best TM-score across
provenances is kept as `tm_score`. Best (lowest) hit_rank is kept.
"""
from __future__ import annotations
import argparse
import sys
from pathlib import Path

import pandas as pd
import yaml

# Allow running as `python scripts/stage1/merge_candidate_pool.py` from repo root
if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts.utils.taxonomy import enrich_organism_phylum


def _aggregate_target(group: pd.DataFrame) -> pd.Series:
    best = group.loc[group["raw_tm_score"].idxmax()]
    provenances = [
        f"{row['query_type']}/{row['tool']}@rank{int(row['hit_rank'])}/tm{row['raw_tm_score']:.3f}"
        for _, row in group.iterrows()
    ]
    return pd.Series({
        "target_id": best["target_id"],
        "source_db": best["source_db"],
        "tm_score": float(best["raw_tm_score"]),
        "seq_identity": best["seq_identity"],
        "aln_length": best["aln_length"],
        "organism_raw": best["organism"],
        "hit_rank": int(group["hit_rank"].min()),
        "query_type": ",".join(sorted({str(q) for q in group["query_type"]})),
        "tool": ",".join(sorted({str(t) for t in group["tool"]})),
        "notes": ";".join(provenances),
    })


def merge(
    inputs: dict[tuple[str, str], Path],
    out_tsv: Path,
    taxonomy_cache: Path,
    taxonomy_filter: str,
    keep_archaea_flagged: bool,
) -> pd.DataFrame:
    frames = []
    for (query_type, tool), path in inputs.items():
        df = pd.read_csv(path, sep="\t")
        df["query_type"] = query_type
        df["tool"] = tool
        frames.append(df)
    all_hits = pd.concat(frames, ignore_index=True)

    aggregated = []
    for _, group in all_hits.groupby("target_id"):
        aggregated.append(_aggregate_target(group))
    merged = pd.DataFrame(aggregated).reset_index(drop=True)

    fallback_names = {
        row["target_id"]: row["organism_raw"]
        for _, row in merged.iterrows()
        if row.get("organism_raw") and str(row["organism_raw"]).strip() not in ("", "nan", "None")
    }
    enrich = enrich_organism_phylum(
        merged["target_id"].tolist(),
        cache_file=taxonomy_cache,
        fallback_organism_names=fallback_names,
    )
    merged["organism"] = merged["target_id"].map(lambda t: enrich[t]["organism"] or "")
    merged["phylum"] = merged["target_id"].map(lambda t: enrich[t]["phylum"] or "")
    merged["_kingdom"] = merged["target_id"].map(lambda t: enrich[t]["kingdom"])
    # Fall back to organism from Foldseek taxname when UniProt lookup is empty
    raw_org = merged["organism_raw"].fillna("").astype(str)
    needs_fallback = merged["organism"].isin(["", "None"]) | merged["organism"].isna()
    merged.loc[needs_fallback, "organism"] = raw_org[needs_fallback]

    if taxonomy_filter == "Bacteria":
        # Hard-exclude eukaryotes and viruses
        eukaryote_mask = merged["_kingdom"].isin(["eukaryota", "viruses"])
        merged = merged[~eukaryote_mask].copy()
        # Flag archaea
        if keep_archaea_flagged:
            arch_mask = merged["_kingdom"] == "archaea"
            merged.loc[arch_mask, "notes"] = merged.loc[arch_mask, "notes"] + ";archaea_flagged"
            # Keep bacteria + archaea + unknown (MGnify entries with no UniProt lookup)
            keep = merged["_kingdom"].isin(["bacteria", "archaea", "unknown"])
        else:
            keep = merged["_kingdom"] == "bacteria"
        merged = merged[keep].copy()

    out = merged[[
        "target_id", "source_db", "query_type", "tool", "tm_score",
        "seq_identity", "aln_length", "organism", "phylum", "hit_rank", "notes",
    ]].copy()
    out_tsv = Path(out_tsv)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(out_tsv, sep="\t", index=False)
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", default="config.yaml")
    args = p.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())
    paths = cfg["paths"]
    parsed_dir = Path(paths["stage1_parsed"])
    inputs = {
        ("full", "cluster"): parsed_dir / "parsed_cluster_full.tsv",
        ("IgV", "cluster"): parsed_dir / "parsed_cluster_IgV.tsv",
        ("full", "search"): parsed_dir / "parsed_search_full.tsv",
        ("IgV", "search"): parsed_dir / "parsed_search_IgV.tsv",
    }
    missing = [k for k, v in inputs.items() if not v.exists()]
    if missing:
        raise SystemExit(f"Missing parsed inputs: {missing}. Run parse_foldseek_result.py first.")
    cache = Path(paths["cache_dir"]) / "uniprot_lineage.json"
    out = merge(
        inputs=inputs,
        out_tsv=Path(paths["stage1_pool"]),
        taxonomy_cache=cache,
        taxonomy_filter=cfg["stage1"]["taxonomy_filter"],
        keep_archaea_flagged=cfg["stage1"]["keep_archaea_flagged"],
    )
    print(f"Wrote {len(out)} candidates -> {paths['stage1_pool']}")
    phyla = sorted(set(out['phylum'].dropna()) - {''})
    print(f"Phyla covered: {phyla}")


if __name__ == "__main__":
    main()
