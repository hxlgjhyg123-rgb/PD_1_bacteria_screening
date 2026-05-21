"""Consolidate Chai-1 / Boltz-2 / AF3 cross-validation + taxonomy.

Reads:
  results/stage3/chai1_batch/top25.tsv  (chai1: iptm, ptm)
  results/stage3/boltz2_batch/scores.tsv (boltz2: iptm, ptm) -- optional
  results/stage3/af3_web/af3_scores.tsv (AF3 manual) -- optional
  results/stage3/taxonomy/top25_taxonomy.tsv (UHGG + AFDB direct)
  results/stage3/taxonomy/blast_nr_summary.tsv (NCBI BLAST) -- optional

Outputs:
  results/stage3/cross_validation.tsv (one row per candidate, all sources)
  Prints summary: how many agree across tools.
"""
from __future__ import annotations
import argparse
from pathlib import Path

import pandas as pd


def safe_read(path: Path, **kwargs) -> pd.DataFrame:
    if path.exists() and path.stat().st_size > 0:
        try:
            return pd.read_csv(path, sep="\t", **kwargs)
        except Exception as e:
            print(f"  [WARN] failed reading {path}: {e}")
    return pd.DataFrame()


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--chai1", default="results/stage3/chai1_batch/top25.tsv")
    p.add_argument("--boltz2", default="results/stage3/boltz2_batch/scores.tsv")
    p.add_argument("--af3", default="results/stage3/af3_web/af3_scores.tsv")
    p.add_argument("--taxonomy", default="results/stage3/taxonomy/top25_taxonomy.tsv")
    p.add_argument("--blast", default="results/stage3/taxonomy/blast_nr_summary.tsv")
    p.add_argument("--out", default="results/stage3/cross_validation.tsv")
    args = p.parse_args()

    chai = safe_read(Path(args.chai1))
    if chai.empty:
        raise FileNotFoundError(f"Chai-1 top25 required at {args.chai1}")
    chai = chai.rename(columns={
        "iptm": "chai_iptm", "ptm": "chai_ptm",
        "ab_iptm": "chai_ab_iptm", "aggregate_score": "chai_agg",
    })

    df = chai.copy()

    boltz = safe_read(Path(args.boltz2))
    if not boltz.empty:
        boltz = boltz.rename(columns={
            "iptm": "boltz_iptm", "ptm": "boltz_ptm",
            "ab_iptm": "boltz_ab_iptm",
            "confidence_score": "boltz_conf",
            "complex_plddt": "boltz_plddt",
        })
        df = df.merge(boltz, on="target_id", how="left")
        print(f"  [merged] Boltz-2 ({len(boltz)} rows)")
    else:
        print("  [SKIP] Boltz-2 not available")

    af3 = safe_read(Path(args.af3))
    if not af3.empty:
        af3 = af3.rename(columns={
            "iptm": "af3_iptm", "ptm": "af3_ptm",
            "ab_iptm": "af3_ab_iptm", "ranking_score": "af3_rank",
        })
        df = df.merge(af3, on="target_id", how="left")
        print(f"  [merged] AF3 ({len(af3)} rows)")
    else:
        print("  [SKIP] AF3 web results not available")

    tax = safe_read(Path(args.taxonomy))
    if not tax.empty:
        df = df.merge(tax, on="target_id", how="left")
        print(f"  [merged] UHGG taxonomy ({len(tax)} rows)")

    afdb_tax = safe_read(Path("results/stage3/taxonomy/afdb_taxonomy_local.tsv"))
    if not afdb_tax.empty:
        afdb_tax = afdb_tax.rename(columns={
            "organism_scientific": "afdb_organism",
            "phylum": "afdb_phylum", "class": "afdb_class",
            "genus": "afdb_genus", "taxon_id": "afdb_taxon_id",
        })
        keep = ["target_id", "afdb_organism", "afdb_phylum",
                "afdb_class", "afdb_genus", "afdb_taxon_id"]
        df = df.merge(afdb_tax[[c for c in keep if c in afdb_tax.columns]],
                       on="target_id", how="left")
        print(f"  [merged] AFDB taxonomy ({len(afdb_tax)} rows)")

    # Prefer EBI summary if both exist
    blast_ebi = safe_read(Path("results/stage3/taxonomy/blast_ebi_summary.tsv"))
    blast = blast_ebi if not blast_ebi.empty else safe_read(Path(args.blast))
    if not blast.empty:
        blast = blast.rename(columns={
            "top_hit_title": "blast_top_title",
            "top_hit_organism": "blast_organism",
            "top_hit_domain": "blast_domain",
            "top_hit_pident": "blast_pident",
            "top_hit_qcov": "blast_qcov",
            "top_hit_evalue": "blast_evalue",
            "top_hit_accession": "blast_accession",
        })
        cols = ["target_id", "blast_top_title", "blast_organism",
                "blast_domain", "blast_pident", "blast_qcov",
                "blast_evalue", "blast_accession", "is_eukaryotic_contam"]
        df = df.merge(blast[[c for c in cols if c in blast.columns]],
                      on="target_id", how="left")
        print(f"  [merged] NCBI BLAST ({len(blast)} rows)")

    # Summary: cross-validation status
    df["chai_pass"] = df["chai_iptm"] >= 0.6
    if "boltz_iptm" in df.columns:
        df["boltz_pass"] = df["boltz_iptm"] >= 0.6
    if "af3_iptm" in df.columns:
        df["af3_pass"] = df["af3_iptm"] >= 0.6
    pass_cols = [c for c in ("chai_pass", "boltz_pass", "af3_pass") if c in df.columns]
    df["n_pass"] = df[pass_cols].sum(axis=1)
    df["n_tools"] = sum(1 for c in pass_cols)

    # Apply curation gate: drop eukaryotic-contamination flagged candidates,
    # mark provenance ('afdb_bacterial' = known bacterial via AFDB,
    # 'mgnify_blast_bacterial' = confirmed bacterial via BLAST,
    # 'mgnify_unknown' = no BLAST yet, 'eukaryotic_contam' = flagged out)
    def origin(r) -> str:
        if pd.notna(r.get("afdb_organism", float("nan"))):
            return "afdb_bacterial"
        if r.get("is_eukaryotic_contam") is True:
            return "eukaryotic_contam"
        dom = r.get("blast_domain", "")
        if dom in ("Bacteria", "Archaea"):
            return "mgnify_blast_bacterial"
        if dom == "Eukaryota":
            return "mgnify_blast_eukaryotic"
        return "mgnify_unknown"
    df["origin"] = df.apply(origin, axis=1)
    df["curated_keep"] = df["origin"].isin(
        ("afdb_bacterial", "mgnify_blast_bacterial", "mgnify_unknown")
    )

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_path, sep="\t", index=False)
    print(f"\n[DONE] Wrote {out_path}")

    print(f"\n--- Summary ---")
    for n in range(len(pass_cols), -1, -1):
        sub = df[df["n_pass"] == n]
        print(f"  {n}/{len(pass_cols)} tools agree (ipTM>=0.6): {len(sub)} candidates")

    # Display key columns of cross-tool agreement
    display_cols = ["target_id", "chai_iptm"]
    for c in ("boltz_iptm", "af3_iptm"):
        if c in df.columns: display_cols.append(c)
    for c in ("origin", "afdb_phylum", "blast_organism", "blast_pident"):
        if c in df.columns: display_cols.append(c)
    display_cols.append("n_pass")
    print("\n--- Top 10 by Chai ipTM ---")
    print(df.sort_values("chai_iptm", ascending=False).head(10)[display_cols]
            .to_string(index=False))
    if "origin" in df.columns:
        print("\n--- Origin breakdown ---")
        print(df["origin"].value_counts().to_string())
        print(f"\nCurated keep: {int(df['curated_keep'].sum())}/{len(df)}")


if __name__ == "__main__":
    main()
