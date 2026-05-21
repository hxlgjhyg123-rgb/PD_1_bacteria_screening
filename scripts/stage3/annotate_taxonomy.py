"""Annotate top-N candidates with UHGG taxonomy (via MMseqs2 vs uhgp-90).

For each candidate:
  1. Best hit from MMseqs2 vs uhgp-90 (relaxed: 30% id, 50% cov)
  2. Map target protein ID -> MGYG genome ID
  3. Lookup genome in genomes-all_metadata.tsv -> extract Lineage / phylum

Outputs results/stage3/taxonomy/top25_taxonomy.tsv with columns:
  target_id, has_uhgg_hit, best_hit_protein, pident, qcov, evalue, bits,
  mgyg_genome, lineage, phylum, class, genus, species
"""
from __future__ import annotations
import argparse
import re
import sys
from pathlib import Path

import pandas as pd


GTDB_RANK_PREFIX = {
    "domain": "d__", "phylum": "p__", "class": "c__", "order": "o__",
    "family": "f__", "genus": "g__", "species": "s__",
}


def parse_gtdb_lineage(lineage: str) -> dict:
    out = {}
    if not isinstance(lineage, str):
        return out
    for tok in lineage.split(";"):
        tok = tok.strip()
        for rank, pre in GTDB_RANK_PREFIX.items():
            if tok.startswith(pre):
                out[rank] = tok[len(pre):]
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--top-tsv", default="results/stage3/chai1_batch/top25.tsv")
    p.add_argument("--mmseqs-tsv", default="results/stage3/taxonomy/top25_vs_uhgp90.tsv")
    p.add_argument("--uhgg-meta", default="data/dbs/uhgg_meta/genomes-all_metadata.tsv")
    p.add_argument("--out", default="results/stage3/taxonomy/top25_taxonomy.tsv")
    args = p.parse_args()

    top = pd.read_csv(args.top_tsv, sep="\t")
    targets = list(top["target_id"])

    mms_cols = ["query", "target", "pident", "evalue", "bits", "qcov", "tcov"]
    if Path(args.mmseqs_tsv).exists():
        hits = pd.read_csv(args.mmseqs_tsv, sep="\t", names=mms_cols)
    else:
        hits = pd.DataFrame(columns=mms_cols)

    # Best hit per query by bits
    best_per_q = (hits.sort_values("bits", ascending=False)
                      .drop_duplicates("query", keep="first")
                      .set_index("query"))

    # Load UHGG metadata
    meta = pd.read_csv(args.uhgg_meta, sep="\t", low_memory=False)
    if "Genome" not in meta.columns:
        cand = [c for c in meta.columns if c.lower() in ("genome", "genome_id", "id")]
        meta = meta.rename(columns={cand[0]: "Genome"}) if cand else meta
    if "Lineage" not in meta.columns:
        cand = [c for c in meta.columns if "lineage" in c.lower() or "taxonomy" in c.lower()]
        if cand:
            meta = meta.rename(columns={cand[0]: "Lineage"})
    meta_idx = meta.set_index("Genome")

    rows = []
    mgyg_re = re.compile(r"^(MGYG\d+)")
    for tid in targets:
        row = {"target_id": tid, "has_uhgg_hit": False,
               "best_hit_protein": "", "pident": "", "qcov": "",
               "evalue": "", "bits": "",
               "mgyg_genome": "", "lineage": "",
               "domain": "", "phylum": "", "class": "", "genus": "", "species": ""}
        if tid in best_per_q.index:
            h = best_per_q.loc[tid]
            row["has_uhgg_hit"] = True
            row["best_hit_protein"] = h["target"]
            row["pident"] = float(h["pident"])
            row["qcov"] = float(h["qcov"])
            row["evalue"] = float(h["evalue"])
            row["bits"] = float(h["bits"])
            m = mgyg_re.match(str(h["target"]))
            if m:
                gid = m.group(1)
                row["mgyg_genome"] = gid
                if gid in meta_idx.index:
                    lin = meta_idx.loc[gid, "Lineage"]
                    if isinstance(lin, pd.Series):
                        lin = lin.iloc[0]
                    row["lineage"] = lin if isinstance(lin, str) else ""
                    parsed = parse_gtdb_lineage(row["lineage"])
                    for r in ("domain", "phylum", "class", "genus", "species"):
                        row[r] = parsed.get(r, "")
        rows.append(row)

    out = pd.DataFrame(rows)
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(out_path, sep="\t", index=False)

    print(f"[DONE] Wrote {out_path}")
    print(f"  {out['has_uhgg_hit'].sum()}/{len(out)} have UHGG hit "
          f"(pident>=30%, qcov>=50%)")
    print("\n--- summary ---")
    print(out[["target_id", "has_uhgg_hit", "pident", "phylum", "genus", "species"]]
          .to_string(index=False))


if __name__ == "__main__":
    main()
