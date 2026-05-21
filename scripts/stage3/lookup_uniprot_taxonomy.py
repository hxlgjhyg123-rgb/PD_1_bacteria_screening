"""Resolve UniProt organism/lineage for AFDB candidates.

For each AF-<UID>-F1-model_v6 target, hit rest.uniprot.org/uniprotkb/<UID>.json
and extract organism + lineage. Saves results/stage3/taxonomy/afdb_taxonomy.tsv.
"""
from __future__ import annotations
import argparse
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd
import requests

UNIPROT_BASE = "https://rest.uniprot.org/uniprotkb"
AF_RE = re.compile(r"^AF-([A-Z0-9]+)-")


def lookup_one(target_id: str) -> dict:
    m = AF_RE.match(target_id)
    if not m:
        return {"target_id": target_id, "status": "NOT_AFDB"}
    uid = m.group(1)
    for attempt in range(4):
        try:
            r = requests.get(f"{UNIPROT_BASE}/{uid}.json", timeout=30)
            if r.status_code == 404:
                return {"target_id": target_id, "uniprot_id": uid, "status": "404"}
            r.raise_for_status()
            d = r.json()
            org = d.get("organism", {})
            lineage = org.get("lineage", [])
            phylum = lineage[2] if len(lineage) > 2 else ""
            cls = lineage[3] if len(lineage) > 3 else ""
            return {
                "target_id": target_id,
                "uniprot_id": uid,
                "status": "OK",
                "organism": org.get("scientificName", ""),
                "taxon_id": org.get("taxonId", ""),
                "phylum": phylum,
                "class": cls,
                "lineage": ";".join(lineage),
                "protein_name": d.get("proteinDescription", {}).get(
                    "recommendedName", {}).get("fullName", {}).get("value", ""),
            }
        except Exception as e:
            if attempt == 3:
                return {"target_id": target_id, "uniprot_id": uid,
                        "status": f"ERROR: {e}"}
            time.sleep(2 ** attempt)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--scores", default="results/stage3/chai1_batch/scores.tsv")
    p.add_argument("--top-n-afdb", type=int, default=20)
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--out", default="results/stage3/taxonomy/afdb_taxonomy.tsv")
    args = p.parse_args()

    df = pd.read_csv(args.scores, sep="\t")
    afdb = df[df["target_id"].str.startswith("AF-")].sort_values(
        "iptm", ascending=False).head(args.top_n_afdb)
    print(f"  Resolving UniProt taxonomy for top {len(afdb)} AFDB candidates "
          f"(workers={args.workers})")

    rows = []
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(lookup_one, t): t for t in afdb["target_id"]}
        for fut in as_completed(futs):
            r = fut.result()
            print(f"  [{r['status']:5}] {r['target_id']}: "
                  f"{r.get('organism','')} ({r.get('phylum','')})")
            rows.append(r)

    out_df = pd.DataFrame(rows).merge(afdb[["target_id", "iptm", "ptm"]],
                                       on="target_id", how="left")
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(out_path, sep="\t", index=False)
    print(f"\n[DONE] {out_path}")
    print("\n--- AFDB candidates sorted by Chai-1 ipTM ---")
    cols = ["target_id", "iptm", "organism", "phylum", "protein_name"]
    print(out_df.sort_values("iptm", ascending=False)[cols].to_string(index=False))


if __name__ == "__main__":
    main()
