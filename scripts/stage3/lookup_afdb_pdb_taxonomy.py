"""Extract organism + taxon ID from local AFDB PDB headers, resolve lineage.

For each AF-<UID>-F1-model_v6, parse SOURCE block in PDB for
ORGANISM_SCIENTIFIC + ORGANISM_TAXID, then resolve lineage via UniProt
taxonomy endpoint. Works even for deprecated UniProt entries.

Output: results/stage3/taxonomy/afdb_taxonomy_local.tsv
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

TAXONOMY_BASE = "https://rest.uniprot.org/taxonomy"


def parse_afdb_pdb_header(pdb_path: Path) -> tuple[str, str]:
    """Returns (organism_scientific, taxon_id)."""
    org, tax = "", ""
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("SOURCE"):
                if "ORGANISM_SCIENTIFIC:" in line:
                    org = line.split("ORGANISM_SCIENTIFIC:", 1)[1].strip().rstrip(";")
                elif "ORGANISM_TAXID:" in line:
                    tax = line.split("ORGANISM_TAXID:", 1)[1].strip().rstrip(";")
            elif line.startswith("ATOM"):
                break
    return org, tax


def lookup_lineage(taxon_id: str) -> dict:
    """Resolve phylum/class/genus/species for a taxon ID."""
    if not taxon_id:
        return {"phylum": "", "class": "", "order": "", "family": "",
                "genus": "", "species": "", "lineage": ""}
    for attempt in range(4):
        try:
            r = requests.get(f"{TAXONOMY_BASE}/{taxon_id}.json", timeout=30)
            r.raise_for_status()
            d = r.json()
            ranks = {}
            for node in d.get("lineage", []):
                rank = node.get("rank", "")
                name = node.get("scientificName", "")
                if rank in ("superkingdom", "domain", "phylum", "class",
                            "order", "family", "genus", "species"):
                    ranks[rank] = name
            ranks["lineage"] = ";".join(
                n.get("scientificName", "") for n in d.get("lineage", [])
            )
            ranks["species"] = d.get("scientificName", ranks.get("species", ""))
            return ranks
        except Exception:
            if attempt == 3:
                return {"phylum": "", "class": "", "lineage": ""}
            time.sleep(2 ** attempt)


def process_one(target_id: str, pdb_path: Path) -> dict:
    org, tax = parse_afdb_pdb_header(pdb_path)
    lin = lookup_lineage(tax)
    return {
        "target_id": target_id,
        "organism_scientific": org,
        "taxon_id": tax,
        **lin,
    }


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--scores", default="results/stage3/chai1_batch/scores.tsv")
    p.add_argument("--structures-dir", default="data/structures/afdb")
    p.add_argument("--top-n-afdb", type=int, default=30)
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--out", default="results/stage3/taxonomy/afdb_taxonomy_local.tsv")
    args = p.parse_args()

    df = pd.read_csv(args.scores, sep="\t")
    afdb = df[df["target_id"].str.startswith("AF-")].sort_values(
        "iptm", ascending=False).head(args.top_n_afdb)

    structures = Path(args.structures_dir)
    print(f"  Parsing {len(afdb)} AFDB PDB headers + resolving lineage")

    jobs = []
    for tid in afdb["target_id"]:
        p_pdb = structures / f"{tid}.pdb"
        if not p_pdb.exists():
            print(f"  [MISS] {p_pdb}")
            continue
        jobs.append((tid, p_pdb))

    rows = []
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(process_one, t, p): t for t, p in jobs}
        for fut in as_completed(futs):
            r = fut.result()
            print(f"  [{r['target_id']}] {r.get('organism_scientific',''):<40} "
                  f"phylum={r.get('phylum','')}")
            rows.append(r)

    out_df = pd.DataFrame(rows).merge(afdb[["target_id", "iptm", "ptm"]],
                                       on="target_id", how="left")
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(out_path, sep="\t", index=False)
    print(f"\n[DONE] {out_path}")
    print("\n--- AFDB top by Chai-1 ipTM ---")
    cols = ["target_id", "iptm", "organism_scientific", "phylum", "class", "genus"]
    print(out_df.sort_values("iptm", ascending=False)[cols].to_string(index=False))


if __name__ == "__main__":
    main()
