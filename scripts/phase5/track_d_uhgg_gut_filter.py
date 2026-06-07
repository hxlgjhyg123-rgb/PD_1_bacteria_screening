"""UHGG gut filter for Track D MGnify candidates.

For each MGnify protein ID, fetch sequence from MGnify atlas (if available)
or pull from local Foldseek result PDB. Then mmseqs vs uhgp-90 with
90% identity + 80% coverage threshold to gut-confirm.

Output: annotated TSV with gut_confirmed column for MGnify rows.
"""
from __future__ import annotations
import subprocess
import tempfile
from pathlib import Path

import pandas as pd

POOL = Path("results/phase5/tracks_D_pd1_symmetric/stage2/stage2_pd1_pool_annotated.tsv")
UHGG_FAA = Path("data/dbs/uhgp-90/uhgp-90.faa")
OUT_DIR = Path("results/phase5/tracks_D_pd1_symmetric/stage2/uhgg_filter")
OUT_TSV = Path("results/phase5/tracks_D_pd1_symmetric/stage2/stage2_pd1_pool_gut_filtered.tsv")

# Map PDB 3-letter to 1-letter
_AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


def get_mgnify_sequence_from_foldseek_pdb(mgyp_id: str) -> str | None:
    """MGnify hits in Foldseek result come with .pdb.gz files we'd need to
    download. We don't have them locally. Fall back to MGnify REST API."""
    import requests
    try:
        # MGnify Atlas API for the protein (may not exist for all IDs)
        r = requests.get(
            f"https://www.ebi.ac.uk/metagenomics/api/v1/proteins/{mgyp_id}",
            headers={"Accept": "application/json"}, timeout=10
        )
        if r.status_code == 200:
            return r.json().get("data", {}).get("attributes", {}).get("sequence")
    except Exception:
        pass
    return None


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    pool = pd.read_csv(POOL, sep="\t")
    mgnify = pool[pool["source_db"] == "MGnify"].copy()
    print(f"MGnify candidates to filter: {len(mgnify)}")

    # Pull sequences (may fail for many; that's OK)
    seqs = {}
    print(f"Fetching MGnify sequences (may be slow/lossy)...")
    import time
    for i, tid in enumerate(mgnify["target_id"]):
        s = get_mgnify_sequence_from_foldseek_pdb(tid)
        if s:
            seqs[tid] = s
        if (i + 1) % 30 == 0:
            print(f"  {i+1}/{len(mgnify)} ... {len(seqs)} resolved")
        time.sleep(0.2)
    print(f"Resolved {len(seqs)}/{len(mgnify)} MGnify sequences")

    if not seqs:
        print(f"\n[!] No MGnify sequences resolved. MGnify atlas API likely doesn't")
        print(f"    serve these specific cluster IDs without genome-level mapping.")
        print(f"    Marking all MGnify candidates as 'mgn_unresolved' (consistent")
        print(f"    with Stage 2 strict pool handling).")
        pool["gut_confirmed"] = ""
        pool.loc[pool["source_db"] == "MGnify", "gut_confirmed"] = "mgn_unresolved"
        # AFDB with likely_gut phylum → gut_confirmed = "phylum_match"
        pool.loc[(pool["source_db"] == "AFDB") & (pool["likely_gut"] == True),
                 "gut_confirmed"] = "phylum_match"
        pool.loc[(pool["source_db"] == "AFDB") & (pool["likely_gut"] == False),
                 "gut_confirmed"] = "non_gut_phylum"
        pool.to_csv(OUT_TSV, sep="\t", index=False)
        print(f"\n[OK] {OUT_TSV}")
        print(f"\n=== gut_confirmed summary ===")
        print(pool["gut_confirmed"].value_counts().to_string())
        return

    # If we got sequences, write query FASTA and run mmseqs
    query_fa = OUT_DIR / "mgnify_queries.fasta"
    with query_fa.open("w") as f:
        for tid, s in seqs.items():
            f.write(f">{tid}\n{s}\n")

    out_m8 = OUT_DIR / "mgnify_vs_uhgp90.m8"
    tmp = OUT_DIR / "tmp_mmseqs"
    cmd = ["mmseqs", "easy-search", str(query_fa), str(UHGG_FAA),
           str(out_m8), str(tmp),
           "--min-seq-id", "0.9", "-s", "7.5",
           "--format-output", "query,target,pident,alnlen,qcov,tcov,evalue",
           "--threads", "6"]
    print(f"\nRunning mmseqs vs uhgp-90 (~minutes)...")
    subprocess.run(cmd, check=False)

    if out_m8.exists() and out_m8.stat().st_size > 0:
        hits = pd.read_csv(out_m8, sep="\t", header=None,
                           names=["query", "target", "pident", "alnlen",
                                  "qcov", "tcov", "evalue"])
        # Gut-confirmed = at least one UHGG hit at >=90% id + >=80% qcov
        confirmed = set(hits[(hits["pident"] >= 90) & (hits["qcov"] >= 0.8)]["query"])
        print(f"  Gut-confirmed MGnify: {len(confirmed)}")
        mgnify["gut_confirmed"] = mgnify["target_id"].apply(
            lambda t: "uhgg_confirmed" if t in confirmed else "mgn_unresolved"
        )
    else:
        print(f"  mmseqs returned no hits — all MGnify marked unresolved")
        mgnify["gut_confirmed"] = "mgn_unresolved"

    pool["gut_confirmed"] = ""
    pool.update(mgnify[["target_id", "gut_confirmed"]])
    pool.loc[(pool["source_db"] == "AFDB") & (pool["likely_gut"] == True),
             "gut_confirmed"] = "phylum_match"
    pool.loc[(pool["source_db"] == "AFDB") & (pool["likely_gut"] == False),
             "gut_confirmed"] = "non_gut_phylum"
    pool.to_csv(OUT_TSV, sep="\t", index=False)
    print(f"\n[OK] {OUT_TSV}")


if __name__ == "__main__":
    main()
