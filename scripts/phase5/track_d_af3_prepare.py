"""Track D Stage 3' — generate AF3 batch JSONs for top Track D candidates.

For Track D (PD-1 mimicry), the complex to predict is:
   chain A = PD-L1 ECD (the binding partner the bacterial mimic would target)
   chain B = bacterial candidate (the PD-1 mimic)

PD-L1 ECD construct: UniProt Q9NZQ7, residues 19-238 (project standard,
matches AFDB AF-Q9NZQ7-F1 ECD).

Priority for AF3:
  1. Double-mechanism candidates (also_in_stage4_strict=True): these were
     ALREADY picked as PD-L1 mimics. AF3 verification under PD-L1 partner
     tells us whether they can bind PD-L1 directly too. Highest priority.
  2. AFDB candidates with phylum annotation in the gut-relevant phyla
     (Bacteroidota, Firmicutes, Actinomycetota, Verrucomicrobiota).
  3. AFDB candidates with high Foldseek prob (both full and IgV near 1.0).
  4. MGnify candidates with high Foldseek prob.

Cap at 30 jobs per upload batch (AF3 single-day quota safe).
"""
from __future__ import annotations
import json
from pathlib import Path

import pandas as pd
import requests

# PD-L1 ECD (UniProt Q9NZQ7, residues 19-238)
PDL1_ECD = (
    "FTVTVPKDLYVVEYGSNMTIECKFPVEKQLDLAALIVYWEMEDKNIIQFVHGEEDLKVQHSSYRQRARLLKDQLSLGNAALQITDVKLQDAGVYRCMISYGGADYKRITVKVNAPYNKINQRILVVDPVTSEHELTCQAEGYPKAEVIWTSSDHQVLSGKTTTTNSKREEKLFNVTSTLRINTTTNEIFYCTFRRLDPEENHTAELVIPELPLAHPPNERTHL"
)

POOL_TSV = Path("results/phase5/tracks_D_pd1_symmetric/stage2/stage2_pd1_pool.tsv")
OUT_DIR = Path("results/phase5/tracks_D_pd1_symmetric/stage3")
TOP_N = 30
BATCH_SIZE = 8


def fetch_afdb_sequence(uniprot_id: str) -> str | None:
    """Fetch protein sequence from UniProt REST, with fallbacks."""
    # Try active UniProt first
    try:
        r = requests.get(
            f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.json",
            timeout=15,
        )
        if r.status_code == 200:
            d = r.json()
            seq = d.get("sequence", {}).get("value")
            if seq:
                return seq
    except Exception:
        pass
    # Fallback 1: UniParc (returns sequence even if UniProt deactivated)
    try:
        r = requests.get(
            f"https://rest.uniprot.org/uniparc/search?query=upi:{uniprot_id}+OR+uniprotkb:{uniprot_id}&format=json&size=1",
            timeout=15,
        )
        if r.status_code == 200:
            d = r.json()
            results = d.get("results", [])
            if results:
                seq = results[0].get("sequence", {}).get("value")
                if seq:
                    return seq
    except Exception:
        pass
    # Fallback 2: extract from local AFDB PDB cache (Stage 2 cached for some)
    return None  # caller will try the local-PDB path


_AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


def extract_seq_from_local_pdb(target_id: str) -> str | None:
    """Extract sequence from CA-atom records of a local Stage 2 cached PDB."""
    candidates = [
        Path(f"data/structures/afdb/{target_id}.pdb"),
        # Try different model_v suffixes
        *[Path(f"data/structures/afdb/{target_id.replace('-model_v6', '-' + ext)}.pdb")
          for ext in ("model_v6", "model_v5", "model_v4")],
    ]
    for p in candidates:
        if p.exists():
            seq_chars = []
            for line in p.read_text().splitlines():
                if line.startswith("ATOM") and line[12:16].strip() == "CA":
                    res3 = line[17:20].strip()
                    if res3 in _AA3_TO_1:
                        seq_chars.append(_AA3_TO_1[res3])
            if seq_chars:
                return "".join(seq_chars)
    return None


def fetch_mgnify_sequence(mgyp_id: str) -> str | None:
    """Fetch protein sequence from MGnify REST."""
    try:
        r = requests.get(
            f"https://www.ebi.ac.uk/metagenomics/api/v1/proteins/{mgyp_id}",
            headers={"Accept": "application/json"},
            timeout=15,
        )
        if r.status_code != 200:
            return None
        d = r.json()
        return d.get("data", {}).get("attributes", {}).get("sequence")
    except Exception:
        return None


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    pool = pd.read_csv(POOL_TSV, sep="\t")
    # Priority sort: double-mechanism first, then Foldseek prob, then AFDB
    pool["priority_score"] = (
        pool["also_in_stage4_strict"].astype(int) * 1000
        + pool["fs_prob_full"] * 50
        + pool["fs_prob_igv"] * 50
        + (pool["source_db"] == "AFDB").astype(int) * 10
    )
    pool = pool.sort_values("priority_score", ascending=False)
    top = pool.head(TOP_N).copy()
    print(f"Picked top {len(top)} for AF3 (cap {TOP_N})")
    print(f"  Double-mechanism count in top: "
          f"{top['also_in_stage4_strict'].sum()}")
    print(f"  AFDB vs MGnify: AFDB={(top['source_db']=='AFDB').sum()}, "
          f"MGnify={(top['source_db']=='MGnify').sum()}")

    # Fetch sequences
    print(f"\nFetching sequences (AFDB → UniProt; MGnify → MGnify API)...")
    jobs = []
    skipped = []
    for _, r in top.iterrows():
        tid = r["target_id"]
        seq = None
        if tid.startswith("AF-"):
            uid = tid.split("-")[1]
            seq = fetch_afdb_sequence(uid)
            if not seq:
                seq = extract_seq_from_local_pdb(tid)
        else:
            seq = fetch_mgnify_sequence(tid)
        if not seq:
            skipped.append(tid)
            continue
        name = f"PD1mimic_{tid.replace('-','_').replace('.','_')[:50]}"
        jobs.append({
            "name": name,
            "modelSeeds": [1],
            "sequences": [
                {"proteinChain": {"sequence": PDL1_ECD, "count": 1}},
                {"proteinChain": {"sequence": seq, "count": 1}},
            ],
            "dialect": "alphafoldserver",
            "version": 1,
            "_meta_target_id": tid,
            "_meta_dual_mechanism": bool(r["also_in_stage4_strict"]),
        })

    print(f"  Built {len(jobs)} jobs ({len(skipped)} skipped for missing sequence)")
    if skipped:
        print(f"  Skipped IDs: {skipped[:8]}")

    # Strip _meta_* fields before writing AF3 batches (server doesn't accept them)
    af3_jobs = [{k: v for k, v in j.items() if not k.startswith("_meta_")}
                for j in jobs]
    batches = [af3_jobs[i:i + BATCH_SIZE] for i in range(0, len(af3_jobs), BATCH_SIZE)]
    for i, batch in enumerate(batches, 1):
        fp = OUT_DIR / f"_batch_pd1mimic_part{i:02d}.json"
        fp.write_text(json.dumps(batch, indent=2))
        print(f"  {fp.name}: {len(batch)} jobs")

    # Save priority manifest with metadata
    manifest = pd.DataFrame([{
        "target_id": j["_meta_target_id"],
        "name_in_batch": j["name"],
        "dual_mechanism_with_stage4": j["_meta_dual_mechanism"],
        "candidate_seq_len": len(j["sequences"][1]["proteinChain"]["sequence"]),
    } for j in jobs])
    manifest.to_csv(OUT_DIR / "track_d_priority.tsv", sep="\t", index=False)

    print(f"\n[OK] {len(batches)} batches, {len(jobs)} total jobs")
    print(f"     {OUT_DIR}/_batch_pd1mimic_part*.json")
    print(f"     {OUT_DIR}/track_d_priority.tsv")


if __name__ == "__main__":
    main()
