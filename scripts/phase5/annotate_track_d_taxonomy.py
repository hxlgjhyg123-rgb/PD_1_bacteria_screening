"""Annotate the 287 Track D Stage 2' candidates with full taxonomy.

For each AFDB candidate (AF-{UniProt}-F1-model_v6): query UniProt REST for
organism + lineage; resolve phylum from lineage.

For each MGnify candidate (MGYP*): no direct organism via MGnify proteins
API (it's protein-cluster-based, not genome). Mark these as "MGnify_unresolved"
and let the UHGG mmseqs gut filter (separate script) handle them.

Output: results/phase5/tracks_D_pd1_symmetric/stage2/stage2_pd1_pool_annotated.tsv
"""
from __future__ import annotations
import time
from pathlib import Path

import pandas as pd
import requests

POOL = Path("results/phase5/tracks_D_pd1_symmetric/stage2/stage2_pd1_pool.tsv")
OUT = Path("results/phase5/tracks_D_pd1_symmetric/stage2/stage2_pd1_pool_annotated.tsv")

# Phyla known to contain gut bacteria (used to flag "likely_gut" candidates)
GUT_PHYLA = {
    "Bacteroidota", "Bacteroidetes",
    "Bacillota", "Firmicutes", "Firmicutes_A",
    "Pseudomonadota", "Proteobacteria",
    "Actinomycetota", "Actinobacteriota",
    "Verrucomicrobiota", "Verrucomicrobia",
    "Fusobacteriota", "Fusobacteria",
    "Spirochaetes", "Spirochaetota",
    "Synergistota", "Synergistetes",
    "Lentisphaerota",
    "Cyanobacteriota",
}

session = requests.Session()


def fetch_uniprot(uniprot_id: str) -> dict | None:
    for retry in range(2):
        try:
            r = session.get(
                f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.json",
                timeout=15,
            )
            if r.status_code == 200:
                return r.json()
            if r.status_code == 404:
                return None
        except Exception:
            time.sleep(2)
    return None


def fetch_uniparc(uniprot_id: str) -> str | None:
    """Fallback for deactivated UniProt entries."""
    try:
        r = session.get(
            f"https://rest.uniprot.org/uniparc/search?query=uniprotkb:{uniprot_id}&format=json&size=1",
            timeout=15,
        )
        if r.status_code == 200:
            results = r.json().get("results", [])
            if results:
                # UniParc cross-refs include the original organism
                for x in results[0].get("uniParcCrossReferences", []):
                    org = x.get("organism")
                    if org and "Bacteria" in str(org):
                        return str(org)
        return None
    except Exception:
        return None


def extract_phylum_from_lineage(lineage: list[str]) -> str:
    for taxon in lineage:
        if (taxon.endswith("ota") or taxon.endswith("etes") or
                taxon.endswith("idia") or taxon.endswith("eria")):
            if not taxon.endswith("ati"):  # skip clade level
                return taxon
    return "unknown"


def annotate_row(target_id: str) -> dict:
    out = {
        "uniprot_id": "",
        "organism_full": "",
        "domain": "",
        "phylum_uniprot": "",
        "lineage_full": "",
        "annotation_source": "",
        "uniprot_status": "",
    }
    if not target_id.startswith("AF-"):
        out["annotation_source"] = "MGnify_no_lookup"
        return out
    uid = target_id.split("-")[1]
    out["uniprot_id"] = uid
    d = fetch_uniprot(uid)
    if d is None:
        # try uniparc fallback
        uniparc_org = fetch_uniparc(uid)
        if uniparc_org:
            out["organism_full"] = uniparc_org
            out["annotation_source"] = "uniparc"
            out["uniprot_status"] = "deactivated"
        else:
            out["annotation_source"] = "failed"
        return out

    out["uniprot_status"] = d.get("entryType", "unknown")
    if out["uniprot_status"] == "Inactive":
        reason = d.get("inactiveReason", {}).get("deletedReason", "")
        out["organism_full"] = f"<deactivated: {reason}>"
        # try uniparc
        org = fetch_uniparc(uid)
        if org:
            out["organism_full"] = org
            out["annotation_source"] = "uniparc"
        return out

    org = d.get("organism", {})
    out["organism_full"] = org.get("scientificName", "")
    lineage = org.get("lineage", [])
    out["lineage_full"] = "; ".join(lineage[:6])
    out["domain"] = lineage[0] if lineage else ""
    out["phylum_uniprot"] = extract_phylum_from_lineage(lineage)
    out["annotation_source"] = "uniprot_active"
    return out


def main():
    df = pd.read_csv(POOL, sep="\t")
    print(f"Annotating {len(df)} candidates...")
    annotations = []
    for i, r in df.iterrows():
        tid = r["target_id"]
        ann = annotate_row(tid)
        annotations.append(ann)
        if (i + 1) % 30 == 0:
            print(f"  {i+1}/{len(df)} ... "
                  f"({sum(1 for a in annotations if a['organism_full'])} resolved)")
        time.sleep(0.15)  # be polite to UniProt
    ann_df = pd.DataFrame(annotations)
    out = pd.concat([df.reset_index(drop=True),
                     ann_df.reset_index(drop=True)], axis=1)
    # Likely-gut flag
    out["likely_gut"] = out["phylum_uniprot"].isin(GUT_PHYLA)
    # Phylum (use uniprot if available, else fall back to organism-heuristic)
    out["phylum_final"] = out["phylum_uniprot"].where(
        out["phylum_uniprot"] != "unknown", out["phylum"]
    )
    out.to_csv(OUT, sep="\t", index=False)
    print(f"\n[OK] {OUT}")
    print(f"\n=== Annotation summary ===")
    print(f"Total: {len(out)}")
    print(f"AFDB resolved: {(out['organism_full'] != '').sum()}")
    print(f"AFDB likely_gut: {out['likely_gut'].sum()}")
    print(f"AFDB UniProt active: {(out['uniprot_status']=='UniProtKB unreviewed (TrEMBL)').sum()}")
    print(f"AFDB UniProt deactivated: "
          f"{(out['uniprot_status']=='Inactive').sum()}")
    print(f"MGnify (no UniProt lookup): "
          f"{(out['source_db']=='MGnify').sum()}")

    print(f"\nTop 10 likely-gut Track D candidates (by Foldseek prob):")
    gut = out[out["likely_gut"]].sort_values(
        ["also_in_stage4_strict", "fs_prob_full", "fs_prob_igv"],
        ascending=[False, False, False]
    )
    cols = ["target_id", "organism_full", "phylum_final",
            "fs_prob_full", "also_in_stage4_strict"]
    print(gut[cols].head(10).to_string(index=False))


if __name__ == "__main__":
    main()
