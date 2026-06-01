"""Tier 2 consolidate (Plan B, Boltz-only): merge scores + interface metrics, apply gate."""
from __future__ import annotations
import json
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts.stage4.tier2_interface import (
    interface_pd1_residues,
    spatial_overlap_with_pdl1,
    tier2_gate,
    CANONICAL_PD1_TO_PDL1,
    BROAD_PD1_TO_PDL1,
)
import pandas as pd

BOLTZ_DIR = Path("results/stage4/structures/boltz")
REF_4ZQK = "data/refs/4ZQK_complex.pdb"


def analyze_boltz_pdb(pdb_path: Path) -> dict:
    """Run interface + spatial analysis on a Boltz rank_001 PDB."""
    try:
        pd1_res, _ = interface_pd1_residues(
            str(pdb_path), pd1_chain="A", query_chain="B",
            pd1_uniprot_offset=33, cutoff_A=4.5,
        )
        canon = sorted(set(pd1_res) & CANONICAL_PD1_TO_PDL1)
        broad = sorted(set(pd1_res) & BROAD_PD1_TO_PDL1)
    except Exception as e:
        return {"canonical_hits": 0, "canonical_residues": f"err:{type(e).__name__}",
                "broad_hits": 0, "spatial_overlap_pct": 0.0}
    try:
        spatial = spatial_overlap_with_pdl1(
            pred_pdb=str(pdb_path), pred_pd1_chain="A", pred_query_chain="B",
            ref_4zqk=REF_4ZQK, ref_pd1_chain="B", ref_pdl1_chain="A",
            cutoff_A=5.0,
        )
    except Exception:
        spatial = 0.0
    return {"canonical_hits": len(canon),
            "canonical_residues": ",".join(map(str, canon)),
            "broad_hits": len(broad), "spatial_overlap_pct": spatial}


def main():
    score_files = sorted(BOLTZ_DIR.glob("*_scores.json"))
    print(f"found {len(score_files)} Boltz score JSONs")
    rows = []
    for sf in score_files:
        d = json.loads(sf.read_text())
        tid = d["target_id"]
        pdb = BOLTZ_DIR / f"{tid}_rank_001.pdb"
        iface = analyze_boltz_pdb(pdb) if pdb.exists() else {
            "canonical_hits": 0, "canonical_residues": "no_pdb",
            "broad_hits": 0, "spatial_overlap_pct": 0.0,
        }
        rows.append({
            "target_id": tid,
            "boltz_iptm": d["iptm"],
            "boltz_ptm": d["ptm"],
            "boltz_ab_iptm": d.get("ab_iptm", d["iptm"]),
            "boltz_plddt": d.get("complex_plddt", 0.0),
            **iface,
        })
    df = pd.DataFrame(rows)
    manifest = pd.read_csv("results/stage4/rescreen_manifest.tsv", sep="\t")
    df = df.merge(manifest[["target_id", "source"]], on="target_id", how="left")
    df["tier2_pass"] = df.apply(
        lambda r: tier2_gate({
            "boltz_iptm": r.get("boltz_iptm"),
            "canonical_hits": r.get("canonical_hits"),
            "spatial_overlap_pct": r.get("spatial_overlap_pct"),
        }), axis=1,
    )
    # Placeholders for Tier 3 / BLAST
    for col in ("af3_iptm", "tier3_pass", "blast_organism", "blast_domain", "blast_pident"):
        df[col] = pd.NA
    df["curated_keep"] = df["tier2_pass"]

    df = df.sort_values(["tier2_pass", "boltz_iptm"], ascending=[False, False]).reset_index(drop=True)
    cols = ["target_id", "source", "boltz_iptm", "boltz_ptm", "boltz_ab_iptm",
            "boltz_plddt", "canonical_hits", "canonical_residues", "broad_hits",
            "spatial_overlap_pct", "tier2_pass", "af3_iptm", "tier3_pass",
            "blast_organism", "blast_domain", "blast_pident", "curated_keep"]
    df = df[cols]
    out = Path("results/stage4/rescreen_v2.tsv")
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, sep="\t", index=False)
    print(f"\n[OK] {len(df)} rows -> {out}")
    print(f"Tier 2 pass: {df['tier2_pass'].sum()} / {len(df)}")
    print("\nTop 10 by Boltz ipTM:")
    print(df.head(10)[["target_id", "source", "boltz_iptm", "canonical_hits",
                       "spatial_overlap_pct", "tier2_pass"]].to_string(index=False))


if __name__ == "__main__":
    main()
