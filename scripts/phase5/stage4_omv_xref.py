"""Track A++ — cross-reference Stage 4 Tier 2 pool (358 candidates) against
the B. theta OMV proteome family classes (Sartorio 2023 PXD036181).

For each Stage 4 Tier 2 candidate:
  1. Read local AFDB PDB header to extract protein name / DUF / Pfam family
  2. Match against the family classes we already identified in B. theta OMV:
     - lipoprotein
     - DUF-family
     - Bacterial Ig-fold (Big_*, V-set, I-set, IPT/TIG, HU-HIG)
  3. Tag each candidate with "omv_family_match" if any family hits

This is a coarse pre-filter showing which Stage 4 candidates have published-
OMV-cargo protein-family analogs in Bacteroidales OMVs, supporting the
hypothesis that they might also be OMV-packaged in their parent organisms.
"""
from __future__ import annotations
import re
from pathlib import Path

import pandas as pd

RESCREEN = Path("results/stage4/rescreen_v2.tsv")
OUT = Path("results/phase5/tracks_A_omv/stage4_tier2_omv_xref.tsv")

PATTERNS = {
    "lipoprotein": re.compile(r"lipoprotein", re.I),
    "DUF-family": re.compile(r"DUF\d+", re.I),
    "Bacterial Ig-fold": re.compile(
        r"(immunoglob|Big[_ ]\d|V-set|I-set|IPT/TIG|HU-HIG|Ig-like)", re.I
    ),
    "outer membrane": re.compile(r"outer membrane", re.I),
}


def get_pdb_title(target_id: str) -> str:
    for prefix in ("data/structures/afdb", "data/structures/mgnify"):
        for ext in ("", "_ctrl"):
            p = Path(f"{prefix}/{target_id}{ext}.pdb")
            if p.exists():
                title_lines = []
                for line in p.read_text().splitlines()[:20]:
                    if line.startswith("TITLE"):
                        title_lines.append(line[10:].rstrip())
                    elif line.startswith("COMPND"):
                        title_lines.append(line[10:].rstrip())
                    elif line.startswith("HEADER"):
                        title_lines.append(line[10:50].rstrip())
                return " ".join(title_lines)
    return ""


def main():
    df = pd.read_csv(RESCREEN, sep="\t")
    tier2 = df[df["tier2_pass"] == True].copy()
    print(f"Stage 4 Tier 2 candidates: {len(tier2)}")

    titles = []
    family_matches = {pat: [] for pat in PATTERNS}
    print("Extracting PDB headers ...")
    for tid in tier2["target_id"]:
        t = get_pdb_title(tid)
        titles.append(t)
        for label, pat in PATTERNS.items():
            family_matches[label].append(bool(pat.search(t)))

    tier2["pdb_title"] = titles
    tier2["title_resolved"] = tier2["pdb_title"] != ""
    for label, hits in family_matches.items():
        tier2[f"omv_family_{label.replace('-','_').replace(' ', '_')}"] = hits
    tier2["any_omv_family_match"] = tier2[
        [c for c in tier2.columns if c.startswith("omv_family_")]
    ].any(axis=1)

    print(f"\n=== Family-class matches in Stage 4 Tier 2 ===")
    print(f"PDB titles resolved: {tier2['title_resolved'].sum()}/{len(tier2)}")
    for label, hits in family_matches.items():
        n = sum(hits)
        print(f"  {label}: {n} hits")
    print(f"\nAny OMV family match: {tier2['any_omv_family_match'].sum()}")

    keep_cols = [
        "target_id", "source", "boltz_iptm", "canonical_hits",
        "spatial_overlap_pct", "tier2_pass", "tier3_pass",
        "pdb_title", "title_resolved",
        "omv_family_lipoprotein", "omv_family_DUF_family",
        "omv_family_Bacterial_Ig_fold", "omv_family_outer_membrane",
        "any_omv_family_match",
    ]
    keep_cols = [c for c in keep_cols if c in tier2.columns]
    tier2[keep_cols].to_csv(OUT, sep="\t", index=False)
    print(f"\n[OK] {OUT}")

    print(f"\n=== Top 20 OMV-family-matched Stage 4 candidates ===")
    matched = tier2[tier2["any_omv_family_match"]].sort_values(
        ["tier3_pass", "boltz_iptm"], ascending=[False, False]
    )
    print(matched[["target_id", "pdb_title", "boltz_iptm",
                   "omv_family_lipoprotein", "omv_family_DUF_family",
                   "omv_family_Bacterial_Ig_fold"]].head(20).to_string(index=False))


if __name__ == "__main__":
    main()
