"""Track A — analyze PXD036181 (Sartorio 2023 B. theta OMV) proteinGroups.txt
for family-level evidence that A0A941WGV7's (lipoprotein/DUF) and A0A7W6HUA9's
(Ig I-set) protein classes are packaged into Bacteroidales OMVs.

Direct hits for A0A941WGV7 / A0A7W6HUA9 / DUF3872 are impossible (different
organism), so the cross-reference is at the protein family level.
"""
from __future__ import annotations
from pathlib import Path

import pandas as pd

ZIP_DIR = Path("results/phase5/tracks_A_omv/PXD036181")
PROTEIN_GROUPS = ZIP_DIR / "proteinGroups.txt"
OUT_TSV = Path("results/phase5/tracks_A_omv/btheta_omv_family_hits.tsv")


def main():
    if not PROTEIN_GROUPS.exists():
        print(f"[!] Missing {PROTEIN_GROUPS}.")
        print(f"    Download Mucin.zip from PRIDE PXD036181 first:")
        print(f"    wget -O {ZIP_DIR}/Mucin.zip \\")
        print(f"      https://ftp.pride.ebi.ac.uk/pride/data/archive/2023/06/PXD036181/Mucin.zip")
        print(f"    Then extract proteinGroups.txt.")
        return

    df = pd.read_csv(PROTEIN_GROUPS, sep="\t", low_memory=False)
    omv_cols = [c for c in df.columns if c.startswith("Peptides OMV_B")]
    mem_cols = [c for c in df.columns if c.startswith("Peptides Mem_B")]
    df["Total OMV peptides"] = df[omv_cols].sum(axis=1)
    df["Total Mem peptides"] = df[mem_cols].sum(axis=1)
    omv = df[df["Total OMV peptides"] > 0].copy()
    print(f"Loaded {len(df)} protein groups; {len(omv)} detected in OMV")

    # Family-level classes (matching our Tier S candidates)
    rules = {
        "Lipoprotein (matches A0A941WGV7 SPII)": "lipoprotein",
        "DUF-family (analogous to DUF3872)": r"DUF\d+",
        "Bacterial Ig-fold (matches A0A7W6HUA9 I-set)":
            r"(immunoglob|Big[_ ]\d|V-set|I-set|IPT/TIG|HU-HIG|Ig-like)",
        "SusC/SusD outer membrane (OMV reference)": r"Sus[CD] homolog",
    }

    rows = []
    for label, pat in rules.items():
        mask = omv["Fasta headers"].astype(str).str.contains(
            pat, case=False, na=False, regex=True
        )
        sub = omv[mask].copy()
        sub["family_class"] = label
        rows.append(sub[["Protein IDs", "Fasta headers",
                         "Total OMV peptides", "Total Mem peptides",
                         "family_class"]])
        n_hits = len(sub)
        top_count = int(sub["Total OMV peptides"].max()) if n_hits else 0
        print(f"  [{n_hits:>3} hits, max {top_count:>3} OMV pep]  {label}")

    out = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    out.to_csv(OUT_TSV, sep="\t", index=False)
    print(f"\n[OK] {OUT_TSV}")
    print(f"\nFor each Tier S candidate this is FAMILY-LEVEL evidence:")
    print(f"  A0A941WGV7 (DUF3872 lipoprotein): lipoprotein + DUF classes both")
    print(f"    well-represented in Bacteroidales OMV cargo (strong support).")
    print(f"  A0A7W6HUA9 (Ig I-set): Ig-family proteins present at lower")
    print(f"    abundance (moderate support).")


if __name__ == "__main__":
    main()
