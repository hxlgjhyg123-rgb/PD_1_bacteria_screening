"""Generate final summary statistics from rescreen_v2.tsv.

Outputs a ready-to-paste decision-log block + a comparison vs the prior
cross_validation.tsv pool (what new candidates did the rescreen find?).
"""
import pandas as pd
from pathlib import Path


def main():
    df = pd.read_csv("results/stage4/rescreen_v2.tsv", sep="\t")
    cv = pd.read_csv("results/stage3/cross_validation.tsv", sep="\t")
    cv_ids = set(cv["target_id"])

    print(f"Total candidates rescreened: {len(df)}")
    print(f"Tier 2 (Boltz + interface) pass: {int(df['tier2_pass'].sum())}")
    if df["tier3_pass"].notna().any():
        n3 = int(df["tier3_pass"].fillna(False).sum())
        n3_run = int(df["af3_iptm"].notna().sum())
        print(f"Tier 3 (AF3 web) pass: {n3}/{n3_run} AF3-verified")
    else:
        print("Tier 3 (AF3 web): not yet integrated (run integrate_af3_results.py)")

    if df["blast_domain"].notna().any():
        n_bact = int((df["blast_domain"] == "Bacteria").sum())
        n_euk = int((df["blast_domain"] == "Eukaryota").sum())
        print(f"BLAST: bacterial={n_bact} eukaryotic={n_euk}")
    else:
        print("BLAST: not yet integrated")

    print(f"Final curated_keep: {int(df['curated_keep'].sum())}")

    # Compare to old cross_val
    new = df[(df["curated_keep"] == True) & (~df["target_id"].isin(cv_ids))]
    print(f"\n=== New candidates not in old cross_validation.tsv: {len(new)} ===")
    if len(new):
        cols = ["target_id", "source", "boltz_iptm", "canonical_hits",
                "spatial_overlap_pct"]
        if "af3_iptm" in new.columns and new["af3_iptm"].notna().any():
            cols.append("af3_iptm")
        if "blast_organism" in new.columns and new["blast_organism"].notna().any():
            cols.append("blast_organism")
        print(new[cols].head(30).to_string(index=False))

    # Source distribution among Tier 2 passes
    print(f"\n=== Tier 2 passes by source ===")
    src_pass = df[df["tier2_pass"] == True]["source"].value_counts()
    print(src_pass.to_string())

    # Decision-log-ready text block
    print(f"\n{'='*70}")
    print("DECISION LOG TEXT (copy-paste into CLAUDE.md):")
    print(f"{'='*70}")
    print(f"""
- [YYYY-MM-DD] Stage 3 rescreen completed (spec: docs/superpowers/specs/2026-06-01-stage3-rescreen-design.md,
  plan: docs/superpowers/plans/2026-06-01-stage3-rescreen.md).
  1. Scope: {len(df)} candidates rescreened (2013 planned: 123 AFDB strict + 18 mgnify_unknown +
     1872 AFDB stage1-lost + 8 positive controls + 1 negative).
  2. Plan B switch: AF2-Multimer on Modal A10G found unworkable (subprocess timeouts even
     with 1 model x 3 recycles). Dropped from Tier 1; Boltz-2 alone at 12 recycles
     validated as deep-recycle screening tool (A0A7W6HUA9 ipTM 0.847 reproduces audit 0.85).
  3. Tier 1 tools: Boltz-2 + MSA + 12 recycles + 1 diffusion sample on Modal A10G.
  4. Tier 2 gate (Plan B): boltz_iptm >= 0.6 AND (canonical_hits >= 3 OR spatial_overlap >= 50%).
  5. Results: Tier 2 pass {int(df['tier2_pass'].sum())} / {len(df)};
     curated_keep {int(df['curated_keep'].sum())}; new candidates not in prior
     cross_validation.tsv: {len(new)}.
  6. Outputs: results/stage4/rescreen_v2.tsv (final), results/stage4/structures/boltz/,
     results/stage4/tier3_af3/.
  7. Methodology note: AF2 ColabFold on Modal A10G remains broken (likely localcolabfold
     jaxlib + A10G cudnn interaction; A100 untested). Future ad-hoc AF2 runs should be
     done locally via the user's working ColabFold install.
""")


if __name__ == "__main__":
    main()
