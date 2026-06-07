"""Expand the dual-mechanism candidate count by cross-referencing Track D
(287 PD-1 mimic candidates) against multiple Stage 4 reference pools.

Original cross-ref used Stage 2 strict pool (126 candidates). Now we also
cross-ref against:
  - Stage 4 Tier 2 pass (358 candidates) — broader PD-L1 mimic signal
  - Stage 4 AF3-confirmed (3 candidates) — top-tier PD-L1 mimics
  - Stage 3 cross_validation (22 candidates) — independent screening

Each Track D candidate gets a "dual_mechanism_level" tag:
  S = AF3-confirmed PD-L1 + Track D PD-1
  A = Tier 2 pass + Track D PD-1
  B = Stage 2 strict + Track D PD-1 (already flagged)
  C = Stage 3 cross_val + Track D PD-1
"""
from __future__ import annotations
from pathlib import Path

import pandas as pd

POOL = Path("results/phase5/tracks_D_pd1_symmetric/stage2/stage2_pd1_pool.tsv")
STAGE4_RESCREEN = Path("results/stage4/rescreen_v2.tsv")
STAGE2_STRICT = Path("results/stage2/stage2_pool_gut_strict.tsv")
STAGE3_CV = Path("results/stage3/cross_validation.tsv")
OUT = Path("results/phase5/tracks_D_pd1_symmetric/stage2/dual_mechanism_expanded.tsv")


def main():
    pool = pd.read_csv(POOL, sep="\t")
    print(f"Track D pool: {len(pool)} candidates")

    # Stage 4 reference pools
    rs = pd.read_csv(STAGE4_RESCREEN, sep="\t")
    s4_tier2 = set(rs[rs["tier2_pass"] == True]["target_id"])
    s4_af3_pass = set(rs[(rs["tier3_pass"] == True)]["target_id"])
    print(f"Stage 4 Tier 2 pass: {len(s4_tier2)}")
    print(f"Stage 4 AF3-confirmed (tier3_pass): {len(s4_af3_pass)}")

    s2_strict = (set(pd.read_csv(STAGE2_STRICT, sep="\t")["target_id"])
                 if STAGE2_STRICT.exists() else set())
    print(f"Stage 2 strict pool: {len(s2_strict)}")

    s3_cv_keep = (set(pd.read_csv(STAGE3_CV, sep="\t")
                      .query("curated_keep == True")["target_id"])
                  if STAGE3_CV.exists() else set())
    print(f"Stage 3 cross_val curated_keep: {len(s3_cv_keep)}")

    # Per-candidate tagging
    pool["in_stage4_af3_pass"] = pool["target_id"].isin(s4_af3_pass)
    pool["in_stage4_tier2"] = pool["target_id"].isin(s4_tier2)
    pool["in_stage2_strict"] = pool["target_id"].isin(s2_strict)
    pool["in_stage3_cv"] = pool["target_id"].isin(s3_cv_keep)

    # Hierarchical tier
    def tier(row):
        if row["in_stage4_af3_pass"]:
            return "S"
        if row["in_stage4_tier2"]:
            return "A"
        if row["in_stage2_strict"]:
            return "B"
        if row["in_stage3_cv"]:
            return "C"
        return "-"
    pool["dual_mech_tier"] = pool.apply(tier, axis=1)

    print(f"\n=== Dual-mechanism breakdown ===")
    counts = pool["dual_mech_tier"].value_counts()
    print(counts.to_string())

    # Save
    cols = ["target_id", "source_db", "fs_prob_full", "fs_prob_igv",
            "organism", "phylum", "dual_mech_tier",
            "in_stage4_af3_pass", "in_stage4_tier2",
            "in_stage2_strict", "in_stage3_cv"]
    out = pool[cols].sort_values(
        ["dual_mech_tier", "fs_prob_full"], ascending=[True, False]
    )
    out.to_csv(OUT, sep="\t", index=False)
    print(f"\n[OK] {OUT}")

    print(f"\n=== All non-dash dual-mechanism candidates ===")
    print(out[out["dual_mech_tier"] != "-"].to_string(index=False))


if __name__ == "__main__":
    main()
