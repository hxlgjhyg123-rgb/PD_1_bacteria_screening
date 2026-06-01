# scripts/stage4/validate_controls.py
"""Confirm positive controls (existing 7 strong binders + A0A7W6HUA9_ctrl) pass Tier 2,
and the negative control (A0A316RCM8) fails."""
import sys
import pandas as pd

df = pd.read_csv("results/stage4/rescreen_v2.tsv", sep="\t")
manifest = pd.read_csv("results/stage4/rescreen_manifest.tsv", sep="\t")

pos = manifest[manifest["source"] == "control_positive"]["target_id"].tolist()
neg = manifest[manifest["source"] == "control_negative"]["target_id"].tolist()

print("=== POSITIVE controls ===")
n_pos = n_pos_pass = n_pos_missing = 0
for t in pos:
    row = df[df["target_id"] == t]
    if not len(row):
        print(f"  {t}: MISSING (not yet in rescreen_v2.tsv)")
        n_pos_missing += 1
        continue
    p = bool(row.iloc[0]["tier2_pass"])
    n_pos += 1
    n_pos_pass += p
    print(f"  {t}: boltz={row.iloc[0].get('boltz_iptm', float('nan')):.2f} "
          f"canon={int(row.iloc[0].get('canonical_hits', 0))} "
          f"spatial={row.iloc[0].get('spatial_overlap_pct', 0):.0f}% pass={p}")

print(f"\n=== NEGATIVE controls ===")
n_neg = n_neg_fail = n_neg_missing = 0
for t in neg:
    row = df[df["target_id"] == t]
    if not len(row):
        print(f"  {t}: MISSING")
        n_neg_missing += 1
        continue
    p = bool(row.iloc[0]["tier2_pass"])
    n_neg += 1
    n_neg_fail += (not p)
    print(f"  {t}: boltz={row.iloc[0].get('boltz_iptm', float('nan')):.2f} "
          f"canon={int(row.iloc[0].get('canonical_hits', 0))} "
          f"spatial={row.iloc[0].get('spatial_overlap_pct', 0):.0f}% pass={p}")

n_pos_total = len(pos)
n_neg_total = len(neg)
print(f"\n--- Summary ---")
print(f"Positive controls seen: {n_pos}/{n_pos_total} (missing: {n_pos_missing})")
print(f"Positive reproducibility: {n_pos_pass}/{n_pos_total} (success criterion: >=7/8)")
print(f"Negative rejection: {n_neg_fail}/{n_neg_total}")

if n_pos_missing > 0:
    print(f"\n[NOTE] {n_pos_missing} positive controls not yet in rescreen_v2.tsv "
          f"(Tier 1 still running). Re-run validator after Tier 1 completes.")
    sys.exit(0)

if n_pos_pass < 7:
    print(f"\n[FAIL] only {n_pos_pass}/8 positives passed Tier 2 -- pipeline issue, "
          f"do not proceed to Tier 3")
    sys.exit(1)

if n_neg_fail < 1:
    print(f"\n[WARN] negative control did not fail -- review")
    sys.exit(1)

print(f"\n[OK] Controls validated.")
