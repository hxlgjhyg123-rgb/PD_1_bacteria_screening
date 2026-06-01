"""Generate AF3 web batch JSON for Tier 2-passing candidates.

User uploads `_batch_tier3.json` to alphafoldserver.com (Continue from JSON).
Each pair = {PD-1 ECD, candidate}. Sorted by canonical hits then spatial overlap.
Capped at 30 (AF3 daily quota).
"""
import json
from pathlib import Path
import pandas as pd

PD1_ECD_SEQ = (
    "PPTFSPALLVVTEGDNATFTCSFSNTSESFVLNWYRMSPSNQTDKLAAFPEDRSQPGQDC"
    "RFRVTQLPNGRDFHMSVVRARRNDSGTYLCGAISLAPKAQIKESLRAELRVTERRAE"
)


def main():
    df = pd.read_csv("results/stage4/rescreen_v2.tsv", sep="\t")
    manifest = pd.read_csv("results/stage4/rescreen_manifest.tsv", sep="\t")
    seqs = dict(zip(manifest["target_id"], manifest["sequence"]))
    passing = df[df["tier2_pass"] == True].sort_values(
        ["canonical_hits", "spatial_overlap_pct", "boltz_iptm"],
        ascending=[False, False, False],
    )
    passing = passing.head(30)  # AF3 daily quota
    out_dir = Path("results/stage4/tier3_af3")
    out_dir.mkdir(parents=True, exist_ok=True)
    jobs = []
    skipped = 0
    for _, r in passing.iterrows():
        tid = r["target_id"]
        seq = seqs.get(tid)
        if not seq or (isinstance(seq, float) and pd.isna(seq)):
            skipped += 1
            continue
        name = "Rescreen_" + str(tid).replace("-", "_").replace(".", "_")[:60]
        jobs.append({
            "name": name,
            "modelSeeds": [1],
            "sequences": [
                {"proteinChain": {"sequence": PD1_ECD_SEQ, "count": 1}},
                {"proteinChain": {"sequence": seq, "count": 1}},
            ],
            "dialect": "alphafoldserver",
            "version": 1,
        })
    (out_dir / "_batch_tier3.json").write_text(json.dumps(jobs, indent=2))

    priority = [
        "# Tier 3 AF3 Priority\n",
        f"Filter: tier2_pass=True. {len(jobs)} candidates "
        f"(cap 30; {skipped} skipped for missing sequence).",
        "Upload `_batch_tier3.json` to https://alphafoldserver.com → New job "
        "→ Continue from JSON.",
        "\n| # | target_id | source | Boltz ipTM | canon | spatial |",
        "|---|---|---|---|---|---|",
    ]
    for i, (_, r) in enumerate(passing.iterrows(), 1):
        priority.append(
            f"| {i} | {r['target_id']} | {r['source']} | "
            f"{r['boltz_iptm']:.2f} | {int(r['canonical_hits'])} | "
            f"{r['spatial_overlap_pct']:.0f}% |"
        )
    (out_dir / "_PRIORITY.md").write_text("\n".join(priority))
    print(f"[OK] {len(jobs)} jobs -> {out_dir/'_batch_tier3.json'}")
    print(f"     priority -> {out_dir/'_PRIORITY.md'}")
    if skipped:
        print(f"     skipped {skipped} (missing sequence)")


if __name__ == "__main__":
    main()
