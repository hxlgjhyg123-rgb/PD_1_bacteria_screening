"""Track B: Generate AF3 web batches for the 328 Tier 2 candidates that were
NOT in the original Stage 4 top-30 AF3 batch.

Splits into batches of ~10 (AF3 default daily quota) for incremental upload
over ~30-40 days. Uses the same priority ordering as Stage 4 (canonical_hits
desc, spatial_overlap_pct desc, boltz_iptm desc).
"""
from __future__ import annotations
import json
from pathlib import Path

import pandas as pd

PD1_ECD = (
    "PPTFSPALLVVTEGDNATFTCSFSNTSESFVLNWYRMSPSNQTDKLAAFPEDRSQPGQDC"
    "RFRVTQLPNGRDFHMSVVRARRNDSGTYLCGAISLAPKAQIKESLRAELRVTERRAE"
)

OUT_DIR = Path("results/phase5/tracks_B_af3_sweep")
RESCREEN_TSV = Path("results/stage4/rescreen_v2.tsv")
MANIFEST = Path("results/stage4/rescreen_manifest.tsv")


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(RESCREEN_TSV, sep="\t")
    manifest = pd.read_csv(MANIFEST, sep="\t")
    seqs = dict(zip(manifest["target_id"], manifest["sequence"]))

    # Filter Tier 2 pass, not yet AF3-tested
    untested = df[
        (df["tier2_pass"] == True)
        & (df["af3_iptm"].isna())
    ].copy()
    print(f"Tier 2 pass total: {(df['tier2_pass']==True).sum()}")
    print(f"AF3 already tested: {(df['af3_iptm'].notna()).sum()}")
    print(f"To sweep: {len(untested)}")

    # Same priority as Stage 4
    untested = untested.sort_values(
        ["canonical_hits", "spatial_overlap_pct", "boltz_iptm"],
        ascending=[False, False, False],
    )

    # Build jobs, skipping anything without a manifest sequence
    jobs = []
    skipped = 0
    for _, r in untested.iterrows():
        tid = r["target_id"]
        seq = seqs.get(tid)
        if not seq or (isinstance(seq, float) and pd.isna(seq)):
            skipped += 1
            continue
        name = "Sweep_" + str(tid).replace("-", "_").replace(".", "_")[:60]
        jobs.append({
            "name": name,
            "modelSeeds": [1],
            "sequences": [
                {"proteinChain": {"sequence": PD1_ECD, "count": 1}},
                {"proteinChain": {"sequence": seq, "count": 1}},
            ],
            "dialect": "alphafoldserver",
            "version": 1,
        })

    print(f"Built {len(jobs)} AF3 jobs (skipped {skipped} for missing sequence)")

    # Split into batches of 10
    BATCH_SIZE = 10
    batches = [jobs[i:i + BATCH_SIZE] for i in range(0, len(jobs), BATCH_SIZE)]
    for i, batch in enumerate(batches, 1):
        (OUT_DIR / f"_batch_sweep_part{i:03d}.json").write_text(
            json.dumps(batch, indent=2)
        )
    print(f"Wrote {len(batches)} batches -> {OUT_DIR}/_batch_sweep_partNNN.json")

    # Priority manifest for the user to track progress
    priority_rows = []
    for i, j in enumerate(jobs):
        priority_rows.append({
            "global_rank": i + 1,
            "batch": (i // BATCH_SIZE) + 1,
            "batch_position": (i % BATCH_SIZE) + 1,
            "job_name": j["name"],
        })
    pd.DataFrame(priority_rows).to_csv(
        OUT_DIR / "PRIORITY.tsv", sep="\t", index=False
    )

    readme = (OUT_DIR / "README.md")
    readme.write_text(
        f"""# Track B — AF3 sweep of remaining 328 Tier 2 candidates

**{len(jobs)} candidates** queued in **{len(batches)} batches of {BATCH_SIZE}**.
Estimated wall time at AF3 free-tier daily limit: ~{(len(batches) + 1) // 2}-{len(batches)} weeks.

## Upload schedule (suggested)

Upload one `_batch_sweep_partNNN.json` per day to
https://alphafoldserver.com → New job → Continue from JSON.

Download result ZIPs to `C:\\Users\\30766\\Downloads\\` (script auto-scans for
`fold_sweep_*.zip`).

## Integration

Once a batch of ZIPs is downloaded, run:
```
python scripts/phase5/integrate_b_af3_sweep.py
```
This updates `results/stage4/rescreen_v2.tsv` (af3_iptm, tier3_pass columns)
incrementally, so the master Tier S table grows over time.

## Priority

See `PRIORITY.tsv` for the global rank of each job. Higher rank = stronger
Tier 2 signal (canonical_hits → spatial_overlap → boltz_iptm).
"""
    )
    print(f"Wrote {readme}")
    print(f"\nFirst 3 batches (top priorities):")
    for batch in batches[:3]:
        for j in batch:
            print(f"  {j['name']}")
        print()


if __name__ == "__main__":
    main()
