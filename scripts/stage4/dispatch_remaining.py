"""Spawn predict_boltz for every candidate; deployed function persists server-side
regardless of local-process lifetime. Worker's cache check skips already-cached.

Run AFTER `modal deploy scripts/stage4/run_boltz2_rescreen.py`.
"""
from __future__ import annotations
import modal
import pandas as pd


def main():
    predict = modal.Function.from_name(
        "pdl1-stage4-boltz-rescreen", "predict_boltz"
    )
    df = pd.read_csv("results/stage4/rescreen_manifest.tsv", sep="\t")
    df = df[df["sequence"].notna() & (df["sequence"] != "")]
    print(f"spawning {len(df)} Boltz calls (worker skips cached)")
    n_spawned = 0
    for tid, seq in zip(df["target_id"], df["sequence"]):
        predict.spawn(tid, seq)
        n_spawned += 1
        if n_spawned % 200 == 0:
            print(f"  spawned {n_spawned}/{len(df)}")
    print(f"\n[OK] {n_spawned} spawned. Server-side persistent.")
    print("Poll progress: modal volume ls pdl1-stage4-boltz | grep _rank_001.pdb | wc -l")


if __name__ == "__main__":
    main()
