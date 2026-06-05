"""Track B integration: parse fold_sweep_*.zip from Windows Downloads,
update results/stage4/rescreen_v2.tsv with af3_iptm / af3_ptm / tier3_pass.

Uses the existing integrate_af3_results.py extraction logic, just with the
new naming prefix.
"""
from __future__ import annotations
import json
import re
import shutil
import sys
import zipfile
from pathlib import Path

import pandas as pd

sys.path.insert(0, "scripts/stage4")
from integrate_af3_results import extract_iptm  # noqa: E402

WIN_DOWNLOADS = Path("/mnt/c/Users/30766/Downloads")
LOCAL_DL = Path("results/phase5/tracks_B_af3_sweep/downloads")
RESCREEN_TSV = Path("results/stage4/rescreen_v2.tsv")


def map_sweep_to_target_id(zip_stem: str, tids: set[str]) -> str | None:
    """Map fold_sweep_af_<uniprot>_f1_model_v6 -> AF-<UNIPROT>-F1-model_v6."""
    n = zip_stem.lower()
    for prefix in ("fold_sweep_", "sweep_", "fold_"):
        if n.startswith(prefix):
            n = n[len(prefix):]
            break
    m = re.match(r"af_([a-z0-9]+)_f1_model_v(\d+)", n)
    if m:
        rebuilt = f"AF-{m.group(1).upper()}-F1-model_v{m.group(2)}"
        if rebuilt in tids:
            return rebuilt
    return None


def main():
    LOCAL_DL.mkdir(parents=True, exist_ok=True)
    for z in WIN_DOWNLOADS.glob("fold_sweep_*.zip"):
        dst = LOCAL_DL / z.name
        if not dst.exists():
            shutil.copy2(z, dst)
    zips = sorted(LOCAL_DL.glob("fold_sweep_*.zip"))
    print(f"found {len(zips)} sweep AF3 ZIPs")

    if not zips:
        print("Upload _batch_sweep_partNNN.json to alphafoldserver.com, "
              "download ZIPs to Downloads, then re-run.")
        return

    df = pd.read_csv(RESCREEN_TSV, sep="\t")
    tids = set(df["target_id"])
    parsed = passed = 0
    for z in zips:
        try:
            name, iptm, ptm, rscore = extract_iptm(z)
            tid = map_sweep_to_target_id(z.stem, tids)
            if tid is None:
                print(f"  [skip] {z.name}: cannot map to target_id")
                continue
            prev = df.loc[df["target_id"] == tid, "af3_iptm"]
            if prev.notna().any() and float(prev.iloc[0]) >= iptm:
                continue
            df.loc[df["target_id"] == tid, "af3_iptm"] = iptm
            df.loc[df["target_id"] == tid, "af3_ptm"] = ptm
            df.loc[df["target_id"] == tid, "tier3_pass"] = iptm >= 0.6
            verdict = "PASS" if iptm >= 0.6 else "BORDER" if iptm >= 0.5 else "FAIL"
            print(f"  {tid}: ipTM={iptm:.3f} pTM={ptm:.3f}  [{verdict}]")
            parsed += 1
            if iptm >= 0.6:
                passed += 1
        except Exception as e:
            print(f"  [err] {z.name}: {e}")

    has_af3 = df["af3_iptm"].notna()
    df.loc[has_af3, "curated_keep"] = (
        df.loc[has_af3, "tier2_pass"] & df.loc[has_af3, "tier3_pass"].fillna(False)
    )
    df.to_csv(RESCREEN_TSV, sep="\t", index=False)

    print(f"\n[OK] parsed {parsed} sweep AF3 results")
    print(f"     {passed}/{parsed} passed (ipTM >= 0.6)")
    print(f"     total AF3-tested in rescreen_v2.tsv now: {has_af3.sum()}")
    print(f"     total AF3-confirmed (tier3_pass): "
          f"{int(df['tier3_pass'].fillna(False).sum())}")


if __name__ == "__main__":
    main()
