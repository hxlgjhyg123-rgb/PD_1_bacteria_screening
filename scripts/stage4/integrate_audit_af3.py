"""Parse 5 audit-batch AF3 ZIPs (A0A7W6HUA9 + 4 MGYPs) into audit_af3.tsv.

These candidates aren't in rescreen_v2.tsv (they came from Stage 3 + audit), so
this script outputs a side-car table that select_final_10.py reads to upgrade
their tier classification.
"""
from __future__ import annotations
import json
import re
import shutil
import zipfile
from pathlib import Path
import pandas as pd

WIN_DOWNLOADS = Path("/mnt/c/Users/30766/Downloads")
LOCAL_DL = Path("results/stage4/tier3_af3/downloads")


def best_summary(zip_path: Path) -> tuple[float, float, float]:
    with zipfile.ZipFile(zip_path) as zf:
        names = [n for n in zf.namelist()
                 if "summary_confidences" in n.lower() and n.endswith(".json")]
        best = None
        for s in names:
            with zf.open(s) as f:
                d = json.load(f)
            score = float(d.get("ranking_score", d.get("iptm", 0)))
            if best is None or score > best[0]:
                best = (score, d)
    d = best[1]
    return (float(d.get("iptm", 0)), float(d.get("ptm", 0)),
            float(d.get("ranking_score", 0)))


def zip_stem_to_audit_id(stem: str) -> str | None:
    """Map ZIP stem to canonical target_id."""
    n = stem.lower()
    for prefix in ("fold_audit_", "audit_", "fold_"):
        if n.startswith(prefix):
            n = n[len(prefix):]
            break
    m = re.match(r"af_([a-z0-9]+)_f1_model_v(\d+)", n)
    if m:
        return f"AF-{m.group(1).upper()}-F1-model_v{m.group(2)}"
    m = re.match(r"(mgyp\d+)$", n)
    if m:
        return m.group(1).upper()
    return None


def main():
    LOCAL_DL.mkdir(parents=True, exist_ok=True)
    for z in WIN_DOWNLOADS.glob("fold_audit_*.zip"):
        dst = LOCAL_DL / z.name
        if not dst.exists():
            shutil.copy2(z, dst)
    zips = sorted(LOCAL_DL.glob("fold_audit_*.zip"))
    print(f"found {len(zips)} audit AF3 ZIPs")

    rows = []
    for z in zips:
        tid = zip_stem_to_audit_id(z.stem)
        if tid is None:
            print(f"  [skip] {z.name}: cannot map")
            continue
        iptm, ptm, rank = best_summary(z)
        rows.append({"target_id": tid, "af3_iptm": iptm, "af3_ptm": ptm,
                     "af3_rank": rank, "af3_pass": iptm >= 0.6})
        verdict = "PASS" if iptm >= 0.6 else ("BORDER" if iptm >= 0.5 else "FAIL")
        print(f"  {tid:35s} ipTM={iptm:.3f} pTM={ptm:.3f} -> {verdict}")

    df = pd.DataFrame(rows)
    out = Path("results/stage4/audit_af3.tsv")
    df.to_csv(out, sep="\t", index=False)
    print(f"\n[OK] {len(df)} rows -> {out}")
    print(f"     AF3 pass (>=0.6): {int(df['af3_pass'].sum())}/{len(df)}")


if __name__ == "__main__":
    main()
