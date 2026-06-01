"""Parse AF3 web result ZIPs and merge AF3 ipTM into rescreen_v2.tsv.

User downloads result ZIPs from alphafoldserver.com (one per submitted job)
to either Windows Downloads or directly to results/stage4/tier3_af3/downloads/.
This script auto-copies from /mnt/c/Users/30766/Downloads/Rescreen_*.zip if
present, parses each ZIP's summary_confidences.json for ipTM, and fills the
af3_iptm + tier3_pass + curated_keep columns in rescreen_v2.tsv.
"""
import json
import re
import shutil
import zipfile
from pathlib import Path
import pandas as pd

WIN_DOWNLOADS = Path("/mnt/c/Users/30766/Downloads")
LOCAL_DL = Path("results/stage4/tier3_af3/downloads")


def gather_zips() -> list[Path]:
    """Find AF3 result ZIPs locally; auto-copy from Windows Downloads if needed."""
    LOCAL_DL.mkdir(parents=True, exist_ok=True)
    if not list(LOCAL_DL.glob("*.zip")):
        for win_zip in WIN_DOWNLOADS.glob("Rescreen_*.zip"):
            shutil.copy2(win_zip, LOCAL_DL / win_zip.name)
        for win_zip in WIN_DOWNLOADS.glob("fold_*.zip"):
            shutil.copy2(win_zip, LOCAL_DL / win_zip.name)
    return sorted(LOCAL_DL.glob("*.zip"))


def extract_iptm(zip_path: Path) -> tuple[str, float, float]:
    """Return (job_name, iptm, ptm) from an AF3 result ZIP."""
    with zipfile.ZipFile(zip_path) as zf:
        names = zf.namelist()
        candidates = [n for n in names
                      if "summary_confidences" in n.lower() and n.endswith(".json")]
        if not candidates:
            candidates = [n for n in names
                          if n.endswith("summary.json") or "confidences" in n.lower()]
        if not candidates:
            raise FileNotFoundError(f"no AF3 summary in {zip_path}")
        with zf.open(candidates[0]) as f:
            d = json.load(f)
    return (zip_path.stem.replace("Rescreen_", ""),
            float(d.get("iptm", 0.0)),
            float(d.get("ptm", 0.0)))


def map_zip_name_to_target_id(name: str, target_ids: set[str]) -> str | None:
    """The AF3 job name normalized '-' '.' to '_'; recover the original target_id."""
    # try exact, then '-' -> '_', then '_' -> '-' (covers e.g. AF_X_F1 vs AF-X-F1)
    candidates = [name,
                  re.sub(r"_F1_model_v(\d+)", r"-F1-model-v\1", name).replace("AF_", "AF-"),
                  name.replace("_", "-")]
    for c in candidates:
        if c in target_ids:
            return c
    return None


def main():
    zips = gather_zips()
    print(f"found {len(zips)} AF3 ZIPs")
    if not zips:
        print("No ZIPs found in", LOCAL_DL, "or", WIN_DOWNLOADS)
        print("Upload _batch_tier3.json to alphafoldserver.com, download "
              "result ZIPs to Downloads, then re-run.")
        return

    df = pd.read_csv("results/stage4/rescreen_v2.tsv", sep="\t")
    tid_set = set(df["target_id"].tolist())
    parsed = 0
    for z in zips:
        try:
            name, iptm, ptm = extract_iptm(z)
            tid = map_zip_name_to_target_id(name, tid_set)
            if tid is None:
                print(f"  [skip] {z.name}: cannot map '{name}' to any target_id")
                continue
            df.loc[df["target_id"] == tid, "af3_iptm"] = iptm
            df.loc[df["target_id"] == tid, "tier3_pass"] = iptm >= 0.6
            print(f"  {z.name}: {tid} ipTM={iptm:.3f} pTM={ptm:.3f}")
            parsed += 1
        except Exception as e:
            print(f"  [err] {z.name}: {e}")

    # final curated_keep = tier2_pass AND tier3_pass (where tier3 was run)
    # If tier3 wasn't run for a row, keep curated_keep = tier2_pass.
    has_af3 = df["af3_iptm"].notna()
    df.loc[has_af3, "curated_keep"] = (
        df.loc[has_af3, "tier2_pass"] & df.loc[has_af3, "tier3_pass"].fillna(False)
    )
    df.to_csv("results/stage4/rescreen_v2.tsv", sep="\t", index=False)

    n_af3 = has_af3.sum()
    n_af3_pass = df.loc[has_af3, "tier3_pass"].fillna(False).sum()
    n_curated = df["curated_keep"].sum()
    print(f"\n[OK] parsed {parsed} AF3 results")
    print(f"     AF3-confirmed (ipTM>=0.6): {n_af3_pass}/{n_af3}")
    print(f"     Final curated_keep: {n_curated}")


if __name__ == "__main__":
    main()
