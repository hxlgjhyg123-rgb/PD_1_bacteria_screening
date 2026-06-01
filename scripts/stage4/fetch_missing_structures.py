"""Fetch missing AFDB PDBs for the rescreen manifest. Resilient to flaky CN->EBI."""
from __future__ import annotations
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import pandas as pd
import requests

AFDB = "https://alphafold.ebi.ac.uk/files"


def fetch_one(target_id: str, out_dir: Path, retries: int = 4) -> tuple[str, str]:
    out = out_dir / f"{target_id}.pdb"
    if out.exists() and out.stat().st_size > 1024:
        return target_id, "cached"
    url = f"{AFDB}/{target_id}.pdb"
    for i in range(retries):
        try:
            r = requests.get(url, timeout=30)
            if r.status_code == 200 and len(r.content) > 1024:
                out.write_bytes(r.content)
                return target_id, "ok"
            if r.status_code == 404:
                return target_id, "404"
        except Exception as e:
            if i == retries - 1:
                return target_id, f"err:{type(e).__name__}"
            time.sleep(min(2**i, 15))
    return target_id, "timeout"


def main():
    df = pd.read_csv("results/stage4/rescreen_manifest.tsv", sep="\t")
    need = df[(df["has_local_pdb"] == False) & (df["target_id"].str.startswith("AF-"))]
    print(f"missing: {len(need)} AFDB structures")
    out_dir = Path("data/structures/afdb")
    out_dir.mkdir(parents=True, exist_ok=True)

    results = {"ok": 0, "cached": 0, "404": 0, "err": 0, "timeout": 0}
    with ThreadPoolExecutor(max_workers=16) as ex:
        futs = {ex.submit(fetch_one, t, out_dir): t for t in need["target_id"]}
        for i, f in enumerate(as_completed(futs), 1):
            tid, status = f.result()
            key = status if status in results else "err"
            results[key] += 1
            if i % 50 == 0:
                print(f"  [{i}/{len(need)}] {results}")
    print(f"\n[DONE] {results}")
    # update manifest has_local_pdb flag for real AFDB rows only;
    # synthetic '_ctrl' alias (has no matching file) and non-AF rows are left untouched
    af_real = df["target_id"].str.startswith("AF-") & ~df["target_id"].str.endswith("_ctrl")
    df.loc[af_real, "has_local_pdb"] = df.loc[af_real, "target_id"].apply(
        lambda t: (out_dir / f"{t}.pdb").exists()
    )
    df.to_csv("results/stage4/rescreen_manifest.tsv", sep="\t", index=False)
    n_with = (df["has_local_pdb"] == True).sum()
    print(f"manifest updated: {n_with}/{len(df)} have local PDB")


if __name__ == "__main__":
    main()
