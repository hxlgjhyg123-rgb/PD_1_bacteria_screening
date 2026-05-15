"""Download AFDB and MGnify ESM Atlas PDB structures for Stage 1 candidates."""
from __future__ import annotations
import argparse
import sys
import time
from pathlib import Path

import pandas as pd
import requests
import yaml

AFDB_BASE = "https://alphafold.ebi.ac.uk/files/{target_id}.pdb"
MGNIFY_BASE = "https://api.esmatlas.com/fetchPredictedStructure/{mgyp_id}"


def afdb_url_from_target(target_id: str) -> str:
    return AFDB_BASE.format(target_id=target_id)


def mgyp_id_from_target(target_id: str) -> str:
    return target_id.replace(".pdb.gz", "").replace(".pdb", "")


def parse_target_ids(pool_tsv: Path) -> tuple[list[str], list[str]]:
    df = pd.read_csv(pool_tsv, sep="\t")
    afdb = df[df["source_db"] == "AFDB"]["target_id"].tolist()
    mgnify = df[df["source_db"] == "MGnify"]["target_id"].tolist()
    return afdb, mgnify


def _fetch(url: str, timeout: int = 60, retries: int = 5) -> bytes | None:
    last_exc: Exception | None = None
    for attempt in range(retries):
        try:
            r = requests.get(url, timeout=timeout)
            if r.status_code == 404:
                return None
            r.raise_for_status()
            return r.content
        except (requests.exceptions.ConnectionError, requests.exceptions.Timeout) as e:
            last_exc = e
            time.sleep(min(2 ** attempt, 30))
    raise last_exc  # type: ignore[misc]


def download_afdb_structure(target_id: str, out_dir: Path) -> Path | None:
    out_path = out_dir / f"{target_id}.pdb"
    if out_path.exists():
        return out_path
    content = _fetch(afdb_url_from_target(target_id))
    if content is None:
        return None
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path.write_bytes(content)
    return out_path


def download_mgnify_structure(target_id: str, out_dir: Path) -> Path | None:
    mgyp_id = mgyp_id_from_target(target_id)
    out_path = out_dir / f"{mgyp_id}.pdb"
    if out_path.exists():
        return out_path
    content = _fetch(MGNIFY_BASE.format(mgyp_id=mgyp_id))
    if content is None:
        return None
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path.write_bytes(content)
    return out_path


def main(pool_tsv: Path, structures_dir: Path, failures_tsv: Path) -> dict:
    afdb_ids, mgnify_ids = parse_target_ids(pool_tsv)
    afdb_dir = structures_dir / "afdb"
    mgnify_dir = structures_dir / "mgnify"
    failures = []
    ok_count = 0

    print(f"Downloading {len(afdb_ids)} AFDB structures...")
    for tid in afdb_ids:
        path = download_afdb_structure(tid, afdb_dir)
        if path is None:
            failures.append({"target_id": tid, "source_db": "AFDB", "reason": "404"})
            print(f"  404: {tid}")
        else:
            ok_count += 1
        time.sleep(0.05)

    print(f"Downloading {len(mgnify_ids)} MGnify structures...")
    for tid in mgnify_ids:
        path = download_mgnify_structure(tid, mgnify_dir)
        if path is None:
            failures.append({"target_id": tid, "source_db": "MGnify", "reason": "404"})
            print(f"  404: {tid}")
        else:
            ok_count += 1
        time.sleep(0.05)

    if failures:
        failures_tsv.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(failures).to_csv(failures_tsv, sep="\t", index=False)
        print(f"Download failures ({len(failures)}): {failures_tsv}")

    print(f"Done. {ok_count} structures downloaded, {len(failures)} failed.")
    return {"ok": ok_count, "failed": len(failures)}


if __name__ == "__main__":
    if __package__ is None or __package__ == "":
        sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    p = argparse.ArgumentParser()
    p.add_argument("--config", default="config.yaml")
    args = p.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())["stage2"]
    main(
        pool_tsv=Path("results/stage1_online/candidate_pool.tsv"),
        structures_dir=Path(cfg["structures_dir"]),
        failures_tsv=Path(cfg["download_failures"]),
    )
