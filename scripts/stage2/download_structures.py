"""Download AFDB and MGnify ESM Atlas PDB structures for Stage 1 candidates."""
from __future__ import annotations
import argparse
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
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


def _normalize_atom_name_columns(pdb_bytes: bytes) -> bytes:
    """ESM-Atlas writes single-char element atom names starting at col 13 instead
    of col 14. TM-align is column-strict and drops these atoms silently. Shift
    atom name right by one so the leading space lands at col 13 per PDB v3 spec.
    Idempotent: already-correct lines are unchanged.
    """
    lines = pdb_bytes.decode("ascii", errors="replace").split("\n")
    out = []
    for line in lines:
        if (line.startswith("ATOM") or line.startswith("HETATM")) and len(line) >= 78:
            elem = line[76:78].strip()
            if len(elem) == 1 and line[12] != " ":
                atom_name = line[12:16].rstrip()
                new_atom = (" " + atom_name).ljust(4)
                line = line[:12] + new_atom + line[16:]
        out.append(line)
    return "\n".join(out).encode("ascii")


def download_mgnify_structure(target_id: str, out_dir: Path) -> Path | None:
    mgyp_id = mgyp_id_from_target(target_id)
    out_path = out_dir / f"{mgyp_id}.pdb"
    if out_path.exists():
        return out_path
    content = _fetch(MGNIFY_BASE.format(mgyp_id=mgyp_id))
    if content is None:
        return None
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path.write_bytes(_normalize_atom_name_columns(content))
    return out_path


def _download_batch(
    ids: list[str],
    out_dir: Path,
    source_db: str,
    fetcher,
    workers: int,
) -> tuple[int, list[dict]]:
    """Download a batch concurrently. Returns (ok_count, failures)."""
    out_dir.mkdir(parents=True, exist_ok=True)
    ok = 0
    failures: list[dict] = []
    total = len(ids)
    start = time.monotonic()
    last_print = start
    done = 0
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futures = {ex.submit(fetcher, tid, out_dir): tid for tid in ids}
        for fut in as_completed(futures):
            tid = futures[fut]
            done += 1
            try:
                path = fut.result()
            except Exception as e:
                failures.append({"target_id": tid, "source_db": source_db, "reason": f"error: {type(e).__name__}: {e}"})
            else:
                if path is None:
                    failures.append({"target_id": tid, "source_db": source_db, "reason": "404"})
                else:
                    ok += 1
            now = time.monotonic()
            if now - last_print >= 30 or done == total:
                rate = done / max(now - start, 1e-3)
                eta_s = (total - done) / max(rate, 1e-3)
                print(f"  {source_db}: {done}/{total}  ok={ok}  fail={len(failures)}  rate={rate:.1f}/s  eta={eta_s/60:.1f}min", flush=True)
                last_print = now
    return ok, failures


def main(pool_tsv: Path, structures_dir: Path, failures_tsv: Path, workers: int = 16) -> dict:
    afdb_ids, mgnify_ids = parse_target_ids(pool_tsv)
    afdb_dir = structures_dir / "afdb"
    mgnify_dir = structures_dir / "mgnify"

    print(f"Downloading {len(afdb_ids)} AFDB structures with {workers} workers...", flush=True)
    afdb_ok, afdb_fail = _download_batch(afdb_ids, afdb_dir, "AFDB", download_afdb_structure, workers)

    print(f"Downloading {len(mgnify_ids)} MGnify structures with {workers} workers...", flush=True)
    mgn_ok, mgn_fail = _download_batch(mgnify_ids, mgnify_dir, "MGnify", download_mgnify_structure, workers)

    failures = afdb_fail + mgn_fail
    ok_count = afdb_ok + mgn_ok
    if failures:
        failures_tsv.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(failures).to_csv(failures_tsv, sep="\t", index=False)
        print(f"Download failures ({len(failures)}): {failures_tsv}", flush=True)

    print(f"Done. {ok_count} structures downloaded, {len(failures)} failed.", flush=True)
    return {"ok": ok_count, "failed": len(failures)}


if __name__ == "__main__":
    if __package__ is None or __package__ == "":
        sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    p = argparse.ArgumentParser()
    p.add_argument("--config", default="config.yaml")
    p.add_argument("--workers", type=int, default=16)
    args = p.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())["stage2"]
    main(
        pool_tsv=Path("results/stage1_online/candidate_pool.tsv"),
        structures_dir=Path(cfg["structures_dir"]),
        failures_tsv=Path(cfg["download_failures"]),
        workers=args.workers,
    )
