"""Generate per-candidate MSA (A3M) via ColabFold public API (api.colabfold.com).

Local-only: no Modal required. Uses ThreadPoolExecutor for parallelism.

Output: results/stage3/msa/<target_id>.a3m  (combined uniref + env, taxa-filtered)

Pollution guard (CLAUDE.md trap #1): post-filter sequences whose A3M header has
a TaxID inside a hard-coded eukaryotic blacklist (Metazoa, Chordata, Eukaryota
super-groups). Lines without TaxID (most ESM Atlas / MGnify hits) are kept.
"""
from __future__ import annotations
import argparse
import io
import sys
import tarfile
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd
import requests
import yaml

if __package__ is None or __package__ == "":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts.utils.pdb_io import extract_chain_residues

COLABFOLD_BASE = "https://api.colabfold.com"
EUKARYOTIC_TAXID_BLACKLIST = {2759, 33208, 7711, 9606, 33090}  # Eukaryota/Metazoa/Chordata/Human/Viridiplantae


def _post_with_retry(target_id: str, sequence: str, max_retries: int = 8) -> dict:
    """POST to /ticket/msa with exponential backoff on 429."""
    backoff = 10
    last_err = None
    for attempt in range(max_retries):
        try:
            r = requests.post(
                f"{COLABFOLD_BASE}/ticket/msa",
                data={"q": f">{target_id}\n{sequence}", "mode": "env"},
                timeout=60,
            )
            if r.status_code == 429:
                last_err = "429 rate-limited"
                time.sleep(backoff)
                backoff = min(backoff * 2, 300)
                continue
            r.raise_for_status()
            return r.json()
        except requests.HTTPError as e:
            last_err = str(e)
            if r.status_code == 429:
                time.sleep(backoff)
                backoff = min(backoff * 2, 300)
                continue
            raise
        except (requests.ConnectionError, requests.Timeout) as e:
            last_err = str(e)
            time.sleep(backoff)
            backoff = min(backoff * 2, 300)
    raise RuntimeError(f"POST /ticket/msa failed after {max_retries} attempts: {last_err}")


def fetch_colabfold_msa(
    target_id: str, sequence: str, max_wait: int = 900, poll_interval: int = 5,
) -> bytes:
    """Submit -> poll -> download MSA tar.gz. Returns raw tar.gz bytes.
    Handles 429 rate-limit with exponential backoff.
    """
    ticket = _post_with_retry(target_id, sequence)
    tid = ticket["id"]
    deadline = time.time() + max_wait
    while time.time() < deadline:
        s = requests.get(f"{COLABFOLD_BASE}/ticket/{tid}", timeout=30).json()
        if s["status"] == "COMPLETE":
            break
        if s["status"] == "ERROR":
            raise RuntimeError(f"ColabFold MSA error for {target_id}: {s}")
        time.sleep(poll_interval)
    else:
        raise TimeoutError(f"ColabFold MSA timeout for {target_id} after {max_wait}s")
    dl = requests.get(f"{COLABFOLD_BASE}/result/download/{tid}", timeout=120)
    dl.raise_for_status()
    return dl.content


def extract_a3m_from_tar(tar_bytes: bytes) -> str:
    """Read uniref.a3m + bfd.*.a3m from tar.gz, concatenate.

    uniref.a3m starts with query header + query sequence; bfd's a3m has same
    query at top so we drop bfd's first two lines to avoid duplicate query.
    """
    chunks: list[str] = []
    with tarfile.open(fileobj=io.BytesIO(tar_bytes), mode="r:gz") as tar:
        members = {m.name: m for m in tar.getmembers()}
        for name in ("uniref.a3m", "bfd.mgnify30.metaeuk30.smag30.a3m"):
            if name not in members:
                continue
            f = tar.extractfile(members[name])
            if f is None:
                continue
            content = f.read().decode("ascii", errors="replace")
            if chunks:
                # drop query (first 2 lines) to avoid duplicate query entry
                lines = content.split("\n", 2)
                content = lines[2] if len(lines) >= 3 else ""
            chunks.append(content)
    return "\n".join(chunks)


def filter_a3m_eukaryotic(a3m_text: str) -> str:
    """Drop sequences whose header carries a TaxID in EUKARYOTIC_TAXID_BLACKLIST.

    A3M record: '>header\\nSEQUENCE'. ColabFold's uniref.a3m headers look like
    '>UniRef100_X TaxID=N RepID=Y'. Sequences without TaxID are kept (MGnify
    metagenomic hits typically have no TaxID).
    """
    out: list[str] = []
    keep = True
    for line in a3m_text.split("\n"):
        if line.startswith(">"):
            keep = True
            for tok in line.split():
                if tok.startswith("TaxID="):
                    try:
                        tid = int(tok.split("=", 1)[1])
                        if tid in EUKARYOTIC_TAXID_BLACKLIST:
                            keep = False
                    except ValueError:
                        pass
                    break
        if keep:
            out.append(line)
    return "\n".join(out)


def get_candidate_sequence(target_id: str, structures_dir: Path) -> str:
    base = str(target_id).split(".")[0]
    for sub in ["afdb", "mgnify"]:
        cands = list((structures_dir / sub).glob(f"{base}*.pdb"))
        if cands:
            return "".join(r[1] for r in extract_chain_residues(cands[0], chain="A"))
    raise FileNotFoundError(f"No PDB for {target_id}")


def process_one(
    target_id: str, sequence: str, out_path: Path, post_cooldown: int = 30,
) -> tuple[str, int, str]:
    """Fetch + filter + write. Returns (target_id, n_lines, status).

    post_cooldown: sleep this many seconds AFTER each successful submission to
    pace POST rate (ColabFold's per-IP rate limit triggers 429 above ~1/30s).
    """
    try:
        tar_bytes = fetch_colabfold_msa(target_id, sequence)
        raw = extract_a3m_from_tar(tar_bytes)
        filtered = filter_a3m_eukaryotic(raw)
        out_path.write_text(filtered)
        result = (target_id, len(filtered.split("\n")), "OK")
    except Exception as e:
        result = (target_id, 0, f"ERROR: {e}")
    time.sleep(post_cooldown)
    return result


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--config", default="config.yaml")
    p.add_argument("--limit", type=int, default=0)
    p.add_argument("--workers", type=int, default=4)
    args = p.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text())
    s2, s3 = cfg["stage2"], cfg["stage3"]
    pool = pd.read_csv(s3["input_pool"], sep="\t")
    if args.limit > 0:
        pool = pool.head(args.limit)
    msa_dir = Path(s3["msa_dir"])
    msa_dir.mkdir(parents=True, exist_ok=True)
    structures_dir = Path(s2["structures_dir"])

    jobs = []
    for tid in pool["target_id"]:
        out_path = msa_dir / f"{tid}.a3m"
        if out_path.exists() and out_path.stat().st_size > 0:
            print(f"  [SKIP] {tid} (exists)")
            continue
        try:
            seq = get_candidate_sequence(tid, structures_dir)
        except FileNotFoundError as e:
            print(f"  [SKIP] {e}")
            continue
        jobs.append((tid, seq, out_path))

    print(f"\n[MSA] Submitting {len(jobs)} jobs to api.colabfold.com (workers={args.workers})")
    ok, err = 0, 0
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futures = {ex.submit(process_one, *j): j[0] for j in jobs}
        for fut in as_completed(futures):
            tid, n, status = fut.result()
            if status == "OK":
                ok += 1
                print(f"  [{ok+err}/{len(jobs)}] OK {tid}: {n} lines")
            else:
                err += 1
                print(f"  [{ok+err}/{len(jobs)}] FAIL {tid}: {status}")
    print(f"\n[DONE] MSA: {ok} ok, {err} err. Outputs in {msa_dir}")


if __name__ == "__main__":
    main()
