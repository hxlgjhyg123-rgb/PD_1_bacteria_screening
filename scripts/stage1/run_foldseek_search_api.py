"""Submit PDL1 queries to search.foldseek.com via public API, poll for completion,
and download per-database raw TSV files.

Replaces the manual web-upload workflow originally described in the spec.
cluster.foldseek.com turned out to be a cluster browser (not a search tool);
search.foldseek.com is the only programmatic submission endpoint and its
multi-database support gives equivalent coverage.

Database roles:
  afdb50         -> "cluster" output (AFDB v6 cluster reps; what
                    cluster.foldseek.com browses)
  mgnify_esm30   -> "search" output (MGnify metagenomes, broad)
  pdb100         -> "sanity" output (experimental structures; for
                    rediscovery checks like "did human PD-L1 show up?")

Similarity metric: search.foldseek.com API does not return TM-score by
default. We use the Foldseek `prob` field (0-1) as the raw_tm_score
equivalent - both are bounded similarity scores with similar semantics.
"""
from __future__ import annotations
import argparse
import time
from pathlib import Path

import requests

API_URL = "https://search.foldseek.com"

DATABASE_CONFIG = {
    "afdb50":       {"role": "cluster", "subdir": "cluster_foldseek", "filename": "raw_cluster_{label}.tsv"},
    "mgnify_esm30": {"role": "search",  "subdir": "search_foldseek",  "filename": "raw_search_{label}.tsv"},
    "pdb100":       {"role": "sanity",  "subdir": "sanity",           "filename": "pdb100_{label}.tsv"},
}


def submit(pdb_path: Path, databases: list[str], taxfilter: str | int | None = None) -> str:
    """Submit a PDB file to search.foldseek.com.

    `taxfilter` is the NCBI taxonomy ID to restrict hits to a clade. Common
    values: 2 = Bacteria, 2157 = Archaea, 2759 = Eukaryota. Only applies to
    databases that have taxonomy metadata (afdb*/pdb100); for taxonomy-less
    databases like mgnify_esm30, filtering will remove most/all hits.
    """
    with open(pdb_path, "rb") as f:
        files = {"q": (pdb_path.name, f, "text/plain")}
        data = [("database[]", d) for d in databases] + [("mode", "3diaa")]
        if taxfilter is not None:
            data.append(("taxfilter", str(taxfilter)))
        r = requests.post(f"{API_URL}/api/ticket", files=files, data=data, timeout=120)
    r.raise_for_status()
    return r.json()["id"]


def poll(ticket: str, max_wait_sec: int = 7200, interval_sec: int = 15) -> str:
    deadline = time.time() + max_wait_sec
    while time.time() < deadline:
        r = requests.get(f"{API_URL}/api/ticket/{ticket}", timeout=30)
        r.raise_for_status()
        status = r.json().get("status")
        if status in ("COMPLETE", "ERROR"):
            return status
        time.sleep(interval_sec)
    raise TimeoutError(f"ticket {ticket} timed out after {max_wait_sec}s")


def download(ticket: str) -> dict:
    r = requests.get(f"{API_URL}/api/result/{ticket}/0", timeout=180)
    r.raise_for_status()
    return r.json()


def _split_target_id(target: str) -> str:
    return target.split(" ", 1)[0].split("\t", 1)[0]


def write_db_tsv(result_json: dict, db_id: str, out_path: Path) -> int:
    rows = []
    for grp in result_json.get("results", []):
        if grp.get("db") != db_id:
            continue
        for align_group in grp.get("alignments", []):
            for hit in align_group:
                rows.append({
                    "query": hit.get("query", ""),
                    "target": _split_target_id(hit.get("target", "")),
                    "prob": hit.get("prob", ""),
                    "seqid": hit.get("seqId", ""),
                    "alnlen": hit.get("alnLength", ""),
                    "taxname": hit.get("taxName", ""),
                    "eval": hit.get("eval", ""),
                    "score": hit.get("score", ""),
                })
    out_path.parent.mkdir(parents=True, exist_ok=True)
    headers = ["query", "target", "prob", "seqid", "alnlen", "taxname", "eval", "score"]
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\t".join(headers) + "\n")
        for r in rows:
            f.write("\t".join(str(r[h]) for h in headers) + "\n")
    return len(rows)


def run_query(label: str, pdb_path: Path, results_root: Path) -> dict[str, tuple[int, Path]]:
    db_ids = list(DATABASE_CONFIG.keys())
    print(f"[{label}] submitting {pdb_path.name} -> {db_ids}")
    ticket = submit(pdb_path, db_ids)
    print(f"[{label}] ticket {ticket}; polling...")
    status = poll(ticket)
    if status != "COMPLETE":
        raise RuntimeError(f"[{label}] ticket {ticket} ended with status {status}")
    print(f"[{label}] downloading results")
    result = download(ticket)
    out_map: dict[str, tuple[int, Path]] = {}
    for db_id, cfg in DATABASE_CONFIG.items():
        out = results_root / cfg["subdir"] / cfg["filename"].format(label=label)
        n = write_db_tsv(result, db_id, out)
        out_map[db_id] = (n, out)
        print(f"[{label}] {db_id}: {n} hits -> {out}")
    return out_map


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--refs-dir", default="data/refs")
    p.add_argument("--results-root", default="results/stage1_online")
    args = p.parse_args()

    refs = Path(args.refs_dir)
    root = Path(args.results_root)
    queries = [("full", refs / "PDL1_full.pdb"), ("IgV", refs / "PDL1_IgV.pdb")]
    for _, path in queries:
        if not path.exists():
            raise FileNotFoundError(path)

    summary = {}
    for label, path in queries:
        summary[label] = run_query(label, path, root)

    print("\n=== Stage 1 submission summary ===")
    for label, dbs in summary.items():
        for db_id, (n, out) in dbs.items():
            print(f"  {label}/{db_id}: {n} hits -> {out}")


if __name__ == "__main__":
    main()
