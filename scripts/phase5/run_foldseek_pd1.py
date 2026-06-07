"""Track D Stage 1' — submit PD-1 reference structures to search.foldseek.com
with taxfilter=Bacteria (NCBI tax id 2).

Mirrors scripts/stage1/run_foldseek_search_api.py but with PD-1 instead of
PD-L1 as query and adds the bacteria-only filter (per Stage 1 decision-log:
without taxfilter, the top 1000 hits are dominated by vertebrate PD-1
paralogs and we miss bacterial candidates).
"""
from __future__ import annotations
import sys
from pathlib import Path

sys.path.insert(0, "scripts/stage1")
from run_foldseek_search_api import (  # noqa: E402
    DATABASE_CONFIG, submit, poll, download, write_db_tsv
)

REFS = Path("data/refs")
ROOT = Path("results/phase5/tracks_D_pd1_symmetric/stage1_online")
TAXFILTER = 2  # NCBI taxid for Bacteria


def run_query_bacteria(label: str, pdb_path: Path, results_root: Path):
    """Same as run_query but with taxfilter=2."""
    db_ids = list(DATABASE_CONFIG.keys())
    print(f"[{label}] submitting {pdb_path.name} -> {db_ids} (taxfilter={TAXFILTER})")
    ticket = submit(pdb_path, db_ids, taxfilter=TAXFILTER)
    print(f"[{label}] ticket {ticket}; polling...")
    status = poll(ticket)
    if status != "COMPLETE":
        raise RuntimeError(f"[{label}] ticket {ticket} ended with status {status}")
    print(f"[{label}] downloading results")
    result = download(ticket)
    out_map = {}
    for db_id, cfg in DATABASE_CONFIG.items():
        out = results_root / cfg["subdir"] / cfg["filename"].format(label=label)
        n = write_db_tsv(result, db_id, out)
        out_map[db_id] = (n, out)
        print(f"[{label}] {db_id}: {n} hits -> {out}")
    return out_map


def main():
    ROOT.mkdir(parents=True, exist_ok=True)
    for db_id, cfg in DATABASE_CONFIG.items():
        (ROOT / cfg["subdir"]).mkdir(parents=True, exist_ok=True)

    queries = [
        ("full", REFS / "PD1_full.pdb"),
        ("IgV", REFS / "PD1_IgV.pdb"),
    ]
    for _, path in queries:
        if not path.exists():
            raise FileNotFoundError(path)
    print(f"PD-1 references:")
    for label, path in queries:
        size_kb = path.stat().st_size / 1024
        print(f"  {label}: {path} ({size_kb:.1f} KB)")

    summary = {}
    for label, path in queries:
        print(f"\n=== Query {label} ===")
        summary[label] = run_query_bacteria(label, path, ROOT)

    print(f"\n=== Stage 1' Bacteria-only summary ===")
    total = 0
    for label, dbs in summary.items():
        for db_id, (n, out) in dbs.items():
            print(f"  {label} / {db_id}: {n} hits -> {out}")
            total += n
    print(f"Total raw hits across all queries: {total}")
    print(f"Next step: dedup + merge via")
    print(f"  python scripts/phase5/merge_pd1_pool.py")


if __name__ == "__main__":
    main()
