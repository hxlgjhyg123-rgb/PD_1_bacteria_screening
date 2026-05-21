"""EBI BLAST REST API for top-N MGnify candidates (more reliable than NCBI nr from CN).

EBI BLAST is at https://www.ebi.ac.uk/Tools/sss/ncbiblast/. Uses async submit/poll/fetch.
Saves XML per query and a summary TSV.

Usage:
  python scripts/stage3/blast_ebi_taxonomy.py --top-n 7 --email <your@email>

Outputs: results/stage3/taxonomy/blast_ebi/<id>.xml + blast_ebi_summary.tsv
"""
from __future__ import annotations
import argparse
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd
import requests
from Bio import SeqIO
from Bio.Blast import NCBIXML

EBI_BASE = "https://www.ebi.ac.uk/Tools/services/rest/ncbiblast"


def submit(seq: str, email: str, database: str = "uniref90") -> str:
    """Submit BLAST job, return job ID."""
    r = requests.post(
        f"{EBI_BASE}/run",
        data={
            "email": email,
            "program": "blastp",
            "stype": "protein",
            "database": database,
            "sequence": seq,
            "matrix": "BLOSUM62",
            "alignments": "20",
            "scores": "20",
            "exp": "1e-3",  # EBI requires restricted set: 1e-200/100/50/10/5/4/3/...
        },
        timeout=60,
    )
    r.raise_for_status()
    return r.text.strip()


def poll(job_id: str, max_wait: int = 1200, interval: int = 15) -> str:
    """Poll status until FINISHED or FAILURE. Returns final status."""
    deadline = time.time() + max_wait
    while time.time() < deadline:
        r = requests.get(f"{EBI_BASE}/status/{job_id}", timeout=30)
        s = r.text.strip()
        if s in ("FINISHED", "FAILURE", "ERROR", "NOT_FOUND"):
            return s
        time.sleep(interval)
    return "TIMEOUT"


def fetch_xml(job_id: str) -> str:
    r = requests.get(f"{EBI_BASE}/result/{job_id}/xml", timeout=60)
    r.raise_for_status()
    return r.text


def blast_one(target_id: str, seq: str, email: str, out_dir: Path,
              database: str = "uniref90") -> tuple[str, str]:
    xml_path = out_dir / f"{target_id}.xml"
    if xml_path.exists() and xml_path.stat().st_size > 1024:
        return target_id, "CACHED"
    try:
        job_id = submit(seq, email, database)
        status = poll(job_id)
        if status != "FINISHED":
            return target_id, f"FAIL_{status}"
        xml = fetch_xml(job_id)
        xml_path.write_text(xml)
        return target_id, "OK"
    except Exception as e:
        return target_id, f"ERROR: {e}"


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--fasta", default="results/stage3/chai1_batch/top25.fasta")
    p.add_argument("--top-n", type=int, default=7)
    p.add_argument("--email", required=True, help="EBI requires a contact email")
    p.add_argument("--database", default="uniref90",
                   help="EBI databases: uniref90, uniref50, uniprotkb, nrpep, etc.")
    p.add_argument("--workers", type=int, default=3)
    p.add_argument("--out-dir", default="results/stage3/taxonomy/blast_ebi")
    args = p.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    records = list(SeqIO.parse(args.fasta, "fasta"))[:args.top_n]
    print(f"[EBI BLAST] Submitting {len(records)} jobs vs {args.database} "
          f"(workers={args.workers})")

    summary = []
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(blast_one, r.id, str(r.seq), args.email,
                          out_dir, args.database): r.id for r in records}
        for fut in as_completed(futs):
            tid, status = fut.result()
            print(f"  [{status}] {tid}")
            summary.append({"target_id": tid, "status": status})

    pd.DataFrame(summary).to_csv(out_dir / "_status.tsv", sep="\t", index=False)
    print(f"\n[DONE] XMLs in {out_dir}/")


if __name__ == "__main__":
    main()
